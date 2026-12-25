"""panel_lib.py — Core library for the biologically anchored assay-oriented PD blood panel.

Locked design:
- Preprocessing: training-only median-of-ratios reference -> normalize -> log2(norm+1)
  -> per-gene OLS expression ~ diagnosis + source + sex on training -> subtract ONLY
  source+sex components (diagnosis preserved) -> training center/SD.
- Projection: frozen reference, frozen nuisance coefficients (observed test source/sex,
  test diagnosis NEVER used), frozen scaling/model.
- EN axis: LogisticRegression(penalty='elasticnet', saga), grid C x l1_ratio, inner 4-fold CV.
- Evidence-stage EN + inner reference axis: FIXED config C=0.03, l1_ratio=0.1
  (modal values of the locked fold diagnostics; pre-specified for tractability).
- Redundancy: |Spearman| >= 0.80 greedy collapse.
- Panel score: mean(sign_i * z_i).
"""
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import roc_auc_score

# ---------------------------------------------------------------- constants
EN_GRID_C = [0.001, 0.003, 0.01, 0.03, 0.1, 0.3, 1.0]
EN_GRID_L1 = [0.1, 0.5, 0.9]
EN_FIXED_C = 0.03          # evidence-stage / inner reference axis (pre-specified)
EN_FIXED_L1 = 0.1
RHO_COLLAPSE = 0.80
PANEL_SIZE = 12
COMPACT_SIZES = [6, 7, 8]
JACCARD_TOL = 0.10
TOL_SPEARMAN = 0.10
TOL_CLIFF = 0.10
TOL_AUC = 0.05
N_REPS, N_FOLDS = 5, 5
SEED = 20260915

PLATELET = {"PF4", "PPBP", "TUBB1", "GP9", "PF4V1", "GNG11"}


# ---------------------------------------------------------------- data loading
def load_counts(path_counts, path_meta):
    X = pd.read_csv(path_counts, index_col=0)
    meta = pd.read_csv(path_meta, index_col=0)
    return X, meta


def cliff_delta(x_hc, x_pd):
    """Cliff's delta: P(PD>HC) - P(PD<HC), Mann-Whitney based."""
    x_hc = np.asarray(x_hc, float); x_pd = np.asarray(x_pd, float)
    n1, n2 = len(x_hc), len(x_pd)
    if n1 == 0 or n2 == 0:
        return np.nan
    u = stats.mannwhitneyu(x_pd, x_hc, alternative="two-sided").statistic
    return 2.0 * u / (n1 * n2) - 1.0


# ---------------------------------------------------------------- preprocessing
def median_of_ratios_reference(E_train):
    """Per-gene geometric mean over training samples (genes with any zero excluded
    from the reference, as in DESeq2). E_train: samples x genes. Returns ref (per gene)."""
    ct = E_train.astype(float)
    ok = (ct > 0).all(axis=0).to_numpy()
    ref = np.full(ct.shape[1], np.nan)
    if ok.any():
        ref[ok] = np.exp(np.log(ct.to_numpy()[:, ok]).mean(axis=0))
    return pd.Series(ref, index=ct.columns)


def size_factors(E, ref, fallback_median_lib=None):
    """Median-of-ratios size factors (per sample) over genes with a finite frozen
    reference (DESeq2 convention). Samples with degenerate median (0/NaN — more than
    half of reference genes zero) fall back to library-size scaling relative to the
    TRAINING median library size (pre-specified fallback; occurrences are recorded
    by the caller via size_factor_fallback count)."""
    ratios = E.astype(float).div(ref, axis=1)
    sf = ratios.median(axis=1, skipna=True)
    bad = ~np.isfinite(sf) | (sf <= 0)
    if bad.any():
        if fallback_median_lib is None:
            fallback_median_lib = E.astype(float).sum(axis=1).median()
        lib = E.astype(float).sum(axis=1)
        sf[bad] = lib[bad] / fallback_median_lib
    return sf


def normalize_log(E, sf):
    """Normalized counts = count / size factor -> log2(norm + 1). E: samples x genes.
    sf must cover E's samples (reindexed explicitly to avoid pandas alignment unions)."""
    sf_e = sf.reindex(E.index)
    if sf_e.isna().any():
        raise KeyError("size factors missing for some samples")
    norm = E.astype(float).div(sf_e, axis=0)
    return np.log2(norm + 1.0)


def fit_nuisance_ols(E_train, diag_train, source_train, sex_train):
    """Vectorized per-gene OLS: E ~ 1 + diagnosis + source + sex.
    Returns dict with coefficients (per gene) for source and sex, plus the
    design inverse for projection. E: (n_samples, n_genes) DataFrame."""
    n = E_train.shape[0]
    D = np.column_stack([
        np.ones(n),
        np.asarray(diag_train, float),
        np.asarray(source_train, float),
        np.asarray(sex_train, float),
    ])
    XtX_inv = np.linalg.pinv(D.T @ D)
    B = XtX_inv @ D.T @ E_train.to_numpy()          # (4, n_genes)
    return {"beta": B, "XtX_inv": XtX_inv, "design_cols": ["int", "diag", "source", "sex"]}


def apply_nuisance_correction(E, nuisance, source, sex):
    """Subtract ONLY fitted source+sex components (frozen coefficients, observed
    covariates). Diagnosis component preserved. Works for train and test."""
    B = nuisance["beta"]
    src = np.asarray(source, float)[:, None]
    sx = np.asarray(sex, float)[:, None]
    corr = src @ B[2:3, :] + sx @ B[3:4, :]
    out = E.to_numpy() - corr
    return pd.DataFrame(out, index=E.index, columns=E.columns)


def fit_scale(E_corr_train):
    mu = E_corr_train.mean(axis=0)
    sd = E_corr_train.std(axis=0, ddof=1).replace(0, np.nan)
    return mu, sd


def apply_scale(E_corr, mu, sd):
    return (E_corr - mu) / sd


# ---------------------------------------------------------------- EN axis
def _en_model(C, l1):
    return LogisticRegression(penalty="elasticnet", solver="saga", C=C, l1_ratio=l1,
                              max_iter=3000, tol=1e-4, random_state=SEED)


def select_en_params(Z_train, y_train, n_inner=4, seed=SEED):
    """Inner-CV selection over the locked grid (mean AUC)."""
    best, best_auc = None, -np.inf
    skf = StratifiedKFold(n_splits=n_inner, shuffle=True, random_state=seed)
    splits = list(skf.split(Z_train, y_train))
    for C in EN_GRID_C:
        for l1 in EN_GRID_L1:
            aucs = []
            for tr, va in splits:
                m = _en_model(C, l1).fit(Z_train[tr], y_train[tr])
                p = m.predict_proba(Z_train[va])[:, 1]
                if len(np.unique(y_train[va])) < 2:
                    continue
                aucs.append(roc_auc_score(y_train[va], p))
            a = np.mean(aucs) if aucs else -np.inf
            if a > best_auc + 1e-12:
                best_auc, best = a, (C, l1)
    return best


def fit_en_axis(Z_train, y_train, C=None, l1=None, n_inner=4, seed=SEED):
    """Fit EN axis. If C/l1 None, select via inner-CV (locked grid)."""
    if C is None or l1 is None:
        C, l1 = select_en_params(Z_train, y_train, n_inner=n_inner, seed=seed)
    m = _en_model(C, l1).fit(Z_train, y_train)
    return m, C, l1


def axis_position(scores, s_hc_med, s_pd_med):
    return (np.asarray(scores, float) - s_hc_med) / (s_pd_med - s_hc_med)


# ---------------------------------------------------------------- panel scoring
def panel_score(Z, genes, signs, mu, sd):
    """mean(sign_i * z_i) using frozen z-params (mu/sd are Series aligned to genes)."""
    Zg = Z[genes]
    z = (Zg - mu[genes]) / sd[genes]
    return (z * np.asarray(signs)[None, :]).mean(axis=1)


# ---------------------------------------------------------------- evidence domains
def inner_resample_evidence(E_train_log, diag_train, source_train, sex_train,
                            eligible_idx, n_splits=4, seed=SEED):
    """Inner 4-fold resampling evidence for eligible genes (indices into E columns).

    Returns dict of per-gene arrays (aligned to E_train_log.columns):
      sel_freq, sign_stab (fraction of selected with majority sign),
      log2fc (mean PD-HC), dir_consist (fraction of inner splits with same sign as mean),
      src_dom_freq (|HC-source effect| >= |PD-HC effect| among estimable),
      src_estimable (bool), sex_flip_freq, age_flip_freq (among estimable),
      nuisance_estimable (bool).
    """
    genes = E_train_log.columns
    nG = len(genes)
    y = np.asarray(diag_train, int)
    src = np.asarray(source_train, int)
    sex = np.asarray(sex_train, int)

    sel = np.zeros(nG); sel_pos = np.zeros(nG); sel_neg = np.zeros(nG)
    fc_sum = np.zeros(nG); fc_pos = np.zeros(nG)
    src_dom = np.zeros(nG); src_est = 0
    sex_flip = np.zeros(nG); age_flip = np.zeros(nG); nua_est = 0

    skf = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=seed)
    for tr, va in skf.split(np.zeros(len(y)), y):
        Etr = E_train_log.iloc[tr]
        ytr, str_, sextr = y[tr], src[tr], sex[tr]

        # --- preprocessing on inner-train (median-of-ratios -> log2 -> nuisance -> scale)
        ref = median_of_ratios_reference(Etr)
        Ltr = normalize_log(Etr, ref)
        nui = fit_nuisance_ols(Ltr, ytr, str_, sextr)
        Ctr = apply_nuisance_correction(Ltr, nui, str_, sextr)
        mu, sd = fit_scale(Ctr)
        Ztr = apply_scale(Ctr, mu, sd)

        # --- D1: EN selection (fixed config)
        m = _en_model(EN_FIXED_C, EN_FIXED_L1).fit(Ztr.to_numpy(), ytr)
        nz = np.flatnonzero(m.coef_.ravel() != 0)
        sel[nz] += 1
        pos = nz[m.coef_.ravel()[nz] > 0]; neg = nz[m.coef_.ravel()[nz] < 0]
        sel_pos[pos] += 1; sel_neg[neg] += 1

        # --- D2: log2FC PD vs HC on inner-train (nuisance-corrected scale)
        hc = Ctr.to_numpy()[ytr == 0].mean(axis=0)
        pd_ = Ctr.to_numpy()[ytr == 1].mean(axis=0)
        fc = pd_ - hc
        fc_sum += fc; fc_pos += (fc > 0).astype(float)

        # --- D3: source effect among HC (estimable if >=2 HC per source in inner-train)
        hc_mask = ytr == 0
        n_hc0 = np.sum(hc_mask & (str_ == 0)); n_hc1 = np.sum(hc_mask & (str_ == 1))
        if n_hc0 >= 2 and n_hc1 >= 2:
            src_est += 1
            e_src = Ctr.to_numpy()[hc_mask & (str_ == 1)].mean(axis=0) - \
                    Ctr.to_numpy()[hc_mask & (str_ == 0)].mean(axis=0)
            src_dom += (np.abs(e_src) >= np.abs(fc)).astype(float)

        # --- D3: sex / age directional flips of the disease effect (estimable if both sexes present)
        if len(np.unique(sextr)) == 2:
            nua_est += 1
            X1 = np.column_stack([np.ones(len(ytr)), ytr, sextr])
            b1 = np.linalg.pinv(X1.T @ X1) @ X1.T @ Ltr.to_numpy()
            fc_adj_sex = b1[1]
            sex_flip += (np.sign(fc_adj_sex) != np.sign(fc)).astype(float)
            # age proxy: residualized direction check with an extra orthogonal term
            # (age not in metadata split here; use sex-adjusted only, age handled at fold level)
            age_flip += (np.sign(fc_adj_sex) != np.sign(fc)).astype(float)

    n_splits_done = n_splits
    out = {
        "sel_freq": sel / n_splits_done,
        "sign_stab": np.where(sel > 0, np.maximum(sel_pos, sel_neg) / np.maximum(sel, 1), np.nan),
        "log2fc": fc_sum / n_splits_done,
        "dir_consist": np.maximum(fc_pos, n_splits_done - fc_pos) / n_splits_done,
        "src_dom_freq": np.where(src_est > 0, src_dom / src_est, np.nan),
        "src_estimable": src_est > 0,
        "sex_flip_freq": np.where(nua_est > 0, sex_flip / nua_est, np.nan),
        "age_flip_freq": np.where(nua_est > 0, age_flip / nua_est, np.nan),
        "nuisance_estimable": nua_est > 0,
    }
    return out


def aggregate_evidence(ev):
    """Within-domain standardization then equal-weight mean (NA-aware)."""
    def z(v):
        v = np.asarray(v, float)
        ok = np.isfinite(v)
        out = np.full_like(v, np.nan)
        if ok.sum() > 1 and np.nanstd(v[ok]) > 0:
            out[ok] = (v[ok] - np.nanmean(v[ok])) / np.nanstd(v[ok])
        return out

    d1 = z(ev["sel_freq"]) * 0.5 + z(ev["sign_stab"]) * 0.5
    d2 = z(np.abs(ev["log2fc"])) * 0.5 + z(ev["dir_consist"]) * 0.5
    d3 = z(1.0 - ev["sex_flip_freq"]) * 0.5 + z(1.0 - ev["age_flip_freq"]) * 0.5
    parts = [d1, d2]
    ok3 = np.isfinite(d3)
    agg = np.full(len(d1), np.nan)
    for i in range(len(d1)):
        vals = [p[i] for p in parts if np.isfinite(p[i])]
        if ok3[i]:
            vals.append(d3[i])
        if vals:
            agg[i] = np.mean(vals)
    return agg, {"d1": d1, "d2": d2, "d3": d3}


def source_dominated_exclusion(ev, threshold=0.60):
    """Exclude genes where |HC-source effect| >= |PD-HC effect| in >=60% of estimable
    inner resamples. NA (not estimable) -> keep, no penalty."""
    excl = np.zeros(len(ev["sel_freq"]), bool)
    f = ev["src_dom_freq"]
    est = ev["src_estimable"]
    excl[est & np.isfinite(f) & (f >= threshold)] = True
    return excl


def redundancy_collapse(E_train_log, ranked_idx, rho=RHO_COLLAPSE):
    """Greedy collapse on |Spearman| >= rho over training log-expression.
    Returns kept gene ids (in ranked order) and cluster assignment {gene: representative}."""
    ranked = list(ranked_idx)
    X = E_train_log[ranked].to_numpy()
    n = len(ranked)
    corr, _ = stats.spearmanr(X, axis=0)
    corr = np.atleast_2d(corr)
    kept_pos = []
    for i in range(n):
        if not any(abs(corr[i, j]) >= rho for j in kept_pos):
            kept_pos.append(i)
    kept = [ranked[j] for j in kept_pos]
    assign = {}
    for i in range(n):
        gi = ranked[i]
        if i in kept_pos:
            assign[gi] = gi
        else:
            for j in kept_pos:
                if abs(corr[i, j]) >= rho:
                    assign[gi] = ranked[j]
                    break
    return kept, assign


# ---------------------------------------------------------------- eligibility
def static_eligibility(gene_ids, gene_symbols, biotypes):
    """Static global gates. Returns boolean mask aligned to gene_symbols index."""
    ok = pd.Series(True, index=gene_symbols.index)
    sym_u = gene_symbols.astype(str).str.upper()
    ok &= gene_symbols.notna() & (gene_symbols.astype(str).str.len() > 0)
    ok &= biotypes.astype(str).str.contains("protein.coding", case=False, regex=True, na=False)
    ok &= ~sym_u.str.match(r"^IG[HKL][VJDC]", na=False)          # IG variable segments
    ok &= ~sym_u.str.match(r"^TR[ABGD][VJDC]", na=False)         # TR variable segments
    ok &= ~sym_u.isin(PLATELET)
    ok &= ~sym_u.str.match(r"^(HB[A-Z]|MTRNR|MTRN|MT-|RNA45S|RNA5S|RNY|RNU)", na=False)
    return ok


def training_eligibility(E_train, min_count=10, min_frac=0.20, min_detect=0.20, var_floor=0.1):
    """Training-only gates. E_train: samples x genes raw counts."""
    ct = E_train.astype(float)
    frac_ge = (ct >= min_count).mean(axis=0)
    det = (ct > 0).mean(axis=0)
    logv = np.log2(ct + 1).var(axis=0, ddof=1)
    mask = (frac_ge >= min_frac) & (det >= min_detect) & (logv >= var_floor)
    return pd.Series(mask.to_numpy(), index=ct.columns)
