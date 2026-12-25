"""selection_core.py — Full nested-CV panel-selection procedure (reused by real run
and label permutations). The same selection rules apply to observed and permuted labels.

Per outer fold:
  1. static + training-only eligibility
  2. outer-train preprocessing (frozen): median-of-ratios ref -> log2 -> nuisance OLS
     (subtract source+sex only) -> center/SD
  3. inner 4-fold stratified resampling (on the CURRENT labels, permuted or real):
     per split — inner-train preprocessing; EN evidence fit (fixed config);
     log2FC; source-effect check (estimable if >=2 HC per source); sex-flip check;
     inner reference axis (fixed config) projected to inner-validation
  4. aggregate evidence -> rank -> source-dominated exclusion -> redundancy collapse
     (top-300 candidates) -> 12-gene panel
  5. compact size 6/7/8 by inner-CV fidelity vs inner-train-derived axis
     (tolerances vs 12-gene inner metrics) + inner-Jaccard stability rule
  6. freeze fold panel; score outer-test once (frozen params)
"""
import itertools
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import roc_auc_score

import panel_lib as pl

TOP_M = 300  # redundancy collapse applied to top-M ranked candidates (pre-specified)


def preprocess_train(Xtr_raw, ytr, str_, sextr):
    ref = pl.median_of_ratios_reference(Xtr_raw)
    sf = pl.size_factors(Xtr_raw, ref)
    L = pl.normalize_log(Xtr_raw, sf)
    nui = pl.fit_nuisance_ols(L, ytr, str_, sextr)
    C = pl.apply_nuisance_correction(L, nui, str_, sextr)
    mu, sd = pl.fit_scale(C)
    valid = sd.notna() & (sd > 0)          # drop zero-variance genes (frozen)
    mu, sd = mu[valid], sd[valid]
    C = C.loc[:, valid]
    return {"ref": ref, "sf": sf, "nui": nui, "mu": mu, "sd": sd}


def preprocess_apply(pp, X_raw, source, sex):
    sf = pl.size_factors(X_raw, pp["ref"])   # frozen reference, per-sample factors
    L = pl.normalize_log(X_raw, sf)
    C = pl.apply_nuisance_correction(L, pp["nui"], source, sex)
    return pl.apply_scale(C.loc[:, pp["mu"].index], pp["mu"], pp["sd"])


def inner_split_pass(Xtr_raw, ytr, str_, sextr, seed):
    """One pass over inner 4-fold splits. Per split returns evidence components
    and inner-validation axis scores from the inner-train-derived
    nuisance-preserving pipeline (fixed EN config)."""
    nG = Xtr_raw.shape[1]
    y = np.asarray(ytr, int)
    src = np.asarray(str_, int)
    sex = np.asarray(sextr, int)
    splits = []

    skf = StratifiedKFold(n_splits=4, shuffle=True, random_state=seed)
    for itr, iva in skf.split(np.zeros(len(y)), y):
        pp = preprocess_train(Xtr_raw.iloc[itr, :], y[itr], src[itr], sex[itr])
        Ztr = preprocess_apply(pp, Xtr_raw.iloc[itr, :], src[itr], sex[itr])
        Zva = preprocess_apply(pp, Xtr_raw.iloc[iva, :], src[iva], sex[iva])
        Ltr_corr = Ztr * pp["sd"] + pp["mu"]  # back to corrected log2 scale

        # D1: EN selection (fixed config)
        m = pl._en_model(pl.EN_FIXED_C, pl.EN_FIXED_L1).fit(Ztr.to_numpy(), y[itr])
        coef = m.coef_.ravel()
        nz = np.flatnonzero(coef != 0)
        sel = np.zeros(nG); sel[nz] = 1
        sel_pos = np.zeros(nG); sel_pos[nz[coef[nz] > 0]] = 1
        sel_neg = np.zeros(nG); sel_neg[nz[coef[nz] < 0]] = 1

        # D2: log2FC on inner-train corrected scale
        fc = Ltr_corr.to_numpy()[y[itr] == 1].mean(axis=0) - \
             Ltr_corr.to_numpy()[y[itr] == 0].mean(axis=0)

        # D3: source effect among HC (estimable if >=2 HC per source)
        hc_m = y[itr] == 0
        src_est = bool(np.sum(hc_m & (src[itr] == 0)) >= 2 and np.sum(hc_m & (src[itr] == 1)) >= 2)
        e_src = ((Ltr_corr.to_numpy()[hc_m & (src[itr] == 1)].mean(axis=0) -
                  Ltr_corr.to_numpy()[hc_m & (src[itr] == 0)].mean(axis=0)) if src_est else None)

        # D3: sex directional flip of disease effect (estimable if both sexes present)
        sex_est = len(np.unique(sex[itr])) == 2
        flip = None
        if sex_est:
            Xd = np.column_stack([np.ones(len(itr)), y[itr], sex[itr]])
            b = np.linalg.pinv(Xd.T @ Xd) @ Xd.T @ Ltr_corr.to_numpy()
            flip = (np.sign(b[1]) != np.sign(fc)).astype(float)

        # inner reference axis (fixed config) -> inner-validation scores
        ax = pl._en_model(pl.EN_FIXED_C, pl.EN_FIXED_L1).fit(Ztr.to_numpy(), y[itr])
        s_va = ax.decision_function(Zva.to_numpy())

        splits.append({
            "itr": itr, "iva": iva, "sel": sel, "sel_pos": sel_pos, "sel_neg": sel_neg,
            "fc": fc, "src_est": src_est, "e_src": e_src,
            "sex_est": sex_est, "flip": flip,
            "s_va": s_va, "pp": pp,
        })
    return splits


def aggregate_splits(splits, gene_names):
    """Aggregate per-split evidence into per-gene domain statistics."""
    nG = len(gene_names)
    sel = sum(s["sel"] for s in splits)
    sel_pos = sum(s["sel_pos"] for s in splits)
    sel_neg = sum(s["sel_neg"] for s in splits)
    fc_sum = sum(s["fc"] for s in splits)
    fc_pos = sum((s["fc"] > 0).astype(float) for s in splits)
    n = len(splits)
    src_dom = np.zeros(nG); src_est_n = 0
    flip = np.zeros(nG); flip_n = 0
    for s in splits:
        if s["src_est"]:
            src_est_n += 1
            src_dom += (np.abs(s["e_src"]) >= np.abs(s["fc"])).astype(float)
        if s["sex_est"]:
            flip_n += 1
            flip += s["flip"]
    ev = {
        "sel_freq": sel / n,
        "sign_stab": np.where(sel > 0, np.maximum(sel_pos, sel_neg) / np.maximum(sel, 1), np.nan),
        "log2fc": fc_sum / n,
        "dir_consist": np.maximum(fc_pos, n - fc_pos) / n,
        "src_dom_freq": np.where(src_est_n > 0, src_dom / src_est_n, np.nan),
        "src_estimable": src_est_n > 0,
        "flip_freq": np.where(flip_n > 0, flip / flip_n, np.nan),
        "nuisance_estimable": flip_n > 0,
    }
    return pd.DataFrame(ev, index=gene_names)


def aggregate_evidence(ev_df):
    """Within-domain standardization then equal-weight mean (NA-aware)."""
    def z(v):
        v = np.asarray(v, float)
        ok = np.isfinite(v)
        out = np.full_like(v, np.nan)
        if ok.sum() > 1 and np.nanstd(v[ok]) > 0:
            out[ok] = (v[ok] - np.nanmean(v[ok])) / np.nanstd(v[ok])
        return out

    def dom(*comps):
        C = np.vstack([np.asarray(c, float) for c in comps])
        with np.errstate(all="ignore"):
            m = np.nanmean(C, axis=0)
        m[~np.isfinite(C).any(axis=0)] = np.nan
        return m

    d1 = dom(z(ev_df["sel_freq"]), z(ev_df["sign_stab"]))
    d2 = dom(z(np.abs(ev_df["log2fc"])), z(ev_df["dir_consist"]))
    d3 = dom(z(1.0 - ev_df["flip_freq"]))
    agg = np.full(len(ev_df), np.nan)
    for i in range(len(ev_df)):
        vals = [d1[i], d2[i]]
        if np.isfinite(d3[i]):
            vals.append(d3[i])
        vals = [v for v in vals if np.isfinite(v)]
        if vals:
            agg[i] = np.mean(vals)
    return pd.Series(agg, index=ev_df.index), {"d1": d1, "d2": d2, "d3": d3}


def rank_genes(ev_df, eligible_mask):
    """Rank by aggregated evidence; apply source-dominated exclusion (>=60% of
    estimable inner resamples). NA nuisance -> keep, no penalty."""
    agg, doms = aggregate_evidence(ev_df)
    a = agg.to_numpy().copy()
    excl = np.zeros(len(a), bool)
    f = ev_df["src_dom_freq"].to_numpy()
    est = np.asarray(ev_df["src_estimable"].to_numpy(), bool)
    excl[est & np.isfinite(f) & (f >= 0.60)] = True
    a[excl] = -np.inf
    a[~np.asarray(eligible_mask, bool)] = -np.inf
    order = np.argsort(-a, kind="stable")
    order = [i for i in order if np.isfinite(a[i])]
    return order, agg, excl, doms


def collapse_and_panel(E_train_log, order, gene_names, top_m=TOP_M, k=pl.PANEL_SIZE):
    top = [gene_names[i] for i in order[:top_m]]
    kept, assign = pl.redundancy_collapse(E_train_log, top)
    return kept[:k], kept, assign


def signs_for(ev_df, genes):
    """sign of mean training log2FC (PD-HC); 0 -> +1."""
    s = np.sign(ev_df.loc[genes, "log2fc"].to_numpy())
    s[s == 0] = 1.0
    return s


def jaccard(a, b):
    a, b = set(a), set(b)
    return len(a & b) / len(a | b) if len(a | b) else np.nan


def median_pairwise_jaccard(sets):
    vals = [jaccard(a, b) for a, b in itertools.combinations(sets, 2)]
    return float(np.median(vals)) if vals else np.nan


def run_fold(X40, y, src, sex, tr, te, static_mask, seed, collect_detail=False):
    """Full locked selection procedure for one outer fold. Returns dict."""
    ytr, str_, sextr = y[tr], src[tr], sex[tr]
    Xtr_raw = X40.iloc[tr, :]   # samples x genes
    Xte_raw = X40.iloc[te, :]

    # eligibility
    tmask = pl.training_eligibility(Xtr_raw)
    elig = static_mask & tmask.to_numpy()
    Xtr_e = Xtr_raw.loc[:, elig]
    Xte_e = Xte_raw.loc[:, elig]
    gene_names = Xtr_e.columns

    # outer-train frozen preprocessing
    pp = preprocess_train(Xtr_e, ytr, str_, sextr)
    Ztr = preprocess_apply(pp, Xtr_e, str_, sextr)
    Zte = preprocess_apply(pp, Xte_e, src[te], sex[te])

    # inner resampling: evidence + inner reference axis (one pass, shared splits)
    splits = inner_split_pass(Xtr_e, ytr, str_, sextr, seed=seed)
    ev_df = aggregate_splits(splits, gene_names)

    # rank + collapse + 12-gene panel
    order, agg, excl, doms = rank_genes(ev_df, np.ones(len(gene_names), bool))
    panel12, kept_all, assign = collapse_and_panel(Ztr, order, gene_names)

    # ---- compact size selection via inner CV (inner-train-derived axis, same splits)
    inner_metrics = {k: {"sp": [], "cd": [], "auc": []} for k in [12, 8, 7, 6]}
    inner_panels = {k: [] for k in [12, 8, 7, 6]}
    src_all, sex_all = np.asarray(str_, int), np.asarray(sextr, int)
    y_all = np.asarray(ytr, int)
    for s in splits:
        itr, iva = s["itr"], s["iva"]
        pp_in = s["pp"]
        Ztr_in = preprocess_apply(pp_in, Xtr_e.iloc[itr, :], src_all[itr], sex_all[itr])
        Zva_in = preprocess_apply(pp_in, Xtr_e.iloc[iva, :], src_all[iva], sex_all[iva])
        ev_in = aggregate_splits([s], gene_names)  # single-split evidence for ranking
        order_in, _, _, _ = rank_genes(ev_in, np.ones(len(gene_names), bool))
        p12_in, _, _ = collapse_and_panel(Ztr_in, order_in, gene_names)
        mu_in, sd_in = pp_in["mu"], pp_in["sd"]
        yva = y_all[iva]
        s_va = s["s_va"]
        for k in [12, 8, 7, 6]:
            pk = p12_in[:k]
            if len(pk) < k:
                continue
            sg = signs_for(ev_in, pk)
            sc = pl.panel_score(Zva_in, pk, sg, mu_in, sd_in)
            inner_panels[k].append(pk)
            if len(np.unique(yva)) == 2:
                inner_metrics[k]["sp"].append(stats.spearmanr(sc, s_va).statistic)
                inner_metrics[k]["cd"].append(pl.cliff_delta(sc[yva == 0], sc[yva == 1]))
                inner_metrics[k]["auc"].append(roc_auc_score(yva, sc))

    def med(k, m):
        v = [x for x in inner_metrics[k][m] if np.isfinite(x)]
        return float(np.median(v)) if v else np.nan

    base = {m: med(12, m) for m in ["sp", "cd", "auc"]}
    j12 = median_pairwise_jaccard(inner_panels[12])
    size_choice, size_stats = None, {}
    for k in [6, 7, 8]:
        js = median_pairwise_jaccard(inner_panels[k])
        d = {"d_spearman": med(k, "sp") - base["sp"],
             "d_cliff": med(k, "cd") - base["cd"],
             "d_auc": med(k, "auc") - base["auc"],
             "jaccard_k": js, "jaccard_12": j12,
             "jaccard_ok": bool(np.isfinite(js) and np.isfinite(j12) and js >= j12 - pl.JACCARD_TOL)}
        d["tol_ok"] = bool(abs(d["d_spearman"]) <= pl.TOL_SPEARMAN and
                           abs(d["d_cliff"]) <= pl.TOL_CLIFF and
                           abs(d["d_auc"]) <= pl.TOL_AUC)
        size_stats[k] = d
        if size_choice is None and d["tol_ok"] and d["jaccard_ok"]:
            size_choice = k

    # ---- final fold panel (12-gene) + compact, signs from outer-train log2FC
    sg12 = signs_for(ev_df, panel12)
    oof_te = np.asarray(pl.panel_score(Zte, panel12, sg12, pp["mu"], pp["sd"]))
    compact = panel12[:size_choice] if size_choice else None
    oof_te_c = (np.asarray(pl.panel_score(Zte, compact, signs_for(ev_df, compact), pp["mu"], pp["sd"]))
                if compact else None)

    out = {
        "panel12": panel12, "signs12": dict(zip(panel12, sg12.tolist())),
        "compact": compact, "size_choice": size_choice,
        "oof_te_12": oof_te, "oof_te_compact": oof_te_c,
        "pp": pp, "ev_df": ev_df, "excl": excl, "order": order, "agg": agg,
        "kept_all": kept_all, "assign": assign,
        "size_stats": size_stats, "inner_metrics_base": base,
        "n_eligible": int(elig.sum()),
    }
    if collect_detail:
        out["doms"] = doms
    return out
