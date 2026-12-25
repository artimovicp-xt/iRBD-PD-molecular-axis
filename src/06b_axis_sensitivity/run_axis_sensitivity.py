"""Global-VST sensitivity analysis.

The label-blind transformation includes all 90 profiles. Held-out and
iRBD expression therefore contribute to the shared variance filter.
The primary analysis in src/06_axis_pipeline/ fits that filter within
each outer training set. panel_lib.normalize_log applies log2 once.
The reconstructed consensus differs from the archived 0.694.

Also provides the 100-permutation Cliff's-delta null for the elastic-net
OOF axis (archived models/perm_result_en.json: observed 0.785; null
median 0.03; degenerate folds — constant OOF scores under permuted
labels — imputed as Cliff's delta 0 per the archived convention).

Outputs (under $RBD_OUT_DIR/axis_sensitivity/):
  oof_positions_v90.csv         per-subject OOF scores (global-VST variant)
  axis_decision_v90.json        VST-90 consensus evaluation
  primary_axis_v90_median.csv   EN per-subject median (published variant)
  fold_diagnostics_v90.json     per-fold gene counts
  perm_result_en.json           100-permutation Cliff's-delta null summary
  perm_null_cds.csv             permutation null draws
"""
import json, subprocess, sys, tempfile
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.model_selection import StratifiedKFold

sys.path.insert(0, str(Path(__file__).parent.parent))
sys.path.insert(0, str(Path(__file__).parent))
sys.path.insert(0, str(Path(__file__).parent.parent / '06_axis_pipeline'))
sys.path.insert(0, str(Path(__file__).parent.parent / '07_panel'))
import panel_lib as pl
import representations as reps
import repo_common as rc


def blind_vst(counts_all):
    """Label-blind DESeq2 VST on all samples (the published non-fold-specific step)."""
    tmp = tempfile.mkdtemp()
    counts_all.to_csv(f'{tmp}/counts.csv')  # genes x samples for DESeq2
    script = f"""suppressPackageStartupMessages(library(DESeq2))
cts <- read.csv('{tmp}/counts.csv', row.names=1, check.names=FALSE)
dds <- DESeqDataSetFromMatrix(round(cts), data.frame(row.names=colnames(cts), x=rep(1, ncol(cts))), design=~1)
vsd <- varianceStabilizingTransformation(dds, blind=TRUE)
write.csv(assay(vsd), '{tmp}/vst.csv')"""
    open(f'{tmp}/vst.R', 'w').write(script)
    subprocess.run(['Rscript', f'{tmp}/vst.R'], check=True, capture_output=True)
    return pd.read_csv(f'{tmp}/vst.csv', index_col=0)


def nuisance_correct_fold(Etr_log, ytr, src_tr, sex_tr):
    """Per-gene OLS expression ~ diagnosis + source + sex; subtract source+sex only."""
    n = len(Etr_log.columns)
    D = pd.DataFrame({'diag': np.asarray(ytr, float),
                      'src': np.asarray(src_tr, float),
                      'sex': np.asarray(sex_tr, float)})
    keep = [c for c in ('diag', 'src', 'sex') if D[c].nunique() > 1]
    X = np.column_stack([np.ones(n)] + [D[c].to_numpy() for c in keep])
    coef, *_ = np.linalg.lstsq(X, Etr_log.T.values, rcond=None)
    nuis_idx = [1 + keep.index(c) for c in ('src', 'sex') if c in keep]
    corrected = Etr_log.T.values - (X[:, nuis_idx] @ coef[nuis_idx, :])
    return pd.DataFrame(corrected.T, index=Etr_log.index, columns=Etr_log.columns), \
        {'kept_terms': keep}


def cliffs_delta(hc, pd_):
    """Cliff's delta: P(PD > HC) - P(PD < HC) over all pairs."""
    hc, pd_ = np.asarray(hc, float), np.asarray(pd_, float)
    gt = (pd_[:, None] > hc[None, :]).sum()
    lt = (pd_[:, None] < hc[None, :]).sum()
    return float((gt - lt) / (len(pd_) * len(hc)))


_CTX = {}

def _fold_worker_published(job):
    """One (repeat, fold) fold under the PUBLISHED global-VST design.

    Difference from the confirmatory pipeline: the variance filter comes from
    the single blind VST on all 90 samples (vst_var in _CTX), not from a
    per-fold training-only VST. Eligibility is still computed on training
    samples (per the archived original panel_lib usage); normalisation
    references, nuisance coefficients and scaling remain training-fold.
    """
    rep_i, repeat, fold_i, tr, te = job
    dev, counts_dev, vst_var = (_CTX['dev'], _CTX['counts_dev'], _CTX['vst_var'])
    y, src, sex = _CTX['y'], _CTX['src'], _CTX['sex']
    tr_s, te_s = dev.index[tr], dev.index[te]
    Etr_counts = counts_dev.loc[:, tr_s]
    elig = pl.training_eligibility(Etr_counts.T)            # expects samples x genes
    Etr = Etr_counts.loc[elig]
    vtr = vst_var.loc[Etr.index]
    Etr = Etr.loc[vtr > 0.05]
    ref_tr = pl.median_of_ratios_reference(Etr.T)
    sf_tr = pl.size_factors(Etr.T, ref_tr)
    # normalize_log already returns log2(norm + 1) — no additional log here
    Etr_log = pl.normalize_log(Etr.T, sf_tr).T
    corr, dd = nuisance_correct_fold(Etr_log, y[tr], src[tr], sex[tr])
    mu, sd = corr.mean(1), corr.std(1).replace(0, 1)
    Ztr = ((corr.T - mu) / sd).T
    Ete = counts_dev.loc[Etr.index, te_s]
    Ete_log = pl.normalize_log(Ete.T, pl.size_factors(Ete.T, ref_tr)).T
    corr_te, _ = nuisance_correct_fold(Ete_log, y[te], src[te], sex[te])
    Zte = ((corr_te.T - mu) / sd).T
    res = reps.score_all_representations(Ztr.T, y[tr], Zte.T)
    rows = []
    for repr_name, (scores, chosen, extra) in res.items():
        s_hc, s_pd = np.median(scores[y[te] == 0]), np.median(scores[y[te] == 1])
        pos = (scores - s_hc) / (s_pd - s_hc) if s_pd != s_hc else scores * 0
        for j, s in enumerate(te_s):
            rows.append({'subject': s, 'group': dev.loc[s, 'group'],
                         'repeat': repeat, 'fold': fold_i,
                         'representation': repr_name,
                         'oof_score': scores[j], 'axis_position': pos[j]})
    d = {'repeat': repeat, 'fold': fold_i, 'n_genes': int(Etr.shape[0]),
         'kept_terms': dd['kept_terms']}
    return (repeat, fold_i), rows, d


def run_folds(counts, meta):
    """25-fold global-VST axis; returns (oof DataFrame, diagnostics list)."""
    dev = meta[meta.group.isin(rc.DEV_GROUPS)]
    counts_dev = counts[dev.index]
    y = (dev.group == 'PD').astype(int).values
    src = dev.source_dataset.astype('category').cat.codes.values
    sex = dev.sex.astype('category').cat.codes.values

    vst_all = blind_vst(counts)                      # published: all 90 samples
    vst_var = vst_all.var(1)

    _CTX.update(dev=dev, counts_dev=counts_dev, vst_var=vst_var,
                y=y, src=src, sex=sex)
    jobs = []
    for rep_i, repeat in enumerate(range(1, 6)):
        skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=rc.SEED + rep_i)
        for fold_i, (tr, te) in enumerate(skf.split(np.zeros(len(y)), y), 1):
            jobs.append((rep_i, repeat, fold_i, tr, te))
    n_workers = min(8, len(jobs))
    if n_workers > 1:
        import multiprocessing as mp_
        with mp_.get_context('fork').Pool(n_workers) as pool:
            folded = pool.map(_fold_worker_published, jobs)
    else:
        folded = [_fold_worker_published(j) for j in jobs]
    folded.sort(key=lambda t: (t[0][0], t[0][1]))
    diag = [d for _, _, d in folded]
    oof_rows = [r for _, rows, _ in folded for r in rows]
    return pd.DataFrame(oof_rows), diag


def consensus_eval(oof):
    """VST-90 consensus rule (>= 0.7 median core pairwise Spearman, repeat 1)."""
    fam = [r for r in rc.REP_FAMILIES if r != 'nmf']
    pairs = {}
    for i, a in enumerate(fam):
        for b in fam[i + 1:]:
            sa = oof[(oof.representation == a) & (oof.repeat == 1)].sort_values('subject').axis_position
            sb = oof[(oof.representation == b) & (oof.repeat == 1)].sort_values('subject').axis_position
            pairs[f'{a}|{b}'] = float(stats.spearmanr(sa, sb).statistic)
    med_corr = float(np.median(list(pairs.values())))
    return {'decision': 'CONSENSUS' if med_corr >= 0.7 else 'MODEL_B',
            'median_core_spearman': med_corr,
            'note': ('PUBLISHED global-VST (VST-90) variant, sensitivity only. '
                     '0.694 does NOT meet the 0.7 threshold (decision MODEL_B); '
                     'the published CONSENSUS decision (0.746) derives from the '
                     'VST-71 reference set.'),
            'pooled_descriptive': pairs}


def en_primary_axis(oof):
    return (oof[oof.representation == 'elastic_net_logit']
            .groupby('subject').axis_position.median())


def permutation_null(counts, meta, n_perm=100, seed=None):
    """Freedman-Lane residual-permutation null for the EN OOF axis endpoint.

    Locked scheme (matches the ORIGINAL s05_permutations.py convention):
    under the null model y ~ 1 + source + sex, residuals are permuted and
    fitted values re-added, rounded and clipped to 0/1; the rng is
    default_rng(777000 + perm_id); plain label permutation is the fallback
    when a permuted group has < 5 subjects. EVERY label-dependent operation is
    recomputed under the permuted outcome, and the permuted-model OOF scores
    are grouped by the PERMUTED labels (the endpoint is the permuted-label
    contrast, not the original diagnosis).

    Convention (as archived in models/perm_result_en.json): degenerate folds —
    constant OOF scores within a fold (median PD == median HC -> axis position
    0/0) — were imputed as Cliff's delta 0; empirical p = (1 + #{null >= obs})
    / (n_perm + 1).

    NOTE ON PROVENANCE: the archived 100-permutation result (observed Cliff's
    delta 0.785, P = 0.0099 = 1/101) is internally consistent with this rule
    and its archived null draws, but the ORIGINAL permutation script for the
    global-VST axis null was not archived, so this module is a DOCUMENTED
    RECONSTRUCTION; agreement with the archived P is not guaranteed and must
    not be forced by tuning.
    """
    seed = rc.SEED if seed is None else seed
    dev = meta[meta.group.isin(rc.DEV_GROUPS)]
    counts_dev = counts[dev.index]
    y0 = (dev.group == 'PD').astype(int).values
    src = dev.source_dataset.astype('category').cat.codes.values
    sex = dev.sex.astype('category').cat.codes.values
    # Freedman-Lane null model: y ~ 1 + src + sex (diagnosis residualised)
    Xd = np.column_stack([np.ones(len(y0)), src, sex])
    beta_y, *_ = np.linalg.lstsq(Xd, y0.astype(float), rcond=None)
    resid_y = y0 - Xd @ beta_y

    def run_folds_labels(y_perm, perm_id):
        # the blind VST on all 90 samples is label-independent, so vst_var is
        # shared with the observed run; set it here so the null can also be
        # evaluated standalone
        _CTX.update(dev=dev, counts_dev=counts_dev, y=y_perm, src=src, sex=sex,
                    vst_var=_CTX.get('vst_var', blind_vst(counts).var(1)))
        rows = []
        skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=rc.SEED + perm_id)
        for fold_i, (tr, te) in enumerate(skf.split(np.zeros(len(y0)), y_perm), 1):
            _, frows, _ = _fold_worker_published((0, perm_id + 1, fold_i, tr, te))
            rows += [r for r in frows if r['representation'] == 'elastic_net_logit']
        oof_p = pd.DataFrame(rows)
        # group by the PERMUTED labels, not the original diagnosis
        grp = pd.Series(y_perm, index=dev.index)
        med = oof_p.groupby('subject').axis_position.median()
        g = grp.reindex(med.index).values
        return cliffs_delta(med[g == 0].values, med[g == 1].values)

    nulls = []
    for perm in range(n_perm):
        # archived s05_permutations.py convention: one rng per permutation,
        # seeded 777000 + perm_id
        rng = np.random.default_rng(777000 + perm)
        y_perm = np.round(Xd @ beta_y + rng.permutation(resid_y)).clip(0, 1).astype(int)
        if y_perm.sum() < 5 or (1 - y_perm).sum() < 5:
            y_perm = rng.permutation(y0)
        cd = run_folds_labels(y_perm, perm)
        nulls.append({'perm': perm + 1, 'null_cliffs_delta': cd,
                      'degenerate': False})
        print(f'[perm {perm + 1}/{n_perm}] Cliff delta = {cd:.3f}', flush=True)
    return pd.DataFrame(nulls)


def run(counts, meta, p=None, n_perm=0):
    p = p or rc.params()
    out = rc.out_dir(); sens = out / 'axis_sensitivity'
    sens.mkdir(parents=True, exist_ok=True)
    oof, diag = run_folds(counts, meta)
    oof.to_csv(sens / 'oof_positions_v90.csv', index=False)
    json.dump(diag, open(sens / 'fold_diagnostics_v90.json', 'w'), indent=1)
    dec = consensus_eval(oof)
    primary = en_primary_axis(oof)
    primary.to_csv(sens / 'primary_axis_v90_median.csv')
    json.dump(dec, open(sens / 'axis_decision_v90.json', 'w'), indent=1)
    print(f"[sensitivity] VST-90 median core Spearman = {dec['median_core_spearman']:.3f} "
          f"-> decision {dec['decision']} (published/archived: 0.694, MODEL_B)")
    if n_perm > 0:
        nulls = permutation_null(counts, meta, n_perm=n_perm)
        nulls.to_csv(sens / 'perm_null_cds.csv', index=False)
        obs = dec  # observed Cliff's delta computed from real-label EN axis:
        med = en_primary_axis(oof)
        grp = meta[meta.group.isin(rc.DEV_GROUPS)].group.reindex(med.index)
        cd_obs = cliffs_delta(med[grp == 'HC'].values, med[grp == 'PD'].values)
        res = {'observed_cliffs_delta': cd_obs,
               'null_median': float(nulls.null_cliffs_delta.median()),
               'null_p975': float(nulls.null_cliffs_delta.quantile(0.975)),
               'n_perm': int(n_perm),
               'convention': 'degenerate (0/0) folds imputed as Cliff delta 0'}
        json.dump(res, open(sens / 'perm_result_en.json', 'w'), indent=1)
        print(f"[sensitivity] observed Cliff delta = {cd_obs:.3f}")
    return oof, dec


if __name__ == '__main__':
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument('--n-perm', type=int, default=0,
                    help='label-permutation null size (0 = skip; archived = 100)')
    a = ap.parse_args()
    counts, meta = pl.load_counts(rc.data_dir() / 'counts_combined_raw.csv',
                                  rc.data_dir() / 'metadata_combined_clean.csv')
    run(counts, meta, n_perm=a.n_perm)
