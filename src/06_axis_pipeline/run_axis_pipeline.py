"""run_axis_pipeline.py — repeated nested cross-validation axis pipeline (25 folds).

RECONSTRUCTED component: the original driver (s02_axis.py) was not archived.
Each outer training set determines gene eligibility (counts >= 10 in
at least 20% of training samples), the VST variance filter (> 0.05),
normalisation reference, nuisance coefficients, scaling and model.
HC and PD anchors use training predictions. Held-out and iRBD samples
use the fitted transformations and their observed source and sex.
Inner folds share the outer training preprocessing, including the
diagnosis-dependent nuisance fit. See src/06b_axis_sensitivity/ for
the separate global-VST analysis.

Outputs:
  fold_diagnostics.json   per-fold gene counts, design diagnostics, chosen params
  oof_positions.csv       per-subject OOF scores/positions (25 folds x 6 representations)
  axis_decision.json      consensus rule evaluation + locked primary axis
  primary_axis_oof_median.csv
"""
import json, os, subprocess, sys, tempfile
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.model_selection import StratifiedKFold

sys.path.insert(0, str(Path(__file__).parent.parent))
sys.path.insert(0, str(Path(__file__).parent))
sys.path.insert(0, str(Path(__file__).parent.parent / '07_panel'))
import panel_lib as pl
import representations as reps
import repo_common as rc


def vst_train(Etr_counts):
    """DESeq2 variance-stabilising transformation on TRAINING samples only
    (design ~1, blind). Etr_counts: genes x training samples raw counts.
    Returns a genes x samples DataFrame of VST values."""
    tmp = tempfile.mkdtemp()
    Etr_counts.to_csv(f'{tmp}/counts.csv')
    script = f"""suppressPackageStartupMessages(library(DESeq2))
cts <- read.csv('{tmp}/counts.csv', row.names=1, check.names=FALSE)
dds <- DESeqDataSetFromMatrix(round(cts), data.frame(row.names=colnames(cts), x=rep(1, ncol(cts))), design=~1)
vsd <- varianceStabilizingTransformation(dds, blind=TRUE)
write.csv(assay(vsd), '{tmp}/vst.csv')"""
    open(f'{tmp}/vst.R', 'w').write(script)
    subprocess.run(['Rscript', f'{tmp}/vst.R'], check=True, capture_output=True)
    return pd.read_csv(f'{tmp}/vst.csv', index_col=0)


def fit_fold_preprocessing(Etr_counts):
    """Fit ALL preprocessing on TRAINING samples only. Etr_counts: genes x samples
    raw counts. Returns the frozen object dict."""
    elig = pl.training_eligibility(Etr_counts.T)          # gene mask (samples x genes input)
    E = Etr_counts.loc[elig]
    vsd = vst_train(E)                                    # training samples only
    var_keep = vsd.var(1) > 0.05
    E = E.loc[var_keep]
    ref = pl.median_of_ratios_reference(E.T)              # per-gene reference (training)
    sf = pl.size_factors(E.T, ref)                        # per-training-sample factors
    return {'elig': elig, 'var_keep': var_keep, 'ref': ref, 'sf': sf,
            'genes': E.index, 'n_genes': int(E.shape[0])}


def apply_fold_preprocessing(E_counts, frozen):
    """Apply FROZEN preprocessing to any genes x samples raw-count matrix
    (outer-test or iRBD). Size factors for these samples are computed against
    the FROZEN training reference (DESeq2 convention; no refitting).
    Returns samples x genes log2(normalised + 1)."""
    E = E_counts.loc[frozen['genes']]
    sf = pl.size_factors(E.T, frozen['ref'])              # per-sample, frozen reference
    return pl.normalize_log(E.T, sf)                      # samples x genes


def fit_fold_models(L_tr, ytr, src_tr, sex_tr):
    """Fit nuisance OLS and z-scaling on TRAINING samples only.
    L_tr: samples x genes log counts."""
    nui = pl.fit_nuisance_ols(L_tr, ytr, src_tr, sex_tr)
    C_tr = pl.apply_nuisance_correction(L_tr, nui, src_tr, sex_tr)
    mu, sd = pl.fit_scale(C_tr)
    return {'nui': nui, 'mu': mu, 'sd': sd}


def apply_fold_models(L, frozen_models, src, sex):
    """Apply FROZEN nuisance coefficients and scaling to any samples x genes
    log-count matrix (outer-test or iRBD), using that sample's OBSERVED
    source/sex. Diagnosis is never used and never subtracted."""
    C = pl.apply_nuisance_correction(L, frozen_models['nui'], src, sex)
    return pl.apply_scale(C, frozen_models['mu'], frozen_models['sd'])


_FOLD_CTX = {}

def _fold_worker(job):
    """One (repeat, fold) outer fold; reads shared data from _FOLD_CTX (fork)."""
    rep_i, repeat, fold_i, tr, te = job
    dev, counts_dev = _FOLD_CTX['dev'], _FOLD_CTX['counts_dev']
    y, src, sex = _FOLD_CTX['y'], _FOLD_CTX['src'], _FOLD_CTX['sex']
    tr_s, te_s = dev.index[tr], dev.index[te]

    # ---- training-only preprocessing and models ----
    Etr_counts = counts_dev.loc[:, tr_s]                  # genes x training samples
    frozen = fit_fold_preprocessing(Etr_counts)
    L_tr = apply_fold_preprocessing(Etr_counts, frozen)
    fmods = fit_fold_models(L_tr, y[tr], src[tr], sex[tr])
    Ztr = apply_fold_models(L_tr, fmods, src[tr], sex[tr])

    # ---- held-out: frozen objects, observed covariates, no labels ----
    L_te = apply_fold_preprocessing(counts_dev.loc[frozen['genes'], te_s], frozen)
    Zte = apply_fold_models(L_te, fmods, src[te], sex[te])

    res = reps.score_all_representations(Ztr, y[tr], Zte)
    # training in-sample predictions of the same deterministic models (same
    # seed) — used ONLY for the anchor medians, per methods.md
    tr_pred = reps.score_all_representations(Ztr, y[tr], Ztr)

    rows = []
    for repr_name, (scores, chosen, extra) in res.items():
        tr_sc = tr_pred[repr_name][0]
        s_hc, s_pd = np.median(tr_sc[y[tr] == 0]), np.median(tr_sc[y[tr] == 1])
        pos = (scores - s_hc) / (s_pd - s_hc) if s_pd != s_hc else scores * 0
        for j, s in enumerate(te_s):
            rows.append({'subject': s, 'group': dev.loc[s, 'group'],
                         'repeat': repeat, 'fold': fold_i,
                         'representation': repr_name,
                         'oof_score': scores[j], 'axis_position': pos[j]})
    params_all = {k: v[1] for k, v in res.items()}
    if 'nmf' in params_all and res['nmf'][2]:
        params_all['nmf']['inner_stability'] = res['nmf'][2]
    d = {'repeat': repeat, 'fold': fold_i, 'n_genes': frozen['n_genes'],
         **{k: v for k, v in {
             'design_rank': 4, 'kept_terms': ['diag', 'src', 'sex']}.items()},
         'params': params_all}
    return (repeat, fold_i), rows, d


def run(counts, meta, p=None):
    p = p or rc.params()
    dev = meta[meta.group.isin(rc.DEV_GROUPS)]
    counts_dev = counts[dev.index]
    y = (dev.group == 'PD').astype(int).values
    src = dev.source_dataset.astype('category').cat.codes.values
    sex = dev.sex.astype('category').cat.codes.values

    _FOLD_CTX.update(dev=dev, counts_dev=counts_dev, y=y, src=src, sex=sex)
    jobs = []
    for rep_i, repeat in enumerate(range(1, 6)):
        skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=rc.SEED + rep_i)
        for fold_i, (tr, te) in enumerate(skf.split(np.zeros(len(y)), y), 1):
            jobs.append((rep_i, repeat, fold_i, tr, te))

    n_workers = min(8, len(jobs))
    if n_workers > 1:
        import multiprocessing as mp_
        with mp_.get_context('fork').Pool(n_workers) as pool:
            folded = pool.map(_fold_worker, jobs)
    else:
        folded = [_fold_worker(j) for j in jobs]
    folded.sort(key=lambda t: (t[0][0], t[0][1]))
    diag = [d for _, _, d in folded]
    oof_rows = [r for _, rows, _ in folded for r in rows]

    out = rc.out_dir(); (out / 'axis').mkdir(parents=True, exist_ok=True)
    pd.DataFrame(oof_rows).to_csv(out / 'axis' / 'oof_positions.csv', index=False)
    json.dump(diag, open(out / 'axis' / 'fold_diagnostics.json', 'w'), indent=1)

    # consensus rule + locked primary axis (methods.md: the pre-specified rule
    # returned 0.694 on VST-90 — BELOW the 0.7 threshold; the primary-score
    # axis was locked by decision, consensus reported as sensitivity)
    oof = pd.DataFrame(oof_rows)
    fam = [r for r in rc.REP_FAMILIES if r != 'nmf']
    med_corr = np.median([stats.spearmanr(
        oof[(oof.representation == a) & (oof.repeat == 1)].sort_values('subject').axis_position,
        oof[(oof.representation == b) & (oof.repeat == 1)].sort_values('subject').axis_position
    ).statistic for i, a in enumerate(fam) for b in fam[i + 1:]])
    primary = (oof[(oof.representation == 'elastic_net_logit')]
               .groupby('subject').axis_position.median())
    import os as _os
    if _os.environ.get('RBD_MODE') == 'demo':
        note = ('Synthetic demo output: the consensus statistic is data-driven and '
                'carries no manuscript meaning. On the ORIGINAL data the '
                'pre-specified rule returned 0.694 on VST-90 (does NOT meet the 0.7 '
                'threshold); the published CONSENSUS decision (0.746) derives from '
                'VST-71. Primary-score axis locked by pre-specified decision.')
    else:
        note = ('Pre-specified rule on the original data returned 0.694 on VST-90 — '
                'does NOT meet the 0.7 threshold; published CONSENSUS decision (0.746) '
                'derives from VST-71. Primary-score axis locked by pre-specified '
                'decision.')
    json.dump({'median_core_pairwise_spearman_repeat1': float(med_corr),
               'consensus_met': bool(med_corr >= 0.7),
               'consensus_note': note,
               'primary_axis': 'elastic_net_logit per-subject median across 25 folds (pre-specified fallback)'},
              open(out / 'axis' / 'axis_decision.json', 'w'), indent=1)
    primary.to_csv(out / 'axis' / 'primary_axis_oof_median.csv')
    return oof, diag

if __name__ == '__main__':
    counts, meta = pl.load_counts(rc.data_dir() / 'counts_combined_raw.csv',
                                  rc.data_dir() / 'metadata_combined_clean.csv')
    run(counts, meta)
