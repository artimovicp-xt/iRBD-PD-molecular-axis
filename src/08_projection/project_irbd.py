"""project_irbd.py — post-lock projection of all iRBD-arm samples through the
25 outer-fold models (fold-projectable frozen scores).

RECONSTRUCTED driver (original s07_irbd.py not archived). Re-runs the exact
outer-fold preprocessing chain of the CONFIRMATORY axis pipeline and applies
each fold's FROZEN objects to the iRBD-arm samples. NOTHING is fitted on iRBD
data:
  - frozen gene eligibility, frozen training VST variance filter, frozen
    median-of-ratios reference (size factors for iRBD samples are computed
    against the frozen training reference — DESeq2 convention, no refitting);
  - frozen nuisance coefficients and frozen z-scaling, applied with the iRBD
    samples' OBSERVED source/sex covariates (reconstruction assumption A2:
    source/sex category levels aligned to the discovery cohort's levels);
  - no diagnosis term is needed or used: the nuisance correction subtracts
    only the fitted source+sex components (assumption A1 — the diagnosis
    coefficient of the training model is never applied to unlabelled samples);
  - test/iRBD diagnosis is NEVER used anywhere.

Anchoring: axis position = (s − HC_train_median)/(PD_train_median − HC_train_median),
with medians from each fold's TRAINING in-sample predictions of the same
deterministic model (same seed), per methods.md.

Outputs: rbd_projection_all_fits.csv (50 samples x 6 representations x 25 folds)
and per-sample median elastic-net positions (axis_position_iRBD_median25).
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.model_selection import StratifiedKFold

sys.path.insert(0, str(Path(__file__).parent.parent))
sys.path.insert(0, str(Path(__file__).parent.parent / '06_axis_pipeline'))
sys.path.insert(0, str(Path(__file__).parent.parent / '07_panel'))
import panel_lib as pl
import representations as reps
from run_axis_pipeline import (fit_fold_preprocessing, apply_fold_preprocessing,
                               fit_fold_models, apply_fold_models)
import repo_common as rc

_PROJ_CTX = {}

def _proj_fold(job):
    """One outer fold of frozen-object projection; reads shared state from _PROJ_CTX."""
    rep_i, repeat, fold_i, tr, te = job
    dev, counts = _PROJ_CTX['dev'], _PROJ_CTX['counts']
    y, src, sex = _PROJ_CTX['y'], _PROJ_CTX['src'], _PROJ_CTX['sex']
    rbd, rbd_src, rbd_sex = _PROJ_CTX['rbd'], _PROJ_CTX['rbd_src'], _PROJ_CTX['rbd_sex']
    tr_s = dev.index[tr]

    # ---- training-only preprocessing and models (same chain as the axis pipeline) ----
    Etr_counts = counts.loc[:, tr_s]                      # genes x training samples
    frozen = fit_fold_preprocessing(Etr_counts)
    L_tr = apply_fold_preprocessing(Etr_counts, frozen)
    fmods = fit_fold_models(L_tr, y[tr], src[tr], sex[tr])
    Ztr = apply_fold_models(L_tr, fmods, src[tr], sex[tr])

    # ---- iRBD: FROZEN objects, observed source/sex, no labels, no refitting ----
    Li = apply_fold_preprocessing(counts.loc[frozen['genes'], rbd.index], frozen)
    Zi = apply_fold_models(Li, fmods, rbd_src, rbd_sex)

    res = reps.score_all_representations(Ztr, y[tr], Zi)
    # training in-sample predictions of the same deterministic models (same
    # seed) — used ONLY for the anchor medians, per methods.md
    tr_pred = reps.score_all_representations(Ztr, y[tr], Ztr)

    rows = []
    for repr_name, (scores, chosen, extra) in res.items():
        tr_sc = tr_pred[repr_name][0]
        h = np.median(tr_sc[y[tr] == 0])
        pdd = np.median(tr_sc[y[tr] == 1])
        pos = (scores - h) / (pdd - h) if pdd != h else scores * 0.0
        for j, s in enumerate(rbd.index):
            rows.append({'subject': s, 'patient_id': rbd.loc[s, 'patient_id'],
                         'timepoint': rbd.loc[s, 'timepoint'], 'repeat': repeat,
                         'fold': fold_i, 'representation': repr_name,
                         'axis_position': pos[j]})
    return rows


def run(counts, meta, p=None):
    dev = meta[meta.group.isin(rc.DEV_GROUPS)]
    # restrict to iRBD samples with count data (2 QC-excluded baselines are
    # absent from the count matrix; archived projection covers 50 samples)
    rbd = meta[(meta.group == 'RBD') & meta.index.isin(counts.columns)]
    y = (dev.group == 'PD').astype(int).values
    src_levels = pd.Categorical(dev.source_dataset).categories
    src = pd.Categorical(dev.source_dataset, categories=src_levels).codes
    sex_levels = pd.Categorical(dev.sex).categories
    sex = pd.Categorical(dev.sex, categories=sex_levels).codes

    rbd_src = pd.Categorical(rbd.source_dataset, categories=src_levels).codes  # A2
    rbd_sex = pd.Categorical(rbd.sex, categories=sex_levels).codes

    _PROJ_CTX.update(dev=dev, counts=counts, y=y, src=src, sex=sex,
                     rbd=rbd, rbd_src=rbd_src, rbd_sex=rbd_sex)
    jobs = []
    for rep_i, repeat in enumerate(range(1, 6)):
        skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=rc.SEED + rep_i)
        for fold_i, (tr, te) in enumerate(skf.split(np.zeros(len(y)), y), 1):
            jobs.append((rep_i, repeat, fold_i, tr, te))
    n_workers = min(8, len(jobs))
    if n_workers > 1:
        import multiprocessing as mp_
        with mp_.get_context('fork').Pool(n_workers) as pool:
            all_rows = pool.map(_proj_fold, jobs)
    else:
        all_rows = [_proj_fold(j) for j in jobs]
    rows = [r for fr in all_rows for r in fr]

    out = rc.out_dir(); (out / 'projection').mkdir(parents=True, exist_ok=True)
    proj = pd.DataFrame(rows)
    proj.to_csv(out / 'projection' / 'rbd_projection_all_fits.csv', index=False)
    med25 = (proj[proj.representation == 'elastic_net_logit']
             .groupby('subject').axis_position.median().rename('axis_position_iRBD_median25'))
    med25.to_csv(out / 'projection' / 'irbd_median25.csv')
    return proj, med25

if __name__ == '__main__':
    counts, meta = pl.load_counts(rc.data_dir() / 'counts_combined_raw.csv',
                                  rc.data_dir() / 'metadata_combined_clean.csv')
    run(counts, meta)
