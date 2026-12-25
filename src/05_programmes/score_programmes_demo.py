"""score_programmes_demo.py — self-contained DEMO programme scorer.

The demo estimates parameters from synthetic data. Full mode uses the
archived objects listed in score_programmes.py. Synthetic processing includes

  - median-of-ratios reference over all-positive genes of the 40 training
    (HC+PD) samples; per-sample size factors; log2(norm+1);
  - OLS nuisance ~ source + sex subtracting ONLY source + sex;
  - training-derived centre/SD (demo analogue of the frozen z-parameters);
  - programme scores = mean of direction * log2(CPM+1) over the locked
    oriented genes (synthetic gene_sets/locked_signatures.csv).

Outputs programme_scores.csv (9 programme columns, indexed by sample_id),
using the same output layout as the study workflow.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent.parent))
import repo_common as rc

PROGRAMMES = ['PD_molecular_state', 'TNF_NFkB_inflammatory', 'IFN_gamma', 'IFN_alpha',
              'innate_myeloid', 'antigen_presentation', 'RHO_RAC_GTPase',
              'cytoskeleton', 'activated_monocyte_identity']


def size_factors(E, ref):
    with np.errstate(divide='ignore', invalid='ignore'):
        ratios = E / ref[None, :]
    sf = np.nanmedian(ratios, axis=1)
    bad = ~np.isfinite(sf) | (sf <= 0)
    if bad.any():
        sf[bad] = E.sum(axis=1)[bad] / np.median(E.sum(axis=1))
    return sf


def main():
    data = rc.data_dir()
    counts = pd.read_csv(data / 'counts_combined_raw.csv', index_col=0)
    meta = pd.read_csv(data / 'metadata_combined_clean.csv', index_col='sample_id')
    meta = meta[meta.index.isin(counts.columns)]
    counts = counts[meta.index]
    Xs = counts.T  # samples x genes

    train = meta[meta.group.isin(rc.DEV_GROUPS)]
    tr_pos = [Xs.index.get_loc(s) for s in train.index]
    E40 = Xs.to_numpy(dtype=np.float64)[tr_pos]
    ok = (E40 > 0).all(axis=0)
    ref = np.full(E40.shape[1], np.nan)
    ref[ok] = np.exp(np.log(E40[:, ok]).mean(axis=0))
    print(f'[demo programmes] reference genes (all-positive): {int(ok.sum())}')

    sf40 = size_factors(E40, ref)
    L40 = np.log2(E40 / sf40[:, None] + 1)
    y = (train.group == 'PD').astype(int).to_numpy()
    # binary source indicator vs the first observed source level (demo analogue
    # of the original chain's `source_dataset == 'new'`)
    _ref_src = pd.factorize(train.source_dataset)[0][0]
    src40 = (pd.factorize(train.source_dataset)[0] != _ref_src).astype(int)
    sex40 = (train.sex == 'M').astype(int).to_numpy()
    D = np.column_stack([np.ones(40), y, src40, sex40])
    B = np.linalg.pinv(D.T @ D) @ D.T @ L40
    C40 = L40 - (src40[:, None] * B[2:3, :] + sex40[:, None] * B[3:4, :])
    mu40 = C40.mean(axis=0)
    sd40 = C40.std(axis=0, ddof=1)

    Eall = Xs.to_numpy(dtype=np.float64)
    sf_all = size_factors(Eall, ref)
    Lall = np.log2(Eall / sf_all[:, None] + 1)
    all_src = (pd.factorize(meta.source_dataset)[0] != _ref_src).astype(int)
    all_sex = (meta.sex == 'M').astype(int).to_numpy()
    Call = Lall - (all_src[:, None] * B[2:3, :] + all_sex[:, None] * B[3:4, :])
    pos40 = np.array(tr_pos)
    Z40 = (Call[pos40] - mu40[None, :]) / sd40[None, :]
    print(f'[demo programmes] demo frozen-chain z-params: {Z40.shape[1]} genes')

    locked = pd.read_csv(data / 'gene_sets' / 'locked_signatures.csv')
    lib = Eall.sum(axis=1)
    Lcpm = np.log2(Eall / lib[:, None] * 1e6 + 1)
    col_pos = {g: i for i, g in enumerate(Xs.columns)}

    out = rc.out_dir();
    (out / 'programmes').mkdir(parents=True, exist_ok=True)
    scores = pd.DataFrame(index=Xs.index)
    for prog in PROGRAMMES:
        sub = locked[locked.signature == prog]
        av = [(col_pos[g], d) for g, d in zip(sub.gene, sub.direction) if g in col_pos]
        if len(av) < 5:
            print(f'[demo programmes] WARN: {prog} has <5 mappable genes; filling NaN')
            scores[prog] = np.nan
            continue
        idx = np.array([a[0] for a in av])
        d2 = np.array([a[1] for a in av], float)
        scores[prog] = (Lcpm[:, idx] * d2[None, :]).mean(axis=1)
    scores.to_csv(out / 'programmes' / 'programme_scores.csv', index_label='sample_id')
    print(f'[demo programmes] wrote {scores.shape} -> programme_scores.csv (synthetic)')


if __name__ == '__main__':
    main()
