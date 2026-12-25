"""Supplementary Table 7. Eight signatures across six cell populations.

Two-sided donor-level Mann–Whitney tests with positive rank-biserial
effects for higher PD scores. BH adjustment covers all 48 comparisons.
See docs/dataset_accessions.md for staged Dataset A inputs.
"""
import os
from pathlib import Path
import argparse
import sys

import numpy as np
import pandas as pd
from scipy import stats

SIGNATURES8 = ['PD_molecular_state', 'TNF_NFkB_inflammatory', 'IFN_gamma', 'IFN_alpha',
               'innate_myeloid', 'antigen_presentation', 'RHO_RAC_GTPase', 'cytoskeleton']
CELLTYPES6 = ['B', 'CD4 T', 'CD8 T', 'DC', 'Mono', 'NK']  # minor 'other'/'other T' excluded


def bh_adjust(p):
    """Benjamini-Hochberg FDR over one pre-specified family."""
    p = np.asarray(p, float)
    n = len(p)
    o = np.argsort(p)
    ranked = p[o] * n / (np.arange(n) + 1)
    adj = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(n)
    out[o] = np.minimum(adj, 1.0)
    return out


def run(scores_fp, out_fp):
    ss = pd.read_csv(scores_fp, dtype={'donor': str})
    ss = ss[ss.signature.isin(SIGNATURES8) & ss.cell_type.isin(CELLTYPES6)]
    keys = ['donor', 'signature', 'cell_type']
    if ss[keys].isna().any().any() or ss.duplicated(keys).any():
        raise ValueError('Expected one score per donor, signature and cell population')
    if not ss.group.isin(['PD', 'CTRL']).all() or (ss.groupby('donor').group.nunique() != 1).any():
        raise ValueError('Expected a consistent PD or CTRL group per donor')
    if not np.isfinite(ss.score).all() or not np.isfinite(ss.n_cells).all() or (ss.n_cells <= 0).any():
        raise ValueError('Expected finite scores and positive cell counts')
    rows = []
    for sig, ssig in ss.groupby('signature'):
        for ct, sct in ssig.groupby('cell_type'):
            pd_scores = sct[sct.group == 'PD'].score.values
            hc_scores = sct[sct.group == 'CTRL'].score.values
            if len(pd_scores) < 3 or len(hc_scores) < 3:
                raise ValueError(f'Insufficient donors for {sig} / {ct}')
            res = stats.mannwhitneyu(pd_scores, hc_scores, alternative='two-sided')
            rb = 2 * res.statistic / (len(pd_scores) * len(hc_scores)) - 1
            rows.append({'signature': sig, 'cell_type': ct,
                         'n_PD': len(pd_scores), 'n_HC': len(hc_scores),
                         'median_PD': float(np.median(pd_scores)),
                         'median_HC': float(np.median(hc_scores)),
                         'effect_rank_biserial': float(rb), 'p': float(res.pvalue),
                         'median_cells_per_donor': int(sct.n_cells.median())})
    if len(rows) != 48:
        raise ValueError('Incomplete Table 7 family, expected 48 comparisons')
    res = pd.DataFrame(rows)
    res['p_BH'] = bh_adjust(res.p.values)
    Path(out_fp).parent.mkdir(parents=True, exist_ok=True)
    res.to_csv(out_fp, index=False)
    print(f'wrote {out_fp}: {len(res)} tests; '
          f'min BH {res.p_BH.min():.6g}; {(res.p_BH < 0.05).sum()} significant')


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--scores', help='donor-level signature scores CSV')
    ap.add_argument('--out', help='output CSV path')
    a = ap.parse_args()
    if not a.scores and os.getenv('RBD_MODE') == 'demo':
        sys.exit(0)
    root = Path(os.getenv('RBD_DATA_DIR', 'data/original'))
    output = Path(os.getenv('RBD_OUT_DIR', 'outputs'))
    run(a.scores or root / 'external/brain2025_signature_scores.csv',
        a.out or output / 'singlecell/localisation_tests.csv')
    sys.exit(0)
