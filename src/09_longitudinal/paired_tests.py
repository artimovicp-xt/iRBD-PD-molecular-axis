"""Reconstructed paired analysis of 16 participants with two iRBD samples.

T0 is the first available sample. The 34 index samples and 16 subsequent
samples yield 16 pairs. T1 is the second available sample for each paired participant.

Archived results for the 16 pairs (two-sided exact Wilcoxon signed-rank):
  Axis position increased in 11 pairs (median change +0.129, P = 0.159).
  The PD molecular-state programme increased in 13 pairs (median change
  +0.885, P = 0.0042, BH-adjusted P = 0.038 across nine programmes).

The archived axis changes and reconstructed scores are distinct inputs.
See verification/verification_manifest.tsv for the comparison.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).parent.parent))
import repo_common as rc

PROGRAMMES = ['PD_molecular_state', 'TNF_NFkB_inflammatory', 'IFN_gamma', 'IFN_alpha',
              'innate_myeloid', 'antigen_presentation', 'RHO_RAC_GTPase',
              'cytoskeleton', 'activated_monocyte_identity']


def bh(p):
    p = np.asarray(p, float)
    n = len(p)
    o = np.argsort(p)
    q = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    out = np.empty(n)
    out[o] = np.clip(q, 0, 1)
    return out


def run(scores, pairs_fp=None, axis_col='axis_position_stored'):
    """Longitudinal paired tests on the 16 archived pairs.

    pairs_fp: the curated longitudinal_pairs_n16.csv (bl_sid/fu_sid) defines
    the published 16-pair design; the reconstructed index rule is not used
    here because the curated pair table is the manuscript source. FULL mode
    requires this controlled-access table in the data directory."""
    if pairs_fp is None:
        local = rc.data_dir() / 'longitudinal_pairs_n16.csv'
        if rc.mode() == 'full':
            if not local.exists():
                raise FileNotFoundError(
                    f'full mode requires the curated analytical T1 table '
                    f'(longitudinal_pairs_n16.csv, controlled access) in the '
                    f'data directory ({rc.data_dir()}); raw timepoint flags '
                    'must not be used to derive the 16 pairs')
            pairs_fp = local
        elif local.exists():
            pairs_fp = local
        else:
            pairs_fp = None   # demo: no curated table; derive pairs from scores
    lp = pd.read_csv(pairs_fp) if pairs_fp is not None else None
    # demo fallback: no curated pair table, or the pair sample ids don't match
    # this dataset -> derive the paired design from the scores table's own
    # patient/timepoint columns
    if lp is None or int(lp.bl_sid.isin(scores.index).sum()) < (len(lp) if lp is not None else 8) // 2:
        if 'patient_id' not in scores.columns:
            cohort = (rc.out_dir() / 'cohort' / 'cohort_table.csv')
            if cohort.exists():
                c = pd.read_csv(cohort, index_col=0)
                scores = scores.join(c[['patient_id', 'timepoint']], how='left')
        t0 = scores[scores.timepoint == 'T0'].dropna(subset=['patient_id'])
        t1 = scores[scores.timepoint == 'T1'].dropna(subset=['patient_id'])
        common = sorted(set(t0.patient_id) & set(t1.patient_id))
        if len(common) < 8:
            raise KeyError(f'only {len(common)} paired participants derivable; '
                           'cannot form the paired design')
        lp = pd.DataFrame({
            'bl_sid': [t0.index[t0.patient_id == p][0] for p in common],
            'fu_sid': [t1.index[t1.patient_id == p][0] for p in common]})
    prog_scores = scores[PROGRAMMES]
    a_rows, b_rows = [], []
    bl, fu = lp.bl_sid.values, lp.fu_sid.values
    axis_d = (scores.loc[fu, axis_col].values - scores.loc[bl, axis_col].values)
    for prog in PROGRAMMES:
        d = (prog_scores.loc[fu, prog].values - prog_scores.loc[bl, prog].values)
        b_, f_ = scores.loc[bl, prog].values, scores.loc[fu, prog].values
        # The archived P values correspond to the exact two-sided test.
        w = stats.wilcoxon(b_, f_, alternative='two-sided', method='exact')
        a_rows.append({'programme': prog, 'n_pairs': len(d),
                       'n_up': int((d > 0).sum()), 'n_down': int((d < 0).sum()),
                       'median_delta': float(np.median(d)), 'mean_delta': float(np.mean(d)),
                       'wilcoxon_p': float(w.pvalue)})
    a = pd.DataFrame(a_rows)
    a['sign_test_p'] = [float(stats.binomtest(int(r.n_up), r.n_pairs, 0.5).pvalue)
                        for r in a.itertuples()]
    a['wilcoxon_BH'] = bh(a.wilcoxon_p)

    for prog in PROGRAMMES:
        dp = (prog_scores.loc[fu, prog].values - prog_scores.loc[bl, prog].values)
        rho = stats.spearmanr(dp, axis_d)
        b_rows.append({'programme': prog, 'n_pairs': len(dp),
                       'spearman_rho': float(rho.statistic), 'spearman_p': float(rho.pvalue)})
    b = pd.DataFrame(b_rows)
    # Question B BH over the 8-test family (PD_molecular_state = the axis's own
    # programme is reported but excluded from the family, per the archived record)
    fam = b[b.programme != 'PD_molecular_state']
    b['spearman_BH'] = np.nan
    b.loc[fam.index, 'spearman_BH'] = bh(fam.spearman_p)
    return a, b


def assemble_scores():
    """Assemble the analysis_scores table from pipeline outputs (cohort +
    programme scores + axis positions) when no analysis_scores.csv is staged."""
    out = rc.out_dir()
    cohort = pd.read_csv(out / 'cohort' / 'cohort_table.csv', index_col=0)
    prog = pd.read_csv(out / 'programmes' / 'programme_scores.csv', index_col=0)
    s = cohort.join(prog, how='left')
    # axis position: dev subjects from OOF medians; iRBD arm from the frozen 25-fold projection
    dev_ax = pd.read_csv(out / 'axis' / 'primary_axis_oof_median.csv', index_col=0)
    rbd_ax = pd.read_csv(out / 'projection' / 'irbd_median25.csv', index_col=0)
    s['axis_position_stored'] = dev_ax.iloc[:, 0].reindex(s.index)
    s.loc[rbd_ax.index, 'axis_position_stored'] = rbd_ax.iloc[:, 0]
    return s


if __name__ == '__main__':
    fp = rc.data_dir() / 'analysis_scores.csv'
    if fp.exists():
        s = pd.read_csv(fp, index_col=0)
    else:
        s = assemble_scores()
    a, b = run(s)
    out = rc.out_dir(); (out / 'longitudinal').mkdir(parents=True, exist_ok=True)
    a.to_csv(out / 'longitudinal' / 'question_a_wilcoxon_16pairs.csv', index=False)
    b.to_csv(out / 'longitudinal' / 'question_b_spearman_16pairs.csv', index=False)
    print(a.to_string(index=False))
