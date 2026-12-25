"""Rebuild Supplementary Table 9 for 16 participants with paired samples.

Supply participant identifiers through the controlled runtime configuration.
The two axis scales serve different purposes.
  - axis_delta_stored: longitudinal change (11/16 increases, median +0.129,
    P = 0.159). One pair uses a reconstructed projection identified through
    RBD_SPECIAL_CASE_ID.
  - axis_delta: reconstructed iRBD-referenced scale for within-person
    programme–axis correlations.
"""
import os
import numpy as np
import pandas as pd
from scipy import stats
import openpyxl

# Paths are configurable for portability (RBD_* environment variables); the
# defaults are the original analysis-session archive locations. The original
# script with inline literals is not part of this public repository.
SRC = os.environ.get('RBD_PAIRS_CSV', '/mnt/results/q1_paper/08_clinical_update/tables/longitudinal_pairs_n16.csv')
WB_IN = os.environ.get('RBD_SUPP_XLSX_IN', '/mnt/results/q1_paper/manuscript_final_draft/03_supplementary_tables.xlsx')
WB_OUT = os.environ.get('RBD_SUPP_XLSX_OUT', 'supplementary_tables_rev5.xlsx')

P = pd.read_csv(SRC)
assert len(P) == 16 and P.is_converter.sum() == 3

PROGS = ['PD_molecular_state', 'TNF_NFkB_inflammatory', 'IFN_gamma', 'IFN_alpha',
         'innate_myeloid', 'antigen_presentation', 'RHO_RAC_GTPase', 'cytoskeleton',
         'activated_monocyte_identity']


def wilcoxon_exact(x):
    x = np.asarray(x, float); x = x[x != 0]
    if len(x) < 3:
        return np.nan, np.nan, len(x)
    w = stats.wilcoxon(x, alternative='two-sided', mode='exact')
    return float(w.statistic), float(w.pvalue), len(x)


def sign_test(x):
    x = np.asarray(x, float); x = x[x != 0]
    n = len(x); k = int((x > 0).sum())
    if n == 0:
        return np.nan, np.nan
    return k, float(stats.binomtest(k, n, 0.5, alternative='two-sided').pvalue)


def bh(p):
    p = np.asarray(p, float); n = len(p)
    o = np.argsort(p); ranked = p[o] * n / (np.arange(n) + 1)
    adj = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(n); out[o] = np.minimum(adj, 1.0)
    return out


# ---------------- verify published claims ----------------
d_ax = P.axis_delta_stored.to_numpy()
_, p_axis, _ = wilcoxon_exact(d_ax)
print(f"axis(stored): +{(d_ax > 0).sum()}/16 median {np.median(d_ax):+.3f} p={p_axis:.4g}")
assert (d_ax > 0).sum() == 11 and round(np.median(d_ax), 3) == 0.129
assert abs(p_axis - 0.159) < 0.001

d_c6 = P.c6rec_delta.to_numpy()
_, p_c6, _ = wilcoxon_exact(d_c6)
print(f"c6rec:        +{(d_c6 > 0).sum()}/16 median {np.median(d_c6):+.3f} p={p_c6:.4g}")
assert (d_c6 > 0).sum() == 11 and round(np.median(d_c6), 3) == 0.181
assert abs(p_c6 - 0.130) < 0.001

rho_pa, prho_pa = stats.spearmanr(P.c6rec_delta, P.axis_delta)
print(f"panel-axis(reconstructed) Spearman rho={rho_pa:.3f} p={prho_pa:.4g}")
assert round(rho_pa, 2) == 0.63 and round(prho_pa, 4) == 0.0086

conv = P[P.is_converter]
print("converter axis deltas (stored):", [round(v, 2) for v in conv.axis_delta_stored])
assert np.allclose(np.sort(conv.axis_delta_stored), [0.1771, 0.3860, 1.3502], atol=0.0005)

# ---------------- S9: per-participant paired table ----------------
s9 = P[['patient_id', 'is_converter', 'fu_cohort', 'interval_yrs',
        'axis_delta_stored', 'axis_delta',
        'c6rec_bl', 'c6rec_fu', 'c6rec_delta', 'lib_bl', 'lib_fu']].copy()
s9 = s9.rename(columns={'axis_delta': 'axis_delta_reconstructed'})

# ---------------- S9b: per-participant programme deltas (long format) ----------------
rows = []
for _, r in P.iterrows():
    for prog in PROGS:
        rows.append({'patient': r.patient_id, 'programme': prog,
                     'delta': r[f'{prog}_delta'], 'is_converter': bool(r.is_converter)})
s9b = pd.DataFrame(rows)

# ---------------- S9c: programme Wilcoxon at n=16 ----------------
recs = []
for prog in PROGS:
    d = P[f'{prog}_delta'].to_numpy(float)
    _, p, _ = wilcoxon_exact(d)
    k, ps = sign_test(d)
    recs.append({'programme': prog, 'n_pairs': 16,
                 'n_up': int((d > 0).sum()), 'n_down': int((d < 0).sum()),
                 'median_delta': float(np.median(d)), 'mean_delta': float(np.mean(d)),
                 'wilcoxon_p': p, 'sign_test_p': ps})
s9c = pd.DataFrame(recs)
s9c['wilcoxon_BH'] = bh(s9c['wilcoxon_p'].values)
s9c = s9c.sort_values('wilcoxon_p').reset_index(drop=True)

pd_state = s9c[s9c.programme == 'PD_molecular_state'].iloc[0]
mono = s9c[s9c.programme == 'activated_monocyte_identity'].iloc[0]
print(f"PD_molecular_state: +{pd_state.n_up}/16 p={pd_state.wilcoxon_p:.4g} BH={pd_state.wilcoxon_BH:.4g}")
print(f"activated_monocyte: +{mono.n_up}/16 p={mono.wilcoxon_p:.4g} BH={mono.wilcoxon_BH:.4g}")
assert pd_state.n_up == 13 and round(pd_state.wilcoxon_p, 4) == 0.0042
assert round(pd_state.wilcoxon_BH, 3) == 0.038
assert mono.n_up == 12 and round(mono.wilcoxon_p, 3) == 0.044
assert round(mono.wilcoxon_BH, 3) == 0.199

# ---------------- S9d: programme delta vs axis delta Spearman at n=16 ----------------
# published range rho=0.53-0.71 -> reconstructed axis scale
recs = []
for prog in PROGS:
    rho_, p_ = stats.spearmanr(P[f'{prog}_delta'], P['axis_delta'])
    recs.append({'programme': prog, 'n_pairs': 16,
                 'spearman_rho': float(rho_), 'spearman_p': float(p_)})
s9d = pd.DataFrame(recs)
s9d['spearman_BH'] = bh(s9d['spearman_p'].values)
s9d = s9d.sort_values('spearman_rho', ascending=False).reset_index(drop=True)
print("S9d rho range:", round(s9d.spearman_rho.min(), 2), "-", round(s9d.spearman_rho.max(), 2))
assert round(s9d.spearman_rho.min(), 2) == 0.53 and round(s9d.spearman_rho.max(), 2) == 0.71

# ---------------- write workbook ----------------
wb = openpyxl.load_workbook(WB_IN)


def replace_sheet(wb, name, df, note=None):
    if name in wb.sheetnames:
        del wb[name]
    ws = wb.create_sheet(name)
    ws.append(list(df.columns))
    for _, r in df.iterrows():
        ws.append(list(r.values))
    if note:
        ws.append([])
        ws.append([note])
    return ws


replace_sheet(wb, 'S9_longitudinal_paired', s9,
              note='Definitive longitudinal cohort: 16 dual-sample participants (32 samples); '
                  'three phenoconverted by the second sample. axis_delta_stored = change in '
                  'reference molecular-state axis position on the published stored scale (for '
                  'the runtime-configured special-case participant, absent from the original 15-pair '
                  'stored table, the reconstructed '
                  'projection value is used); axis_delta_reconstructed = same axis on the '
                  'reconstructed iRBD-referenced projection scale used for within-person correlation '
                  'analyses; c6rec = reconstructed six-gene compact-panel score; lib = sequencing '
                  'library size. Legacy n=15 technical-control analyses (alternative CPM '
                  'normalisation, leave-extreme-out, axis-without-panel-genes) are not part of this '
                  'table.')
replace_sheet(wb, 'S9b_programme_deltas', s9b,
              note='Within-person programme-score deltas for the nine frozen longitudinal programmes, '
                  'n=16 dual-sample participants. Deltas are the primary quantities used for '
                  'inference.')
replace_sheet(wb, 'S9c_programme_wilcoxon', s9c,
              note='Two-sided exact Wilcoxon signed-rank tests against zero, n=16 dual-sample '
                  'participants; Benjamini-Hochberg correction across the nine programmes.')
replace_sheet(wb, 'S9d_programme_spearman', s9d,
              note='Spearman correlation between within-person programme delta and reconstructed '
                  'axis delta, n=16 dual-sample participants; Benjamini-Hochberg '
                  'correction across the nine programmes.')

wb.save(WB_OUT)
print('saved', WB_OUT)

# ---------------- verify S10 detection rates ----------------
wb2 = openpyxl.load_workbook(WB_OUT)
ws10 = wb2['S10_assay_readiness']
hdr = [c for c in ws10.values][0]
print('S10 columns:', hdr)
for row in ws10.iter_rows(min_row=2, values_only=True):
    if row[0] in ('ADAMTSL4', 'IRS2', 'LRP1'):
        print(row)
