# DE-IDENTIFIED PUBLICATION COPY of s3_s4_stats_original.py. Participant-level
# configuration (the study identifier prefix, the one special-case participant
# and the converter list) is supplied AT RUNTIME with the controlled-access
# data via the environment variables RBD_ID_PREFIX, RBD_SPECIAL_CASE_ID and
# RBD_CONVERTERS (comma-separated); it is intentionally NOT disclosed in the
# public package. 'P-RBD' below is a neutral placeholder prefix and matches no
# real participant. The original script with identifier literals is not part
# of this public repository.
"""Stages 3-4: cross-sectional (n=34) and longitudinal (n=16) statistics.

Conventions (locked):
- Axis = stored median-of-25-fold-models elastic_net_logit axis position
  (axis_position_iRBD_median25); HC/PD axis from primary_axis.csv (stored).
- Compact6: stored values = manuscript source (15 pairs, 31 baseline);
  reconstructed exact frozen chain = new samples + self-consistent sensitivity.
- Programmes: recomputed log2(CPM+1) chain (V3-validated, median err 0.0085).
- Tests: two-sided exact Wilcoxon signed-rank; sign-test sensitivity;
  BH within the pre-specified 9-programme family; converters descriptive only.
"""
import os
import pandas as pd, numpy as np, json, gc
from scipy import stats

# Paths are configurable for portability (RBD_* environment variables); the
# defaults are the original analysis-session archive locations. The original
# script with inline literals is not part of this public repository.
M = os.environ.get('RBD_ARCHIVE_DIR', '/mnt/results/outputs/pd_molecular_axis')
OUT = os.environ.get('RBD_SCORES_DIR', '/mnt/shared-workspace/shared/clinical_update/scores_out')
AUD = os.environ.get('RBD_COHORT_AUDIT_XLSX', '/mnt/results/q1_paper/08_clinical_update/tables/cohort_audit_tables.xlsx')
frozen_programmes = json.load(open(f'{M}/biological_validation/09_longitudinal/frozen_programmes.json'))

S = pd.read_csv(f'{OUT}/analysis_scores.csv', index_col=0)
S['axis'] = S['axis_position_iRBD_median25'].fillna(S['axis_position_stored'])

# ---------- cohort definitions ----------
meta = pd.read_csv(os.path.join(os.environ.get('RBD_DATA_DIR', 'data/original'), 'metadata_combined_clean.csv')).set_index('sample_id')
meta = meta[meta.count_matrix_sample_id.notna()]
# cross-sectional n=34: first available sample per iRBD participant (baseline first, then FU by timepoint)
irbd = meta[meta.group == 'RBD'].copy()
order = {'baseline': 0, 'followup': 1}
irbd = irbd.sort_values(['patient_id', 'order' if False else 'timepoint'])
first = {}
for pid, g in irbd.groupby('patient_id'):
    # prefer baseline; else FU1 before FU2
    rows = g.sort_index(key=lambda ix: ix.str.contains('FU2').astype(int)) if g.index.str.contains('FU').any() else g
    bl = g[~g.index.str.contains('FU')]
    first[pid] = bl.index[0] if len(bl) else g.index[0]
cs34 = S.loc[list(first.values())].copy()
cs34['patient_id'] = [meta.loc[s, 'patient_id'] for s in cs34.index]
fu_cohort_ids = set(meta_r.cohort_id) if 'meta_r' in dir() else None
meta_r = meta.reset_index()
fu_ids = set(meta_r[meta_r.cohort_id.str.contains('-FU')].sample_id)
cs34['is_fu_sample'] = [s in fu_ids for s in cs34.index]
cs31 = cs34[~cs34.is_fu_sample]
cs_new = cs34[cs34.is_fu_sample]

# longitudinal n=16 pairs from the cohort workbook
iv = pd.read_excel(AUD, sheet_name='dual_sample_intervals')
print('interval table columns:', iv.columns.tolist())
res = {}

# ---------- Stage 3: cross-sectional ----------
hc_axis = S[S.group == 'HC']['axis_position_stored'].dropna()
pd_axis = S[S.group == 'PD']['axis_position_stored'].dropna()
for tag, d in [('n34', cs34), ('n31', cs31)]:
    a = d['axis'].dropna()
    u = stats.mannwhitneyu(a, hc_axis, alternative='two-sided')
    auc = stats.mannwhitneyu(a, hc_axis, alternative='two-sided').statistic / (len(a) * len(hc_axis))
    res[f'cross_{tag}'] = {
        'n': int(len(a)), 'median': float(a.median()), 'min': float(a.min()), 'max': float(a.max()),
        'auc_vs_HC': float(auc), 'mw_p': float(u.pvalue),
        'cliffs_delta': float(2 * u.statistic / (len(a) * len(hc_axis)) - 1),
        'new_fu_samples': list(d.index[d.index.str.contains('FU')]),
    }
    print(f"cross {tag}: n={len(a)} median={a.median():.3f} range=[{a.min():.3f},{a.max():.3f}] AUC vs HC={auc:.3f} p={u.pvalue:.3g}")
# compact6: stored scale (31) vs reconstructed (3 new) — reported separately, never mixed
st = pd.read_csv(f'{M}/biomarker_panel_v2_FINAL/11_irbd_projection/baseline_iRBD_scores.csv').set_index('subject')
c6_31 = st[st.group == 'RBD']['compact6_score']
res['cross_compact6'] = {
    'stored_n31': {'median': float(c6_31.median()), 'min': float(c6_31.min()), 'max': float(c6_31.max())},
    'reconstructed_new3': {s: float(cs_new.compact6_reconstructed[s]) for s in cs_new.index},
    'reconstructed_n34_selfconsistent': {'median': float(cs34.compact6_reconstructed.median()),
                                          'min': float(cs34.compact6_reconstructed.min()),
                                          'max': float(cs34.compact6_reconstructed.max())},
}
print('cross compact6 stored31 median=%.3f; reconstructed n34 median=%.3f' % (
    c6_31.median(), cs34.compact6_reconstructed.median()))

# ---------- Stage 4: longitudinal n=16 ----------
import os as _os
_id_prefix = _os.environ.get('RBD_ID_PREFIX', 'P-RBD')
_spec_id = _os.environ.get('RBD_SPECIAL_CASE_ID', '')
_converters = set(filter(None, _os.environ.get('RBD_CONVERTERS', '').split(',')))
meta_r = meta.reset_index()
coh2sid = dict(zip(meta_r.cohort_id, meta_r.sample_id))
rows = []
for _, r in iv.iterrows():
    pid = r.iloc[0]
    if not str(pid).startswith(_id_prefix): continue
    if _spec_id and pid == _spec_id:
        t0_c, t1_c = coh2sid.get(f'{_spec_id}-FU1'), coh2sid.get(f'{_spec_id}-FU2')
    else:
        t0_c = coh2sid.get(pid); t1_c = coh2sid.get(f'{pid}-FU1', coh2sid.get(f'{pid}-FU2'))
    if t0_c is None or t1_c is None or t0_c not in S.index or t1_c not in S.index: continue
    fu_c = f'{pid}-FU1' if f'{pid}-FU1' in set(meta_r.cohort_id) else f'{pid}-FU2'
    row = {'patient_id': pid, 'bl_sid': t0_c, 'fu_sid': t1_c,
           'interval_yrs': float(r['interval_years']) if 'interval_years' in iv.columns else float(r.iloc[-1]),
           'is_converter': pid in _converters,
           'fu_cohort': fu_c}
    row['axis_bl'] = float(S.loc[t0_c, 'axis']); row['axis_fu'] = float(S.loc[t1_c, 'axis'])
    row['axis_delta'] = row['axis_fu'] - row['axis_bl']
    row['c6rec_bl'] = float(S.loc[t0_c, 'compact6_reconstructed']); row['c6rec_fu'] = float(S.loc[t1_c, 'compact6_reconstructed'])
    row['c6rec_delta'] = row['c6rec_fu'] - row['c6rec_bl']
    row['lib_bl'] = float(S.loc[t0_c, 'lib_size']); row['lib_fu'] = float(S.loc[t1_c, 'lib_size'])
    for prog in frozen_programmes:
        row[f'{prog}_delta'] = float(S.loc[t1_c, prog] - S.loc[t0_c, prog])
    rows.append(row)
P = pd.DataFrame(rows)
print(f'longitudinal pairs assembled: n={len(P)}')
assert len(P) == 16, 'expected 16 pairs'

def wilcoxon_exact(x):
    x = np.asarray(x, float); x = x[x != 0]
    if len(x) < 3: return np.nan, np.nan, len(x)
    w = stats.wilcoxon(x, alternative='two-sided', mode='exact')
    return float(w.statistic), float(w.pvalue), len(x)

def sign_test(x):
    x = np.asarray(x, float); x = x[x != 0]
    n = len(x); k = int((x > 0).sum())
    if n == 0: return np.nan, np.nan
    p = stats.binomtest(k, n, 0.5, alternative='two-sided').pvalue
    return k, float(p)

n_conv = P.is_converter.sum()
P_nonconv = P[~P.is_converter]
res['longitudinal_n16'] = {}
res['longitudinal_n15_sensitivity'] = {}

def axis_summary(P_, tag):
    d = P_['axis_delta'].to_numpy()
    _, p, nx = wilcoxon_exact(d)
    k, ps = sign_test(d)
    out = {'n': len(P_), 'n_pos': int((d > 0).sum()), 'n_neg': int((d < 0).sum()),
           'median_delta': float(np.median(d)), 'mean_delta': float(np.mean(d)),
           'wilcoxon_p': p, 'sign_pos': k, 'sign_p': ps}
    print(f'axis {tag}: n={len(P_)} +{out["n_pos"]}/- {out["n_neg"]} median={out["median_delta"]:+.3f} Wilcoxon p={p:.4g} sign p={ps:.3g}')
    return out

# stored axis deltas for the 15 original pairs (manuscript source); the runtime-configured
# special-case participant uses the same convention
pt = pd.read_csv(f'{M}/longitudinal/longitudinal_pairs_table.csv').set_index('patient_id')
P['axis_delta_stored'] = pt.reindex(P.patient_id)['delta'].to_numpy()
additional_pair_mask = P.patient_id == _spec_id
P.loc[additional_pair_mask, 'axis_delta_stored'] = P.loc[additional_pair_mask, 'axis_delta']
chk = pt.reindex(P_nonconv.patient_id)['delta'].to_numpy() - P_nonconv.set_index('patient_id').loc[P_nonconv.patient_id, 'axis_delta'].to_numpy()
dmax = float(np.abs(chk).max())
res['axis_delta_vs_stored_max_abs_diff'] = dmax
print(f'axis delta cross-check vs stored (15 pairs): max|diff|={dmax:.2e}')
P15 = P[P.patient_id != _spec_id]
res['longitudinal_n16']['axis'] = axis_summary(P.assign(axis_delta=P.axis_delta_stored), 'n=16 (15 archived pairs plus one additional pair)')
res['longitudinal_n15_sensitivity']['axis'] = axis_summary(P15.assign(axis_delta=P15.axis_delta_stored), 'n=15 original pairs')
res['longitudinal_n13_nonconverters'] = {'axis': axis_summary(P_nonconv, 'n=13 non-converters')}

# programmes: BH within 9-programme family (n=16 primary)
def prog_family(P_, tag):
    fam = {}
    for prog in frozen_programmes:
        d = P_[f'{prog}_delta'].to_numpy()
        _, p, nx = wilcoxon_exact(d)
        k, ps = sign_test(d)
        fam[prog] = {'n': len(P_), 'n_pos': int((d > 0).sum()), 'median_delta': float(np.median(d)),
                     'wilcoxon_p': p, 'sign_pos': k, 'sign_p': ps}
    pv = np.array([fam[p_]['wilcoxon_p'] for p_ in frozen_programmes])
    from statsmodels.stats.multitest import multipletests
    bh = multipletests(pv, method='fdr_bh')[1]
    for i, p_ in enumerate(frozen_programmes):
        fam[p_]['wilcoxon_p_BH'] = float(bh[i])
    print(f'programmes {tag}:')
    for p_ in frozen_programmes:
        f = fam[p_]
        print(f"  {p_:32s} +{f['n_pos']}/{f['n']} med={f['median_delta']:+.3f} p={f['wilcoxon_p']:.4g} BH={f['wilcoxon_p_BH']:.4g}")
    return fam

res['longitudinal_n16']['programmes'] = prog_family(P, 'n=16')
res['longitudinal_n15_sensitivity']['programmes'] = prog_family(P15, 'n=15 original pairs')
res['longitudinal_n13_nonconverters']['programmes'] = prog_family(P_nonconv, 'n=13 non-converters')

# compact6: stored 15-pair deltas (primary) + reconstructed n=16 (sensitivity)
lpd = pd.read_csv(f'{M}/biomarker_panel_v2_FINAL/12_longitudinal/longitudinal_panel_deltas.csv').set_index('patient_id')
c6_stored_delta = lpd.reindex(P.patient_id)['delta_compact6'].dropna().to_numpy()
_, p15, _ = wilcoxon_exact(c6_stored_delta)
k15, ps15 = sign_test(c6_stored_delta)
res['longitudinal_n16']['compact6_stored15'] = {'n': 15, 'n_pos': int((c6_stored_delta > 0).sum()),
    'median_delta': float(np.nanmedian(c6_stored_delta)), 'wilcoxon_p': p15, 'sign_pos': k15, 'sign_p': ps15}
print(f"compact6 stored 15: +{res['longitudinal_n16']['compact6_stored15']['n_pos']}/15 med={np.nanmedian(c6_stored_delta):+.3f} p={p15:.4g}")
_, p16r, _ = wilcoxon_exact(P.c6rec_delta)
k16r, ps16r = sign_test(P.c6rec_delta)
res['longitudinal_n16']['compact6_reconstructed16'] = {'n': 16, 'n_pos': int((P.c6rec_delta > 0).sum()),
    'median_delta': float(P.c6rec_delta.median()), 'wilcoxon_p': p16r, 'sign_pos': k16r, 'sign_p': ps16r}
print(f"compact6 reconstructed 16: +{res['longitudinal_n16']['compact6_reconstructed16']['n_pos']}/16 med={P.c6rec_delta.median():+.3f} p={p16r:.4g}")
# sensitivity: axis without panel control — stored 15 only (fold models not stored for the additional pair)
res['axis_without_panel_n15_note'] = 'fold models not stored; axis_wo reported at n=15 only'
lpd2 = lpd.reindex(P15.patient_id)
aw = lpd2.delta_axis_wo.dropna().to_numpy()
_, pwo, _ = wilcoxon_exact(aw)
res['longitudinal_n15_sensitivity']['axis_without_panel'] = {'n': len(aw), 'n_pos': int((aw > 0).sum()),
    'median_delta': float(np.median(aw)), 'wilcoxon_p': pwo}
print(f"axis-wo n=15: +{(aw > 0).sum()}/{len(aw)} p={pwo:.4g}")

# interval & depth sensitivity (n=16, axis)
rho_iv = stats.spearmanr(P.interval_yrs, P.axis_delta)
res['sensitivity'] = {
    'delta_axis_vs_interval_spearman': {'rho': float(rho_iv.statistic), 'p': float(rho_iv.pvalue)},
    'delta_axis_vs_log_libratio_spearman': None,
}
lr = np.log10(P.lib_fu / P.lib_bl)
rho_lib = stats.spearmanr(lr, P.axis_delta)
res['sensitivity']['delta_axis_vs_log_libratio_spearman'] = {'rho': float(rho_lib.statistic), 'p': float(rho_lib.pvalue)}
print(f"delta-axis vs interval: rho={rho_iv.statistic:+.3f} p={rho_iv.pvalue:.3g}; vs log10 lib-ratio rho={rho_lib.statistic:+.3f} p={rho_lib.pvalue:.3g}")

# leave-one-pair-out (axis, n=16)
loo = []
for i in range(len(P)):
    d = P.axis_delta.drop(index=P.index[i]).to_numpy()
    _, p, _ = wilcoxon_exact(d)
    loo.append(p)
res['sensitivity']['axis_leave_one_pair_out_p_range'] = [float(np.min(loo)), float(np.max(loo))]
print(f"axis LOO p range: [{min(loo):.4g}, {max(loo):.4g}]")

# converters descriptive
conv = P[P.is_converter]
res['converters_descriptive'] = [
    {'patient': r.patient_id, 'axis_bl': r.axis_bl, 'axis_fu': r.axis_fu, 'axis_delta': r.axis_delta,
     'c6rec_delta': r.c6rec_delta, 'interval_yrs': r.interval_yrs} for _, r in conv.iterrows()]
print('Converter count:', len(conv))

P.to_csv(f'{OUT}/longitudinal_pairs_n16.csv', index=False)
cs34.to_csv(f'{OUT}/cross_sectional_n34.csv')
json.dump(res, open(f'{OUT}/stages_3_4_results.json', 'w'), indent=1)
print('DONE')
