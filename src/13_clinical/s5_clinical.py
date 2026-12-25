"""Stages 5-6: clinical-transcriptomic associations (n=34) + PD RBD-timing descriptives.
# Archived paths refer to the controlled study environment. Adapt locally before use.

Archived ten-test family: MDS-UPDRS III, MoCA, NMSS item 26, RBDSQ, log(LR total 2019)
  x 2 transcriptomic outcomes (frozen-axis position; reconstructed-chain compact6)
  -> 10 tests, BH corrected. Exploratory framing; no prognostic modelling.
Supplementary Table 13 applies BH correction to eight correlations, excluding
NMSS item 26. The table reports this item separately in men. The adjusted
P values computed here refer to the ten-test family.
Secondary (nominal): ESS, BDI-II, constipation, hyposmia, pPD 2019 (+ non-ceiling sensitivity).
"""
import pandas as pd, numpy as np, json
from scipy import stats
import statsmodels.api as sm

M = '/mnt/results/outputs/pd_molecular_axis'
OUT = '/mnt/shared-workspace/shared/clinical_update/scores_out'
XL = '/mnt/user-uploads/transkriptomika - klinické dáta.xlsx'

# ---- clinical Excel ----
xl = pd.read_excel(XL, sheet_name='transkriptóm', header=None)
d = xl.iloc[2:].copy()
clin = pd.DataFrame({
    'finID': d[0].astype(str).str.strip(),
    'ke_id': d[2],
    'date': d[5],
    'dg': d[8],
    'age': pd.to_numeric(d[10], errors='coerce'),
    'sex': d[11],
    'rbdsq': pd.to_numeric(d[27], errors='coerce'),
    'updrs3': pd.to_numeric(d[30], errors='coerce'),
    'hyposmia': d[33],
    'constipation': d[35],
    'ess': pd.to_numeric(d[36], errors='coerce'),
    'nmss': pd.to_numeric(d[42], errors='coerce'),
    'bdi': pd.to_numeric(d[46], errors='coerce'),
    'moca': pd.to_numeric(d[49], errors='coerce'),
    'lr2019': pd.to_numeric(d[52], errors='coerce'),
    'ppd2019': pd.to_numeric(d[57], errors='coerce'),
    'rbd_presence': d[66],
    'rbd_timing': d[67],
})
clin['finID_prefix'] = clin.finID.str.replace('_', '-', regex=False)
print(f'clinical rows: {len(clin)}')

# ---- participant-to-sample mapping ----
fm = pd.read_excel('/mnt/results/q1_paper/08_clinical_update/tables/cohort_audit_tables.xlsx', sheet_name='full_mapping')
smap = fm[['finID_prefix', 'sample_id']].dropna().drop_duplicates('finID_prefix')
clin = clin.merge(smap, on='finID_prefix', how='left')
print('clinical rows with sample match:', clin.sample_id.notna().sum())

# ---- n=34 cross-sectional ----
cs = pd.read_csv(f'{OUT}/cross_sectional_n34.csv', index_col=0)
m = cs.join(clin.set_index('sample_id')[['updrs3', 'moca', 'nmss', 'rbdsq', 'lr2019', 'ess', 'bdi',
                                          'constipation', 'hyposmia', 'ppd2019', 'sex']].rename(
    columns={'sex': 'sex_clin'}), how='left')
m['age'] = cs['age']  # metadata age already in cs
m['sex_clin'] = m['sex_clin'].fillna(cs['sex'])
m['log_lr2019'] = np.log(m['lr2019'].where(m['lr2019'] > 0))
print(f'merged n34: {len(m)}; clinical non-null: ' +
      ', '.join(f'{c}={m[c].notna().sum()}' for c in ['updrs3', 'moca', 'nmss', 'rbdsq', 'lr2019']))
m['sex_M'] = (m.sex_clin.astype(str).str.strip().str.upper().str.startswith('M')).astype(int)
m.to_csv(f'{OUT}/clinical_n34_merged.csv')

res = {'completeness': {c: int(m[c].notna().sum()) for c in
        ['updrs3', 'moca', 'nmss', 'rbdsq', 'lr2019', 'ess', 'bdi', 'constipation', 'hyposmia', 'ppd2019']}}

def z(s):
    s = s.astype(float)
    return (s - s.mean()) / s.std(ddof=1)

def spearman(x, y):
    ok = x.notna() & y.notna()
    r, p = stats.spearmanr(x[ok], y[ok])
    return {'n': int(ok.sum()), 'rho': float(r), 'p': float(p)}

def adj_regression(y, x, dat):
    """OLS: z(outcome) ~ z(predictor) + z(age) + sex_M. Standardized beta + 95% CI."""
    dd = dat[[y, x, 'age', 'sex_M']].dropna()
    n = len(dd)
    if n < 5 or dd[x].std() == 0:
        return {'n': n}
    X = pd.DataFrame({'z_x': z(dd[x]), 'z_age': z(dd['age']), 'sex_M': dd['sex_M']})
    X = sm.add_constant(X)
    fit = sm.OLS(z(dd[y]).values, X.values).fit()
    ci = fit.conf_int()[1]
    return {'n': n, 'beta_std': float(fit.params[1]), 'ci_lo': float(ci[0]), 'ci_hi': float(ci[1]),
            'p': float(fit.pvalues[1])}

outcomes = {'axis': 'axis', 'compact6_rec': 'compact6_reconstructed'}
prim = ['updrs3', 'moca', 'nmss', 'rbdsq', 'log_lr2019']
prim_lab = {'updrs3': 'MDS-UPDRS III', 'moca': 'MoCA', 'nmss': 'NMSS-26', 'rbdsq': 'RBDSQ',
            'log_lr2019': 'log LR total 2019'}
res['primary'] = {}
for oc in outcomes:
    for v in prim:
        sp = spearman(m[v], m[outcomes[oc]])
        rg = adj_regression(outcomes[oc], v, m)
        res['primary'][f'{oc}~{v}'] = {'spearman': sp, 'regression_adj': rg, 'variable': prim_lab[v]}
        print(f"{oc}~{v}: rho={sp['rho']:+.3f} p={sp['p']:.3g} (n={sp['n']}); adj beta={rg.get('beta_std', np.nan):+.3f} "
              f"CI[{rg.get('ci_lo', np.nan):+.3f},{rg.get('ci_hi', np.nan):+.3f}] p={rg.get('p', np.nan):.3g}")

# BH across the 10 primary tests (on Spearman p; regression p also reported)
from statsmodels.stats.multitest import multipletests
pv = [res['primary'][f'{oc}~{v}']['spearman']['p'] for oc in outcomes for v in prim]
bh = multipletests(pv, method='fdr_bh')[1]
i = 0
for oc in outcomes:
    for v in prim:
        res['primary'][f'{oc}~{v}']['spearman']['p_BH'] = float(bh[i]); i += 1

# secondary (nominal)
res['secondary'] = {}
for v in ['ess', 'bdi', 'ppd2019']:
    for oc in outcomes:
        res['secondary'][f'{oc}~{v}'] = spearman(m[v], m[outcomes[oc]])
for v in ['constipation', 'hyposmia']:
    binv = m[v].astype(str).str.strip().str.lower()
    for oc in outcomes:
        ok = binv.isin(['ano', 'nie', 'yes', 'no', '1', '0', 'true', 'false']) & m[outcomes[oc]].notna()
        if ok.sum() < 5:
            res['secondary'][f'{oc}~{v}'] = {'n': int(ok.sum())}
            continue
        vals = binv[ok].map({'ano': 1, 'yes': 1, '1': 1, 'true': 1, 'nie': 0, 'no': 0, '0': 0, 'false': 0})
        y = m.loc[ok, outcomes[oc]]
        g1 = y[vals == 1]; g0 = y[vals == 0]
        if len(g1) < 2 or len(g0) < 2:
            res['secondary'][f'{oc}~{v}'] = {'n': int(ok.sum())}
            continue
        u = stats.mannwhitneyu(g1, g0, alternative='two-sided')
        res['secondary'][f'{oc}~{v}'] = {'n': int(ok.sum()), 'n_pos': int(len(g1)), 'n_neg': int(len(g0)),
                                          'median_pos': float(g1.median()), 'median_neg': float(g0.median()),
                                          'mw_p': float(u.pvalue)}
# pPD non-ceiling sensitivity
mnc = m[m.ppd2019 < 80]
for oc in outcomes:
    res['secondary'][f'{oc}~ppd2019_nonceiling'] = spearman(mnc.ppd2019, mnc[outcomes[oc]])
print('secondary done; ppd non-ceiling n =', len(mnc))

# ---- Stage 6: PD RBD-timing descriptive ----
pa = pd.read_csv(f'{M}/scores/primary_axis.csv').set_index('subject')
pdc = clin[clin.dg.astype(str).str.strip() == 'PD'].copy()
pdc['axis'] = pdc.sample_id.map(pa.axis_position)
pdc['timing'] = pdc.rbd_timing.astype(str).str.strip().str[0]
lab = {'1': 'premotor (RBD before PD dx)', '2': 'post-onset (RBD after PD dx)',
       '3': 'unknown timing', 'n': 'no RBD', 'nan': 'missing RBD info', '-': 'missing RBD info'}
groups = {}
for t, g in pdc.groupby('timing'):
    a = g.axis.dropna()
    groups[lab.get(t, t)] = {'n': int(len(a)), 'median': float(a.median()) if len(a) else None,
                              'min': float(a.min()) if len(a) else None, 'max': float(a.max()) if len(a) else None,
                              'values': [float(v) for v in a]}
res['pd_rbd_timing_descriptive'] = groups
for k, v in groups.items():
    print(f"RBD-timing {k}: n={v['n']} median={v['median']}")
json.dump(res, open(f'{OUT}/stages_5_6_results.json', 'w'), indent=1)
pdc[['sample_id', 'ke_id', 'timing', 'axis']].to_csv(f'{OUT}/pd_rbd_timing.csv', index=False)
print('DONE')
