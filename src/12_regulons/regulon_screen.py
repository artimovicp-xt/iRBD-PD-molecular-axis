"""BV-5: Unbiased CollecTRI/DoRothEA regulon screen (decoupler), donor-level, per cell type.
# Archived paths refer to the controlled study environment. Adapt locally before use.

Workflow: pseudobulk per donor x cell type -> ulm TF activity per donor ->
donor-level PD-vs-HC tests on activity -> BH-FDR.

Eligibility (defined BEFORE testing):
  - regulon has >=15 target genes present in the dataset's expressed genes
  - cell type has >=5 donors per group
Multiple-testing family: all eligible regulon x cell-type tests (size fixed before examining results).
"""
import scanpy as sc
import pandas as pd
import numpy as np
import decoupler as dc
from scipy.stats import mannwhitneyu

OUT = '/workspace/bv/data'
adata = sc.read_h5ad(f'{OUT}/brain2025_PDCTRL_qc.h5ad')
print(adata, flush=True)

pb = dc.get_pseudobulk(adata, sample_col='Donor', groups_col='predicted.celltype.l1')
print('pseudobulk:', pb.shape, flush=True)

meta_pb = pb.obs.copy()
keep_cts = []
for ct in meta_pb['predicted.celltype.l1'].unique():
    sub = meta_pb[meta_pb['predicted.celltype.l1'] == ct]
    if (sub['Group'] == 'PD').sum() >= 5 and (sub['Group'] == 'CTRL').sum() >= 5:
        keep_cts.append(ct)
print('cell types kept:', keep_cts, flush=True)

net_ct = dc.get_collectri(organism='human', split_complexes=False)
net_dor = dc.get_dorothea(organism='human', confidence=(0, 1, 2, 3))
print('CollecTRI:', net_ct.shape, 'DoRothEA:', net_dor.shape, flush=True)

expr_genes = set(adata.var_names)
all_rows = []
for net_name, net in [('CollecTRI', net_ct), ('DoRothEA', net_dor)]:
    net_f = net[net['target'].isin(expr_genes)]
    sizes = net_f.groupby('source')['target'].nunique()
    eligible_tfs = sizes[sizes >= 15].index
    net_e = net_f[net_f['source'].isin(eligible_tfs)].drop_duplicates(['source', 'target'])
    print(f'{net_name}: {net_e["source"].nunique()} eligible regulons (>=15 targets)', flush=True)
    for ct in keep_cts:
        sub = pb[pb.obs['predicted.celltype.l1'] == ct].copy()
        dc.run_ulm(sub, net_e, use_raw=False, verbose=False)
        act = sub.obsm['ulm_estimate']  # donors x TFs
        grp = sub.obs['Group'].values
        for tf in act.columns:
            pd_v = act.loc[grp == 'PD', tf].values
            hc_v = act.loc[grp == 'CTRL', tf].values
            u, p = mannwhitneyu(pd_v, hc_v, alternative='two-sided')
            n1, n2 = len(pd_v), len(hc_v)
            all_rows.append({'net': net_name, 'cell_type': ct, 'regulon': tf,
                             'n_targets': int(sizes[tf]),
                             'n_PD': n1, 'n_HC': n2,
                             'effect_rank_biserial': 2*u/(n1*n2) - 1,
                             'mean_activity_PD': float(np.mean(pd_v)),
                             'mean_activity_HC': float(np.mean(hc_v)),
                             'p': p})
        print(f'  {ct} done', flush=True)

r = pd.DataFrame(all_rows)
r.to_csv(f'{OUT}/regulon_donor_tests_raw.csv', index=False)

# BH-FDR per network (family = all eligible regulon x cell-type tests within network)
out = []
for net_name, sub in r.groupby('net'):
    m = len(sub)
    s = sub.sort_values('p')
    s['p_BH'] = np.minimum.accumulate((s['p'] * m / np.arange(1, m+1)).values[::-1])[::-1]
    out.append(s)
r = pd.concat(out).sort_values(['net', 'cell_type', 'p'])
r.to_csv(f'{OUT}/regulon_donor_tests.csv', index=False)
print(f'family sizes: {r.groupby("net").size().to_dict()}', flush=True)
print('BH<0.05 counts:', r[r['p_BH'] < 0.05].groupby('net').size().to_dict(), flush=True)
print('DONE', flush=True)
