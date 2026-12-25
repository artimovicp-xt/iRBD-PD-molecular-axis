"""Exploratory panel gene analysis, separate from Supplementary Table 7.

Supply donor pseudobulk and group files explicitly. The legacy default
filenames do not identify the data source. See docs/dataset_accessions.md.
The reference family covers six panel genes across eight cell types.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).parent.parent))
import repo_common as rc

PANEL6 = ['LRP1', 'SIGLEC14', 'EGR1', 'ADAMTSL4', 'HLA-DRB1', 'IRS2']


def pseudobulk(adata_x, obs, celltype_col='celltype', donor_col='donor'):
    """adata_x: genes x cells matrix; obs: cell metadata. Returns genes x (donor x celltype)."""
    key = obs[donor_col].astype(str) + '|' + obs[celltype_col].astype(str)
    df = pd.DataFrame(adata_x.T, columns=obs.index)
    return df.groupby(key.values, axis=1).sum()


def localisation_tests(pb, groups, features):
    """pb: genes x (donor|celltype); groups: Series donor -> 0/1.
    For each feature (gene score or programme) x cell type: Spearman of feature
    vs group across donors within that cell type. BH across the full family."""
    donors = groups.index
    rows = []
    celltypes = sorted({k.split('|')[1] for k in pb.columns})
    for feat in features:
        for ct in celltypes:
            cols = [c for c in pb.columns if c.split('|')[1] == ct and c.split('|')[0] in donors]
            if len(cols) < 6:
                continue
            vals = pb[cols].mean(0).values  # pseudobulk per donor (single celltype col per donor)
            dd = groups.loc[[c.split('|')[0] for c in cols]].values
            r = stats.spearmanr(vals, dd)
            rows.append({'feature': feat, 'celltype': ct, 'n_donors': len(cols),
                         'spearman_rho': float(r.statistic), 'p': float(r.pvalue)})
    res = pd.DataFrame(rows)
    n = len(res)
    o = np.argsort(res.p.values)
    q = np.minimum.accumulate((res.p.values[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    res['p_BH'] = np.clip(q[np.argsort(o)], 0, 1)
    return res


def run(pb_fp=None, groups_fp=None, features=None):
    pb_fp = pb_fp or rc.data_dir() / 'external' / 'gse165082_pseudobulk.tsv'
    groups_fp = groups_fp or rc.data_dir() / 'external' / 'gse165082_groups.csv'
    features = features or PANEL6
    if not Path(pb_fp).exists():
        print('Supply Dataset A donor pseudobulk and groups as described in docs/dataset_accessions.md.')
        return None
    pb = pd.read_csv(pb_fp, sep='\t', index_col=0)
    groups = pd.read_csv(groups_fp, index_col=0).iloc[:, 0]
    res = localisation_tests(pb, groups, features)
    out = rc.out_dir(); (out / 'singlecell').mkdir(parents=True, exist_ok=True)
    res.to_csv(out / 'singlecell' / 'panel6_gene_localisation.csv', index=False)
    return res


if __name__ == '__main__':
    run()
