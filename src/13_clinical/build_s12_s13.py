"""Exploratory associations between eight clinical variables and the stored axis.

The clinical stage reads clinical_table_published.csv and applies BH correction
to the available P values. The output filename is retained for compatibility.
This script does not generate Supplementary Tables 12 or 13. Table 13 uses
four measures and two molecular outcomes. See REPRODUCIBILITY.md.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).parent.parent))
import repo_common as rc

S13_TESTS = ['age', 'sex', 'disease_duration_years', 'ledd', 'moca',
             'rbdsq', 'ess', 'smoking_packyears']


def s13_family(clin, axis_col='axis_position_stored'):
    """clin: DataFrame indexed by participant with clinical variables and axis."""
    rows = []
    for t in S13_TESTS:
        if t not in clin.columns:
            rows.append({'test': t, 'n': 0, 'stat': np.nan, 'p': np.nan})
            continue
        x = clin[[t, axis_col]].dropna()
        if clin[t].dtype.kind in 'biufc':
            r = stats.spearmanr(x[t], x[axis_col])
            rows.append({'test': t, 'n': len(x), 'stat': float(r.statistic), 'p': float(r.pvalue)})
        else:
            g = [x.loc[x[t] == lev, axis_col] for lev in x[t].unique()]
            if len(g) == 2:
                w = stats.mannwhitneyu(g[0], g[1])
                rows.append({'test': t, 'n': len(x), 'stat': float(w.statistic), 'p': float(w.pvalue)})
    res = pd.DataFrame(rows)
    n = len(res)
    ok = res.p.notna().values
    p = res.p.values[ok]
    o = np.argsort(p)
    q = np.minimum.accumulate((p[o] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]
    res.loc[ok, 'p_BH'] = np.clip(q[np.argsort(o)], 0, 1)
    return res


if __name__ == '__main__':
    fp = rc.data_dir() / 'clinical_update' / 'clinical_table_published.csv'
    if not fp.exists():
        print('Clinical stage skipped: supply clinical_update/clinical_table_published.csv')
        sys.exit(0)
    clin = pd.read_csv(fp, index_col=0)
    res = s13_family(clin)
    out = rc.out_dir(); (out / 'clinical').mkdir(parents=True, exist_ok=True)
    res.to_csv(out / 'clinical' / 's13_eight_test_family.csv', index=False)
    print(res.to_string(index=False))
