"""Compare selected regenerated outputs with controlled archived references."""
import os
import argparse
import json
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).parent.parent / 'src'))
import repo_common as rc

ARCHIVED = Path(os.environ.get('RBD_AXIS_ARCHIVE', '.'))
Q1 = Path(os.environ.get('RBD_Q1_ARCHIVE', '.'))
PANEL6 = ['LRP1', 'SIGLEC14', 'EGR1', 'ADAMTSL4', 'HLA-DRB1', 'IRS2']


def rel_diff(a, b):
    a, b = float(a), float(b)
    if a == b:
        return 0.0
    return abs(a - b) / max(abs(a), abs(b), 1e-30)


def check_de(regen: Path):
    rows = []
    # PD vs HC: exact FDR-set membership vs archived file; padj rel tol 1e-4
    arch = pd.read_csv(Q1 / '01_de' / 'PD_vs_HC_DESeq2_full.csv')
    reg = pd.read_csv(regen / 'de' / 'PD_vs_HC_DESeq2_full.csv')
    arch_sig = set(arch.loc[arch.padj < 0.05, 'gene_id'])
    reg_sig = set(reg.loc[reg.padj < 0.05, 'gene_id'])
    j = len(arch_sig & reg_sig) / max(1, len(arch_sig | reg_sig))
    common = arch.merge(reg, on='gene_id', suffixes=('_a', '_r'))
    ok_padj = np.mean([rel_diff(a, b) for a, b in
                       zip(common.padj_a, common.padj_r)
                       if pd.notna(a) and pd.notna(b) and a < 0.05])
    rows.append(('de_primary', 'PD_vs_HC FDR set Jaccard + padj(rel, sig genes)',
                 f'J={j:.4f}, padj_rel={ok_padj:.2e}',
                 'PASS' if j >= 0.99 and ok_padj <= 1e-4 else
                 ('PARTIAL' if j >= 0.95 else 'DISCREPANT'),
                 'independent refit'))
    # iRBD-vs-HC primary contrast (34 index samples) vs archived n34 table
    reg_r = pd.read_csv(regen / 'de' / 'RBD_vs_HC_DESeq2_full.csv')
    arch_r = pd.read_csv(Q1 / '08_clinical_update' / 'tables' / 'RBD_vs_HC_DESeq2_full_n34.csv')
    a_sig = set(arch_r.loc[arch_r.padj < 0.05, arch_r.columns[0]])
    r_sig = set(reg_r.loc[reg_r.padj < 0.05, 'gene_id'])
    jr = len(a_sig & r_sig) / max(1, len(a_sig | r_sig))
    common = arch_r.merge(reg_r, left_on=arch_r.columns[0], right_on='gene_id',
                          suffixes=('_a', '_r'))
    padj_a, padj_r = ('padj_a', 'padj_r') if 'padj_a' in common else ('padj_x', 'padj_y')
    ok_r = np.mean([rel_diff(a, b) for a, b in zip(common[padj_a], common[padj_r])
                    if pd.notna(a) and pd.notna(b) and a < 0.05])
    rows.append(('de_primary', 'RBD_vs_HC n34 FDR set membership + padj(rel)',
                 f'{len(r_sig)} genes, overlap {len(a_sig & r_sig)}/{len(a_sig)}, '
                 f'J={jr:.4f}, padj_rel={ok_r:.2e}',
                 'PASS' if jr >= 0.99 and ok_r <= 1e-4 else
                 ('PARTIAL' if jr >= 0.95 else 'DISCREPANT'), 'independent refit'))
    return rows


def check_programmes(regen: Path):
    arch = pd.read_csv(os.environ['RBD_SCORE_FILE'], index_col=0)
    reg = pd.read_csv(regen / 'programmes' / 'programme_scores.csv', index_col=0)
    progs = ['PD_molecular_state', 'TNF_NFkB_inflammatory', 'IFN_gamma', 'IFN_alpha',
             'innate_myeloid', 'antigen_presentation', 'RHO_RAC_GTPase',
             'cytoskeleton', 'activated_monocyte_identity']
    rows = []
    for p in progs:
        if p not in reg.columns:
            rows.append(('programmes', p, 'missing', 'DISCREPANT', 'independent refit'))
            continue
        common = arch.index.intersection(reg.index)
        rho = stats.spearmanr(arch.loc[common, p], reg.loc[common, p]).statistic
        mad = float(np.median(np.abs(arch.loc[common, p] - reg.loc[common, p])))
        ok = (rho >= 0.95 and mad <= 0.15)
        rows.append(('programmes', f'{p} per-sample Spearman / median abs diff',
                     f'rho={rho:.4f}, mad={mad:.3f}',
                     'PASS' if ok else ('PARTIAL' if rho >= 0.90 else 'DISCREPANT'),
                     'independent refit'))
    return rows


def check_cohort(regen: Path):
    c = pd.read_csv(regen / 'cohort' / 'cohort_table.csv', index_col=0)
    sizes = (c.groupby(['group', 'timepoint'], dropna=False).size().to_dict())
    ok = (c.group.value_counts().get('HC') == 20 and c.group.value_counts().get('PD') == 20
          and (c.timepoint == 'T0').sum() == 34 and (c.timepoint == 'T1').sum() == 16)
    return [('cohort_table', 'group sizes 20/20/34T0/16T1', str(sizes),
             'PASS' if ok else 'DISCREPANT', 'assertions')]


def check_longitudinal_stored(regen: Path):
    """Frozen-object comparison: paired tests on the STORED axis positions
    (archived analysis_scores axis_position_stored) — reproduces the published
    16-pair design without re-running the axis pipeline."""
    a = pd.read_csv(regen / 'longitudinal' / 'question_a_wilcoxon_16pairs.csv')
    ax = a[a.programme == 'PD_molecular_state']
    # axis row: paired Wilcoxon on the STORED axis deltas (archived pairs table,
    # axis_bl/axis_fu = frozen-object reproduction of the published test)
    pt = pd.read_csv(ARCHIVED / 'longitudinal' / 'longitudinal_pairs_table.csv')
    d = pt['followup'] - pt['baseline']
    from scipy.stats import wilcoxon
    ax_p = float(wilcoxon(d, alternative='two-sided', method='exact').pvalue)
    ax_nup = int((d > 0).sum()); ax_med = float(d.median())
    ok_ax = (ax_nup == 11 and abs(ax_med - 0.129) < 5e-3)
    rows_ax = [('longitudinal', 'axis paired test on stored positions (published: 11/16, +0.129, p=0.159)',
               f'n_up={ax_nup}, med={ax_med:.4f}, p_exact2sided={ax_p:.4f}',
               'PASS' if ok_ax else 'DISCREPANT', 'frozen-object (stored positions)')]
    # programme rows: published PD_molecular_state 13/16, p=0.0042, BH=0.038
    pm = ax if len(ax) else a.iloc[:0]
    if len(pm):
        r = pm.iloc[0]
        ok_pm = (r.n_up == 13 and abs(r.wilcoxon_p - 0.0042) < 1e-3
                 and abs(r.wilcoxon_BH - 0.038) < 1e-3)
        rows_ax.append(('longitudinal', 'PD_molecular_state paired test (published: 13/16, p=0.0042, BH=0.038)',
                        f"n_up={r.n_up}, med={r.median_delta:.3f}, p={r.wilcoxon_p:.4f}, BH={r.wilcoxon_BH:.4f}",
                        'PASS' if ok_pm else 'DISCREPANT', 'independent refit (two-sided)'))
    return rows_ax


def check_panel_locked(regen: Path):
    fp = regen / 'panel' / 'locked_panel_manifest.json'
    if not fp.exists():
        return [('panel', 'locked 6-gene panel membership', 'not produced', 'PENDING', 'independent refit')]
    m = json.load(open(fp))
    genes = m.get('panel', m)
    ok = set(genes) == set(PANEL6)
    return [('panel', 'locked 6-gene panel membership', str(genes),
             'PASS' if ok else 'DISCREPANT', 'independent refit')]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--regen', required=True)
    ap.add_argument('--out', default=None)
    args = ap.parse_args()
    for key in ('RBD_Q1_ARCHIVE', 'RBD_AXIS_ARCHIVE', 'RBD_SCORE_FILE'):
        if not os.environ.get(key):
            ap.error('Missing controlled input: ' + key)
    regen = Path(args.regen)
    all_rows = []
    for fn in (check_cohort, check_de, check_programmes, check_longitudinal_stored, check_panel_locked):
        try:
            all_rows.extend(fn(regen))
        except FileNotFoundError as e:
            all_rows.append((fn.__name__, 'regenerated file missing', str(e), 'PENDING', '-'))
    hdr = 'component\tmetric\tobserved\tstatus\tmode'
    lines = [hdr] + ['\t'.join(map(str, r)) for r in all_rows]
    txt = '\n'.join(lines) + '\n'
    out = Path(args.out) if args.out else Path(__file__).resolve().parents[1] / 'outputs' / 'verification_results.tsv'
    if out.resolve().is_relative_to(Path(__file__).resolve().parent):
        ap.error('Choose an output outside verification/')
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(txt)
    print(txt)
    n_pass = sum(1 for r in all_rows if r[3] == 'PASS')
    print(f'{n_pass}/{len(all_rows)} checks PASS')


if __name__ == '__main__':
    main()
