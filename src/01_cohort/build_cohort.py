"""build_cohort.py — cohort construction and participant-level sample assignment.

RECONSTRUCTED driver, cross-checked against the ORIGINAL archived
reconciliation script (01_reconcile_cohort.py, kept in this directory) and the
archived reconciliation tables.

Actual cohort structure (verified against archived tables):
  - metadata_combined_clean.csv holds 92 sample rows; the raw-count matrix has
    90 columns — the 2 sample-level QC exclusions (two samples, both
    iRBD baseline) are already embodied in the count matrix;
  - the analysis set is therefore metadata restricted to count columns: 90
    samples / 74 participants (20 HC, 20 PD, 50 iRBD from 34 participants);
  - iRBD: 16 participants with a baseline/follow-up pair, 15 baseline-only,
    3 follow-up-only; the PRIMARY iRBD-HC contrast uses the 34 INDEX samples
    (each participant's first available valid sample; the 3 follow-up-only
    participants enter with their follow-up sample);
  - the archived timepoint column labels 73 baseline / 19 follow-up rows.

IMPORTANT — raw timepoint/is_converter flags are unreliable for 3 iRBD
participants: three samples flagged 'followup' in metadata_combined_clean.csv
are T0 index samples in the curated cross_sectional_n34.csv. FULL mode
therefore REQUIRES the curated analytical tables (cross_sectional_n34.csv and
longitudinal_pairs_n16.csv, controlled-access) in the data directory and
derives the index-sample set from the curated table, not from raw flags.
DEMO mode keeps the reconstructed baseline-preferred heuristic on synthetic
data.

Leakage controls (assertions):
  - every sample maps to one participant; dev (HC+PD) is one sample per
    participant; no participant appears in both the discovery and iRBD arms.

Index-sample definition: FULL mode — the curated cross_sectional_n34.csv
index column; DEMO mode — baseline-preferred first sample per participant.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent.parent))
import repo_common as rc

CURATED_T0_TABLE = 'cross_sectional_n34.csv'
CURATED_T1_TABLE = 'longitudinal_pairs_n16.csv'


def index_samples(m):
    """34 index iRBD samples: one per participant, baseline preferred (demo)."""
    rbd = m[m.group == 'RBD']
    idx = []
    for pid, g in rbd.groupby('patient_id'):
        base = g[g.timepoint == 'baseline']
        idx.append(base.index[0] if len(base) else g.index[0])
    return idx


def build(counts, meta, n34_fp=None):
    m = meta[meta.index.isin(counts.columns)].copy()
    assert set(m.index) == set(counts.columns), 'metadata/counts sample mismatch'
    assert len(m) == 90, f'expected 90 analysis samples, got {len(m)}'

    dev = m[m.group.isin(rc.DEV_GROUPS)]
    rbd = m[m.group == 'RBD']
    assert not set(dev.patient_id) & set(rbd.patient_id), \
        'L5 FAILED: participant in both discovery and iRBD arms'
    assert dev.patient_id.is_unique, 'L5 FAILED: dev participant with >1 sample'
    assert (dev.group == 'HC').sum() == 20 and (dev.group == 'PD').sum() == 20
    assert len(rbd) == 50 and rbd.patient_id.nunique() == 34
    n_pairs = int((rbd.groupby('patient_id').size() == 2).sum())
    assert n_pairs == 16, f'expected 16 paired participants, got {n_pairs}'

    m['is_index'] = False
    if rc.mode() == 'full':
        # FULL mode: the curated analytical T0 table is a REQUIRED
        # controlled-access input; raw timepoint flags are demonstrably
        # unreliable (3 T0 samples are flagged 'followup' in the cleaned
        # metadata) and are not used to define the index set.
        t0_fp = Path(rc.data_dir()) / CURATED_T0_TABLE
        if not t0_fp.exists():
            raise FileNotFoundError(
                f'full mode requires the curated analytical T0 cohort table '
                f'({CURATED_T0_TABLE}, controlled access) in the data '
                f'directory ({rc.data_dir()}); raw timepoint flags must not '
                'be used to derive the 34 index samples')
        t1_fp = Path(rc.data_dir()) / CURATED_T1_TABLE
        if not t1_fp.exists():
            raise FileNotFoundError(
                f'full mode requires the curated analytical T1 table '
                f'({CURATED_T1_TABLE}, controlled access) in the data '
                f'directory ({rc.data_dir()})')
        curated = pd.read_csv(t0_fp, index_col=0)
        missing = sorted(set(curated.index) - set(m.index))
        if missing:
            raise KeyError(f'curated T0 table contains samples absent from the '
                           f'count matrix: {missing[:3]}')
        idx = list(curated.index)
    else:
        idx = index_samples(m)
    m.loc[idx, 'is_index'] = True
    assert m.is_index.sum() == 34

    # cross-check the demo heuristic against the curated table when available
    n34_fp = n34_fp or Path(rc.data_dir()) / CURATED_T0_TABLE
    if rc.mode() != 'full' and Path(n34_fp).exists():
        arch = pd.read_csv(n34_fp, index_col=0)
        assert set(arch.index) == set(idx), \
            'reconstructed index-sample set differs from archived cross_sectional_n34'

    cohort = m[['patient_id', 'group', 'timepoint', 'source_dataset', 'sex', 'age']].copy()
    cohort['is_index_sample'] = m['is_index']
    cohort['analysis_set'] = np.where(m.group.isin(rc.DEV_GROUPS), 'discovery', 'irbd_arm')
    return cohort


if __name__ == '__main__':
    sys.path.insert(0, str(Path(__file__).parent.parent / '07_panel'))
    import panel_lib as pl
    counts, meta = pl.load_counts(rc.data_dir() / 'counts_combined_raw.csv',
                                  rc.data_dir() / 'metadata_combined_clean.csv')
    cohort = build(counts, meta)
    out = rc.out_dir(); (out / 'cohort').mkdir(parents=True, exist_ok=True)
    cohort.to_csv(out / 'cohort' / 'cohort_table.csv')
    print(cohort.groupby(['group', 'timepoint'], dropna=False).size())
    print('index samples:', int(cohort.is_index_sample.sum()))
