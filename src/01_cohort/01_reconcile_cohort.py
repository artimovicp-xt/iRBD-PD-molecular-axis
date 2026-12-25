#!/usr/bin/env python3
# Archived paths refer to the controlled study environment. Adapt locally before use.
"""01_reconcile_cohort.py — Sample reconciliation for the definitive iRBD cohort.

Verifies, from source metadata only, that:
  - 34 unique iRBD participants each contribute exactly one index sample (analytical T0)
  - exactly 16 paired participants contribute one second sample (analytical T1)
  - 34 + 16 = 50 unique iRBD-arm samples with zero overlap
  - every paired participant's T0 is inside the index set
  - exactly 3 post-conversion samples, all among T1 observations
  - the archived fold-model projection file covers exactly these 50 samples

Inputs (read-only):
  /mnt/results/q1_paper/08_clinical_update/tables/clinical_n34_merged.csv   (index set)
  /mnt/results/q1_paper/08_clinical_update/tables/longitudinal_pairs_n16.csv (T0/T1 pairs)
  /mnt/user-uploads/metadata_combined_clean.csv                              (original labels)
  /mnt/results/outputs/pd_molecular_axis/scores/rbd_projection_all_fits.csv  (fold models)

Output:
  ../tables/sample_reconciliation.csv (per-sample T0/T1 assignment + original label)

Dependencies: pandas. Deterministic; no random seeds required.
"""
import os
import pandas as pd

BASE = '/mnt/results/q1_paper/10_submission_final'
TABLES = f'{BASE}/tables'
os.makedirs(TABLES, exist_ok=True)

idx = pd.read_csv('/mnt/results/q1_paper/08_clinical_update/tables/clinical_n34_merged.csv',
                  index_col=0)          # 34 index samples, index = sample_id
lp = pd.read_csv('/mnt/results/q1_paper/08_clinical_update/tables/longitudinal_pairs_n16.csv')
md = pd.read_csv('/mnt/user-uploads/metadata_combined_clean.csv')
md = md.drop_duplicates(subset='sample_id')

t0 = list(idx.index)
t1 = list(lp.fu_sid)
assert len(t0) == 34 and len(t1) == 16
assert len(set(t0)) == 34 and len(set(t1)) == 16
assert not (set(t0) & set(t1)), 'T0/T1 overlap'
assert set(lp.bl_sid) <= set(t0), 'paired T0 not in index set'
assert len(set(t0) | set(t1)) == 50

# one index sample per participant; participants with T1 are exactly the paired 16
idx_pat = idx.index.to_series().map(md.set_index('sample_id').patient_id)
assert idx_pat.nunique() == 34
t1_pat = lp.patient_id
assert t1_pat.nunique() == 16
assert set(t1_pat) <= set(idx_pat)

# post-conversion samples: exactly 3, all T1
conv_t1 = lp.loc[lp.is_converter.astype(bool), 'fu_sid']
assert len(conv_t1) == 3
conv_t0 = lp.loc[lp.is_converter.astype(bool), 'bl_sid']
assert not set(conv_t0) & set(conv_t1)

# archived fold-model projections cover exactly the 50 samples
pr = pd.read_csv('/mnt/results/outputs/pd_molecular_axis/scores/rbd_projection_all_fits.csv')
en = pr[pr.representation == 'elastic_net_logit']
assert set(en.subject) == set(t0) | set(t1), 'fold-projection sample set mismatch'

md_i = md.set_index('sample_id')
rec = []
for s in t0:
    rec.append({'sample_id': s, 'analytical_class': 'T0_index', 'n': 34,
                'participant': md_i.at[s, 'patient_id'],
                'original_visit_label': md_i.at[s, 'timepoint'],
                'is_followup_label': bool(md_i.at[s, 'is_followup']),
                'post_conversion': s in set(conv_t0) or s in set(conv_t1)})
for s in t1:
    rec.append({'sample_id': s, 'analytical_class': 'T1_second', 'n': 16,
                'participant': md_i.at[s, 'patient_id'],
                'original_visit_label': md_i.at[s, 'timepoint'],
                'is_followup_label': bool(md_i.at[s, 'is_followup']),
                'post_conversion': s in set(conv_t1)})
rec = pd.DataFrame(rec)
assert rec.sample_id.nunique() == 50
rec.to_csv(f'{TABLES}/sample_reconciliation.csv', index=False)

print('RECONCILIATION PASSED')
print(f'  T0 index samples: 34 | T1 second samples: 16 | union: 50, overlap: 0')
print(f'  index participants: {idx_pat.nunique()} | paired participants: {t1_pat.nunique()}')
print(f'  post-conversion samples: 3 (all T1)')
print(f'  fold-model projections cover all 50 samples')
print('\nOriginal visit labels of the 34 T0 (index) samples:')
print(rec[rec.analytical_class == "T0_index"].original_visit_label.value_counts().to_string())
print('\nOriginal visit labels of the 16 T1 (second) samples:')
print(rec[rec.analytical_class == "T1_second"].original_visit_label.value_counts().to_string())
