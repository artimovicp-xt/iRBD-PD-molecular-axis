"""generate_synthetic.py — lightweight synthetic cohort for the demo mode.

Generates a data package with the SAME structure as the original inputs but
purely synthetic values:
  - counts_combined_raw.csv : 12,000 Ensembl-style gene ids x 90 samples
  - metadata_combined_clean.csv : 90 rows / 74 participants (20 HC, 20 PD,
    34 iRBD T0 + 16 T1; one T1 pair per returning participant)
  - gene_sets/locked_signatures.csv : 9 synthetic signatures
  - gene_sets/msigdb_hallmark_reactome.gmt : synthetic pathways

A small simulated HC–PD difference exercises the workflow. Synthetic
outputs have no biological interpretation.
"""
import numpy as np
import pandas as pd
from pathlib import Path

rng = np.random.RandomState(20260915)
OUT = Path(__file__).parent
N_GENES, N_HC, N_PD, N_T0, N_T1 = 12000, 20, 20, 34, 16


def sample_ids():
    ids = []
    for i in range(1, 91):
        ids.append(f'SYN{i:03d}-S1_L001')
    return ids


def main():
    (OUT / 'gene_sets').mkdir(parents=True, exist_ok=True)
    genes = [f'ENSG{i:08d}.1' for i in range(1, N_GENES + 1)]
    ids = sample_ids()

    # negative-binomial-ish counts
    base = rng.lognormal(3.0, 1.2, size=(N_GENES, 90))
    lam = np.clip(np.exp(np.minimum(base, 5.0)) * 10, 0, 1e4)
    counts = rng.poisson(lam).astype(float)

    # mild PD signal on 60 genes (indices 0-59), PD samples (20-39) shifted up
    sig_idx = np.arange(60)
    counts[sig_idx][:, 20:40] = (counts[sig_idx][:, 20:40] * 1.6).astype(float)
    # iRBD follow-up (last 16 samples) shifted half-way
    counts[sig_idx][:, 74:90] = (counts[sig_idx][:, 74:90] * 1.3).astype(float)

    pd.DataFrame(counts.astype(int), index=genes, columns=ids).to_csv(OUT / 'counts_combined_raw.csv')

    rows = []
    pid = 0
    for i, s in enumerate(ids):
        if i < 20:
            group, tp = 'HC', ''
        elif i < 40:
            group, tp = 'PD', ''
        elif i < 74:
            group, tp = 'RBD', 'T0'
        else:
            group, tp = 'RBD', 'T1'
        if i < 74:
            pid += 1                                   # one baseline participant each
        else:
            pid = 41 + (i - 74)                        # k-th T1 pairs with k-th T0
        patient = f'KE-RBD-SYN-{pid:03d}'
        rows.append({
            'sample_id': s, 'patient_id': patient, 'group': group,
            'timepoint': tp if tp else np.nan,
            'source_dataset': f'synth_ds_{1 + i % 3}',
            'sex': 'F' if i % 2 else 'M',
            'age': int(50 + (i % 25)),
            'diagnosis': {'HC': 'Control', 'PD': "Parkinson's disease", 'RBD': 'iRBD'}[group],
        })
    meta = pd.DataFrame(rows).set_index('sample_id')
    meta.to_csv(OUT / 'metadata_combined_clean.csv')

    # synthetic locked signatures (9 programmes)
    prog_names = ['PD_molecular_state', 'TNF_NFkB_inflammatory', 'IFN_gamma', 'IFN_alpha',
                  'innate_myeloid', 'antigen_presentation', 'RHO_RAC_GTPase',
                  'cytoskeleton', 'activated_monocyte_identity']
    g = rng.choice(N_GENES, size=9 * 100, replace=False) + 1
    rows = []
    k = 0
    for name in prog_names:
        for j in range(100):
            rows.append({'gene': f'ENSG{g[k]:08d}.1', 'symbol': f'SYN{k:04d}',
                         'direction': 1.0 if j % 2 else -1.0,
                         'en_nonzero_freq': 0.9, 'abs_mean_coef': 0.05,
                         'signature': name, 'evidence_source': 'synthetic demo'})
            k += 1
    pd.DataFrame(rows).to_csv(OUT / 'gene_sets' / 'locked_signatures.csv', index=False)

    # synthetic GMT (3 pathways x 50 genes)
    with open(OUT / 'gene_sets' / 'msigdb_hallmark_reactome.gmt', 'w') as fh:
        for p in range(3):
            genes_p = [f'ENSG{rng.choice(N_GENES) + 1:08d}.1' for _ in range(50)]
            fh.write(f'SYNTHETIC_PATHWAY_{p + 1}\tsynthetic\t' + '\t'.join(genes_p) + '\n')

    print('synthetic demo data written to', OUT)


if __name__ == '__main__':
    main()
