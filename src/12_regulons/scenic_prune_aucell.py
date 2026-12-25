"""pySCENIC step 2-3: cisTarget pruning + AUCell + stability, per lineage.
# Archived paths refer to the controlled study environment. Adapt locally before use.
Usage: python scenic_prune_aucell.py <lineage>

Inputs : /workspace/bv/data/<lineage>_grnboost_seed{42..46}.tsv
         /workspace/bv/data/<lineage>_grn_input.h5ad (2.5k subsample, for pruning)
         /workspace/bv/data/<lineage>_full.h5ad      (all lineage cells, for AUCell)
         hg38_10kbp_rankings.feather, motifs-v10nr_clust-nr.hgnc tbl
Outputs: <lineage>_motifs_seed<seed>.csv        (pruned motif enrichment per seed)
         <lineage>_regulons_stability.csv       (recovery frequency, target Jaccard)
         <lineage>_aucell_scores.csv            (cell x regulon AUCell, seed-union regulons)
"""
import sys, os, glob
import numpy as np, pandas as pd, scanpy as sc
from ctxcore.rnkdb import FeatherRankingDatabase
from pyscenic.utils import modules_from_adjacencies
from pyscenic.prune import prune2df, df2regulons
from pyscenic.aucell import aucell

lineage = sys.argv[1]
D = '/workspace/bv/data'
DB = FeatherRankingDatabase(f'{D}/hg38_10kbp_rankings.feather', name='hg38-10kb')
TBL = f'{D}/motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl'

# --- per-seed: modules -> prune -> regulons ---
all_regulons = {}  # seed -> {tf: set(targets)}
for seed in [42, 43, 44, 45, 46]:
    adj_f = f'{D}/{lineage}_grnboost_seed{seed}.tsv'
    motif_f = f'{D}/{lineage}_motifs_seed{seed}.csv'
    if not os.path.exists(adj_f):
        print(f'seed {seed} adjacency missing, skip', flush=True); continue
    adj = pd.read_csv(adj_f, sep='\t')
    a = sc.read_h5ad(f'{D}/{lineage}_grn_input.h5ad')
    X = a.X.toarray() if hasattr(a.X, 'toarray') else a.X
    expr = pd.DataFrame(X, index=a.obs_names, columns=a.var_names)
    modules = list(modules_from_adjacencies(adj, expr))
    print(f'seed {seed}: {len(modules)} modules', flush=True)
    if not os.path.exists(motif_f):
        df_motifs = prune2df(DB, modules, TBL)
        df_motifs.to_csv(motif_f)
    df_motifs = pd.read_csv(motif_f, index_col=0)
    regs = df2regulons(df_motifs)
    seed_regs = {}
    for r in regs:
        tf = r.name.split('(')[0].strip('_+')
        seed_regs.setdefault(tf, set()).update(r.gene2weight.keys())
    all_regulons[seed] = seed_regs
    print(f'seed {seed}: {len(regs)} regulons, {len(seed_regs)} unique TFs', flush=True)

# --- stability across seeds ---
tfs_all = sorted(set().union(*[set(r.keys()) for r in all_regulons.values()]))
rows = []
for tf in tfs_all:
    present = [s for s in all_regulons if tf in all_regulons[s]]
    rec_freq = len(present) / 5.0
    # pairwise target Jaccard among seeds where present
    js = []
    sets_ = [all_regulons[s][tf] for s in present]
    for i in range(len(sets_)):
        for j in range(i+1, len(sets_)):
            u = sets_[i] | sets_[j]
            js.append(len(sets_[i] & sets_[j]) / len(u) if u else 0)
    rows.append({'regulon_TF': tf, 'recovery_freq': rec_freq,
                 'mean_target_jaccard': np.mean(js) if js else np.nan,
                 'n_seeds': len(present),
                 'median_size': int(np.median([len(all_regulons[s][tf]) for s in present]))})
stab = pd.DataFrame(rows).sort_values('recovery_freq', ascending=False)
stab.to_csv(f'{D}/{lineage}_regulons_stability.csv', index=False)
print('stability saved:', stab.shape, flush=True)

# --- AUCell on ALL lineage cells, using regulons recovered in >=3/5 seeds ---
stable_tfs = stab[stab['recovery_freq'] >= 0.6]['regulon_TF'].tolist()
print(f'{len(stable_tfs)} regulons with recovery >=3/5 seeds', flush=True)
# union of targets across seeds for each stable TF
regulons = []
for tf in stable_tfs:
    targets = set().union(*[all_regulons[s][tf] for s in all_regulons if tf in all_regulons[s]])
    regulons.append((tf, sorted(targets)))

af = sc.read_h5ad(f'{D}/{lineage}_full.h5ad')
X = af.X.toarray() if hasattr(af.X, 'toarray') else af.X
expr_full = pd.DataFrame(X, index=af.obs_names, columns=af.var_names)
auc = aucell(expr_full, regulons, auc_threshold=0.05)
auc.to_csv(f'{D}/{lineage}_aucell_scores.csv')
print('AUCell saved:', auc.shape, flush=True)
print('DONE', flush=True)
