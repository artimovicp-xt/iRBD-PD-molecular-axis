"""Clinical update — Stage 2 (final): frozen-product scores for all analysed samples.
# Archived paths refer to the controlled study environment. Adapt locally before use.

Scoring convention:
- The frozen training chain is EXACTLY reconstructed: median-of-ratios reference over
  STATIC-ELIGIBLE genes with all counts>0 across the 40 training samples (882 genes),
  per-sample size factors, log2(norm+1), OLS ~ diag+source+sex, subtract source+sex,
  training center/SD  ->  reproduces frozen_pp_mu/sd.npy to 5e-15.
- Stored compact6 in baseline_iRBD_scores.csv differs from the frozen full-data
  chain (r=0.9987, group-dependent offsets), fold-pp projections with the frozen
  panel (r=0.99), and fold-specific-panel OOF (r=0.78). The original projection
  script was unavailable. Stored values remain the
  manuscript source; new samples get reconstructed-chain values (documented scale).
- Programme scores use the independent log2(CPM+1) mean-of-oriented-genes chain.

Pure-numpy, memory-safe. Outputs analysis_scores.csv.
"""
import pandas as pd, numpy as np, json, os, gc, resource

def rss(): return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024
def log(m): print(f'[{rss():.0f} MB] {m}', flush=True)

UP = '/mnt/user-uploads'
M = '/mnt/results/outputs/pd_molecular_axis'
CK = '/mnt/shared-workspace/shared/panel_v2'
OUT = '/mnt/shared-workspace/shared/clinical_update/scores_out'
os.makedirs(OUT, exist_ok=True)

meta = pd.read_csv(f'{UP}/metadata_combined_clean.csv').set_index('sample_id')
meta = meta[meta.count_matrix_sample_id.notna()]
cmid = meta.count_matrix_sample_id
chunks = []
for chunk in pd.read_csv(f'{UP}/counts_combined_raw.csv', index_col=0, chunksize=20000):
    chunk.index = chunk.index.str.split('.').str[0]
    dup = chunk.index.duplicated()
    if dup.any(): chunk = chunk[~dup]
    keep = chunk.columns[chunk.columns.isin(set(cmid))]
    chunks.append(chunk[keep].astype(np.float32))
Xs = pd.concat(chunks).T.loc[list(cmid)]
Xs.columns = Xs.columns.str.split('.').str[0]
del chunks; gc.collect()
log(f'Xs {Xs.shape}')

# ---- static eligibility (annotation) ----
ann = pd.read_csv(f'{CK}/full_gene_annotation.csv').set_index('ensembl_base')
cols = list(Xs.columns)
base = pd.Index(cols).str.split('.').str[0]
sym = pd.Series(base.map(ann['symbol']), index=cols)
bio = pd.Series(base.map(ann['biotype']), index=cols)
static_mask = pl_static = None
import sys; sys.path.insert(0, CK)
import panel_lib as pl
static_mask = pl.static_eligibility(pd.Index(cols), sym, bio).to_numpy()

# ---- exact frozen training chain ----
train40 = meta[meta.group.isin(['HC', 'PD'])]
pos40 = [Xs.index.get_loc(s) for s in train40.index]
E40 = Xs.to_numpy().astype(np.float64)[pos40]
ok = (E40 > 0).all(axis=0) & static_mask
ref = np.full(E40.shape[1], np.nan)
ref[ok] = np.exp(np.log(E40[:, ok]).mean(axis=0))
log(f'reference genes (static-eligible, all-positive): {int(ok.sum())}')

def size_factors(E):
    with np.errstate(divide='ignore', invalid='ignore'):
        ratios = E / ref[None, :]
    sf = np.nanmedian(ratios, axis=1)
    bad = ~np.isfinite(sf) | (sf <= 0)
    fb = int(bad.sum())
    if bad.any():
        med_lib = np.median(E.sum(axis=1))
        sf[bad] = E.sum(axis=1)[bad] / med_lib
    return sf, fb

sf40, fb40 = size_factors(E40)
L40 = np.log2(E40 / sf40[:, None] + 1)
y = (train40.diagnosis == 'PD').astype(int).to_numpy()
src40 = (train40.source_dataset == 'new').astype(int).to_numpy()
sex40 = (train40.sex == 'M').astype(int).to_numpy()
D = np.column_stack([np.ones(40), y, src40, sex40])
B = np.linalg.pinv(D.T @ D) @ D.T @ L40
C40 = L40 - (src40[:, None] * B[2:3, :] + sex40[:, None] * B[3:4, :])
mu40 = C40.mean(axis=0); sd40 = C40.std(axis=0, ddof=1)

fg = pd.read_csv(f'{CK}/frozen_gene_order.csv')
frozen_genes = fg.gene_id.tolist()
mu_f = np.load(f'{CK}/frozen_pp_mu.npy'); sd_f = np.load(f'{CK}/frozen_pp_sd.npy')
gi = {g: i for i, g in enumerate(frozen_genes)}
apos = np.array([i for i, g in enumerate(cols) if g in gi])
fpos = np.array([gi[cols[i]] for i in apos])
d_mu = np.abs(mu40[apos] - mu_f[fpos]); d_sd = np.abs(sd40[apos] - sd_f[fpos])
print(f'V1 z-params vs frozen: genes={len(apos)} max|dmu|={d_mu.max():.2e} max|dsd|={d_sd.max():.2e}')

# ---- project ALL samples through the exact frozen chain ----
Eall = Xs.to_numpy().astype(np.float64)
sf_all, fb_all = size_factors(Eall)
log(f'sf_all (fallbacks={fb_all})')
Lall = np.log2(Eall / sf_all[:, None] + 1)
all_src = (meta.source_dataset == 'new').astype(int).to_numpy()
all_sex = (meta.sex == 'M').astype(int).to_numpy()
Call = Lall - (all_src[:, None] * B[2:3, :] + all_sex[:, None] * B[3:4, :])
del Lall; gc.collect()
Za = (Call[:, apos] - mu_f[fpos][None, :]) / sd_f[fpos][None, :]
del Call; gc.collect()

cp = pd.read_csv(f'{M}/biomarker_panel_v2_FINAL/06_compact_panel/compact_panel_final.csv')
compact = cp[cp.panel_role == 'compact_6final']
c_signs = compact['sign'].to_numpy(float)
aligned_genes = [cols[i] for i in apos]
c_pos = [aligned_genes.index(g) for g in compact.gene_id.tolist()]
compact6_rec = pd.Series((Za[:, c_pos] * c_signs[None, :]).mean(axis=1), index=Xs.index)
del Za; gc.collect()
log('compact6 (reconstructed chain) scored for all samples')

# V2: vs stored (documenting the scale difference; stored remains manuscript source)
stored = pd.read_csv(f'{M}/biomarker_panel_v2_FINAL/11_irbd_projection/baseline_iRBD_scores.csv').set_index('subject')
j = stored.join(compact6_rec.rename('rec'), how='left')
okm = j.compact6_score.notna() & j.rec.notna()
diff = (j.compact6_score[okm] - j.rec[okm])
print(f'V2 compact6 stored vs reconstructed (n={okm.sum()}): max|diff|={diff.abs().max():.3f} r={np.corrcoef(j.compact6_score[okm], j.rec[okm])[0,1]:.6f}')
print('V2 note: stored values remain manuscript source; reconstructed chain used only for new samples / self-consistent sensitivity.')

# ---- programme scores (log2 CPM+1 mean of oriented genes) ----
locked = pd.read_csv(f'{M}/biological_validation/02_locked_signatures/locked_signatures_oriented.csv')
mono_sig = pd.read_csv(f'{M}/biological_validation/08_backprojection/activated_monocyte_identity_signature.csv')
frozen_programmes = json.load(open(f'{M}/biological_validation/09_longitudinal/frozen_programmes.json'))
sym_map = dict(zip(ann['symbol'], ann.index))
sym_map = {k: str(v).split('.')[0] for k, v in sym_map.items()}

lib = Eall.sum(axis=1)
Lcpm = np.log2(Eall / lib[:, None] * 1e6 + 1)
del Eall; gc.collect()
log('Lcpm ready')
col_pos = {g: i for i, g in enumerate(cols)}
Lcpm_np = Lcpm  # ndarray (90, 59892)

def score_prog(genes, dirs):
    av = [(col_pos[g], dd) for g, dd in zip(genes, dirs) if g in col_pos]
    if len(av) < 5: return None
    idx = [a[0] for a in av]; d2 = np.array([a[1] for a in av], float)
    return (Lcpm_np[:, idx] * d2[None, :]).mean(axis=1)

prog_scores = {}
for prog in frozen_programmes:
    if prog == 'activated_monocyte_identity':
        genes = [str(g).split('.')[0] for g in mono_sig.ensembl.values]; dirs = mono_sig.direction.values
    elif prog == 'PD_molecular_state':
        sub = locked[locked.signature == prog]
        genes = [str(g).split('.')[0] for g in sub.gene.values]; dirs = sub.orient_bulk_PD_minus_HC.values
    else:
        sub = locked[locked.signature == prog].copy()
        sub['ens'] = sub.gene.map(sym_map); sub = sub[sub.ens.notna()]
        sub = sub[sub.orient_bulk_PD_minus_HC.notna()]   # drop NaN-oriented genes
        genes = sub.ens.values; dirs = sub.orient_bulk_PD_minus_HC.values
    s = score_prog(genes, dirs)
    if s is not None:
        prog_scores[prog] = s
        print(f'  {prog}: {len(genes)} genes')
prog_df = pd.DataFrame(prog_scores, index=Xs.index)
del Lcpm; gc.collect()

# V3: 15-pair programme deltas vs stored
pd_stored = pd.read_csv(f'{M}/biological_validation/09_longitudinal/programme_deltas.csv')
meta_r = meta.reset_index()
coh2sid = dict(zip(meta_r.cohort_id, meta_r.sample_id))
errs, nchecked = [], 0
for _, r in pd_stored.iterrows():
    p, prog = r['patient'], r['programme']
    bl_sid = coh2sid.get(p)
    fu_sid = coh2sid.get(f'{p}-FU1', coh2sid.get(f'{p}-FU2'))
    if bl_sid is None or fu_sid is None or prog not in prog_df.columns: continue
    if bl_sid not in prog_df.index or fu_sid not in prog_df.index: continue
    d_re = float(prog_df.loc[fu_sid, prog]) - float(prog_df.loc[bl_sid, prog])
    errs.append(abs(d_re - float(r['delta']))); nchecked += 1
print(f'V3 programme deltas vs stored (n={nchecked}): max|diff|={max(errs):.2e} median={np.median(errs):.2e}')

# ---- assemble ----
pr = pd.read_csv(f'{M}/scores/rbd_projection_all_fits.csv')
en = pr[pr.representation == 'elastic_net_logit']
axis_iRBD = en.groupby('subject').axis_position.median()
pa = pd.read_csv(f'{M}/scores/primary_axis.csv').set_index('subject')
out = compact6_rec.rename('compact6_reconstructed').to_frame()
out = out.join(prog_df)
out['axis_position_stored'] = pa.axis_position
out.loc[axis_iRBD.index, 'axis_position_iRBD_median25'] = axis_iRBD
out['group'] = meta.group; out['cohort_id'] = meta.cohort_id
out['diagnosis'] = meta.diagnosis; out['source_dataset'] = meta.source_dataset
out['sex'] = meta.sex; out['age'] = meta.age
out['lib_size'] = lib
out.to_csv(f'{OUT}/analysis_scores.csv')
print('saved analysis_scores.csv:', out.shape)
json.dump({'v1_max_dmu': float(d_mu.max()), 'v1_max_dsd': float(d_sd.max()),
           'v2_r': float(np.corrcoef(j.compact6_score[okm], j.rec[okm])[0,1]),
           'v2_max_abs_diff': float(diff.abs().max()),
           'v3_n': nchecked, 'v3_max_diff': float(max(errs)), 'v3_median_diff': float(np.median(errs)),
           'ref_genes': int(ok.sum()), 'sf_fallbacks_all': fb_all},
          open(f'{OUT}/validation_summary.json', 'w'), indent=1)
print('DONE')
