"""s05_permutations.py — Full-selection label permutations (Freedman-Lane, locked scheme).
# Archived paths refer to the controlled study environment. Adapt locally before use.

Endpoint: median across 5 repeats of per-repeat OOF HC-vs-PD Cliff's delta
(12-gene panel primary; compact panel secondary). Every label-dependent operation
is recomputed under the permuted outcome, INCLUDING the confirmatory-axis fits
used inside panel-size selection (inner-train-derived axes, fixed EN config,
refit on permuted labels). Outer folds stay locked; inner splits re-derived from
permuted labels (label-dependent by design).

Usage: python s05_permutations.py <start> <stop>   (1-based, inclusive; checkpointed)
"""
import sys, json, time, os
import numpy as np
import pandas as pd

sys.path.insert(0, "/workspace/panel_v2")
import panel_lib as pl
import selection_core as sc

UP = "/mnt/user-uploads"
ROOT = "/mnt/results/outputs/pd_molecular_axis/biomarker_panel_v2_FINAL"
CKPT = "/mnt/shared-workspace/shared/panel_v2"

start, stop = int(sys.argv[1]), int(sys.argv[2])

X, meta = pl.load_counts(f"{UP}/counts_baseline_only.csv", f"{UP}/metadata_baseline_only.csv")
meta = meta.loc[X.columns]
m40 = meta[meta["group"].isin(["HC", "PD"])]
X40 = X[m40.index].T
y_real = (m40["diagnosis"] == "PD").astype(int).to_numpy()
src = (m40["source_dataset"] == "new").astype(int).to_numpy()
sex = (m40["sex"] == "M").astype(int).to_numpy()

ann = pd.read_csv("/workspace/bv/data/full_gene_annotation.csv").set_index("ensembl_base")
base_ids = X40.columns.str.split(".").str[0]
sym = pd.Series(base_ids.map(ann["symbol"]), index=X40.columns)
bio = pd.Series(base_ids.map(ann["biotype"]), index=X40.columns)
static_mask = pl.static_eligibility(X40.columns, sym, bio).to_numpy()

oof = pd.read_csv("/mnt/results/outputs/pd_molecular_axis/scores/oof_positions_v90.csv")
en = oof[oof["representation"] == "elastic_net_logit"]
fa = {}
for rep in sorted(en["repeat"].unique()):
    r = en[en["repeat"] == rep]
    for f in sorted(r["fold"].unique()):
        fa[(int(rep), int(f))] = r[r["fold"] == f]["subject"].tolist()
s2i = {s: i for i, s in enumerate(m40.index)}

# ---- Freedman-Lane (locked implementation, permute_en.py)
Xd = np.column_stack([np.ones(len(y_real)), src, sex])
beta_y, *_ = np.linalg.lstsq(Xd, y_real.astype(float), rcond=None)
resid_y = y_real - Xd @ beta_y


def permuted_labels(perm_id):
    rng = np.random.default_rng(777000 + perm_id)
    y_perm = np.round(Xd @ beta_y + rng.permutation(resid_y)).clip(0, 1).astype(int)
    if y_perm.sum() < 5 or (1 - y_perm).sum() < 5:
        y_perm = rng.permutation(y_real)
    return y_perm


def _fold_job(args):
    (rep, f), subs, y = args
    te = np.array([s2i[s] for s in subs])
    tr = np.array([i for i in range(40) if i not in set(te)])
    seed = pl.SEED + 500000 + rep * 100 + f
    res = sc.run_fold(X40, y, src, sex, tr, te, static_mask, seed=seed)
    return (rep, f, te, res["oof_te_12"],
            res["oof_te_compact"] if res["oof_te_compact"] is not None else None)


def run_once(y):
    """Full selection under labels y; returns per-repeat OOF Cliff's deltas."""
    from joblib import Parallel, delayed
    oof_12 = np.full((5, 40), np.nan)
    oof_c = np.full((5, 40), np.nan)
    jobs = [((rep, f), subs, y) for (rep, f), subs in sorted(fa.items())]
    for rep, f, te, s12, sc_ in Parallel(n_jobs=5)(delayed(_fold_job)(j) for j in jobs):
        for j, i in enumerate(te):
            oof_12[rep - 1, i] = s12[j]
            if sc_ is not None:
                oof_c[rep - 1, i] = sc_[j]
    cds12, cdsc = [], []
    for rep in range(1, 6):
        subs_rep = [s for f in range(1, 6) for s in fa[(rep, f)]]
        idx = [s2i[s] for s in subs_rep]
        g = y[idx]
        s12 = oof_12[rep - 1, idx]
        cds12.append(pl.cliff_delta(s12[g == 0], s12[g == 1]))
        sc_ = oof_c[rep - 1, idx]
        ok = np.isfinite(sc_)
        cdsc.append(pl.cliff_delta(sc_[ok][g[ok] == 0], sc_[ok][g[ok] == 1]) if ok.sum() == 40 else np.nan)
    return float(np.median(cds12)), float(np.nanmedian(cdsc))


t0 = time.time()
out = []
ckpt_path = f"{CKPT}/perm_results_{start}_{stop}.csv"
for perm in range(start, stop + 1):
    y_perm = permuted_labels(perm)
    cd12, cdc = run_once(y_perm)
    out.append({"perm": perm, "cliffs_delta_12": cd12, "cliffs_delta_compact": cdc,
                "elapsed_s": time.time() - t0})
    pd.DataFrame(out).to_csv(ckpt_path, index=False)
    print(f"perm {perm}: cd12={cd12:.3f} cdC={cdc:.3f} [{time.time()-t0:.0f}s]", flush=True)
print("DONE", flush=True)
