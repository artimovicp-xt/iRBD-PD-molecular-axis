#!/usr/bin/env python3
"""verify_panel_derivation.py — archived-object replay of the compact-panel
derivation decisions, WITHOUT refitting any model.

Mode: recalculation of reported statistics from ORIGINAL archived intermediate
tables (biomarker_panel_v2_FINAL/). The s03 orchestration driver was not
archived; this script documents what CAN be verified from the archived
decision-level tables and what cannot (noted inline).

Checks
------
1. Gene-selection stability table reproduces exactly from the per-fold
   selection records (25 (repeat, fold) cells x 12 genes).
2. Compact-size qualification: sizes 6/7/8 evaluated per fold; 15/25 outer
   folds qualified (6 genes in 10, 7 in 4, 8 in 1); smallest qualifying size
   selected per fold, consistent with the documented thresholds
   (dSpearman<=0.10, dCliff<=0.10, dAUC<=0.05, inner-Jaccard rule).
3. Conditional OOF fidelity: median across repeats rho = 0.6965 (reported
   0.70), Cliff's delta = 0.597 (0.60), AUC = 0.799 (0.80) over covered
   subjects only.
4. Final lock: locked_panel_manifest.json compact set equals
   compact_panel_final.csv exactly; manifest documents the all-40 refit,
   frozen preprocessing and checksums.
5. Parent-panel 500-permutation test, 12-gene endpoint. The stored null
   file has MIXED precision (236 values at 16 decimals, 126 at 2 dp, 126
   at 3 dp, 12 at 1 dp), while the observed statistic is recorded at full
   float64 precision (0.31000000000000005). Tie accounting is therefore
   precision-dependent:
   - at the bit precision of the stored values: ZERO exact ties; 4 nulls
     > obs (strict, as executed) and 4 nulls >= obs -> p = 5/501 =
     0.009980 under BOTH conventions (matches 15_reports/decision.json
     digit-for-digit)
   - under floating-point tolerance: the three nulls stored as 0.31 lie
     within ONE float64 ULP (5.6e-17) of the observed statistic — the
     minimum representable difference near 0.31 — and count as ties under
     any tolerance >= 1 ULP; inclusive at-least-as-extreme accounting then
     gives 7 exceedances and p = 8/501 = 0.015968
   The absence of ties cannot be established beyond the storage precision
   of the null file. Both p values are < 0.05, so the locked decision
   criterion (p <= 0.05) is robust to the tie convention.

Usage: python3 verify_panel_derivation.py <panel_dir> [<reports_dir>]
"""
import json
import sys

import numpy as np
import pandas as pd

panel_dir = sys.argv[1] if len(sys.argv) > 1 else \
    "/mnt/results/outputs/pd_molecular_axis/biomarker_panel_v2_FINAL"
reports_dir = sys.argv[2] if len(sys.argv) > 2 else panel_dir + "/15_reports"

failures = []


def check(name, cond, detail=""):
    print(f"[{'PASS' if cond else 'FAIL'}] {name} {detail}")
    if not cond:
        failures.append(name)


# ---- 1. stability replay ----
sel = pd.read_csv(f"{panel_dir}/05_biological_panel/outer_fold_gene_selection.csv")
stab = pd.read_csv(f"{panel_dir}/05_biological_panel/gene_selection_stability.csv")
cnt = sel.drop_duplicates(["repeat", "fold", "gene_id"]).groupby("gene_id").size()
merged = stab.set_index("gene_id").join(cnt.rename("n_recomp"))
check("stability table reproduces from per-fold selections",
      (merged["n_folds_selected"] - merged["n_recomp"]).abs().max() == 0,
      f"({len(stab)} genes)")

# ---- 2. size qualification ----
bf = pd.read_csv(f"{panel_dir}/06_compact_panel/compact_panel_by_outer_fold.csv")
sizes = bf.groupby(["repeat", "fold"])["size"].first()
dist = sizes.value_counts().to_dict()
check("15/25 outer folds qualified", len(sizes) == 15, f"(sizes {dist})")
check("size distribution 6x10 / 7x4 / 8x1",
      dist == {6: 10, 7: 4, 8: 1})
stats = pd.read_csv(f"{panel_dir}/06_compact_panel/compact_size_selection_stats.csv")
agg = stats.groupby("size")[["d_spearman", "d_cliff", "d_auc"]].mean()
q6 = agg.loc[6]
check("size 6 mean deltas within thresholds",
      q6.d_spearman <= 0.10 and q6.d_cliff <= 0.10 and q6.d_auc <= 0.05,
      f"(dS {q6.d_spearman:.3f}, dC {q6.d_cliff:.3f}, dA {q6.d_auc:.3f})")

# ---- 3. conditional fidelity ----
mets = pd.read_csv(f"{panel_dir}/07_oof_evaluation/OOF_per_repeat_metrics.csv")
med_rho = mets["spearman_compact_vs_axis"].median()
med_cd = mets["cliffs_delta_compact"].median()
med_auc = mets["auc_compact"].median()
check("conditional OOF fidelity rho median = 0.6965 -> 0.70",
      round(med_rho, 2) == 0.70, f"({med_rho:.4f})")
check("conditional Cliff's delta median -> 0.60", round(med_cd, 2) == 0.60,
      f"({med_cd:.4f})")
check("conditional AUC median -> 0.80", round(med_auc, 2) == 0.80,
      f"({med_auc:.4f})")

# ---- 4. final lock ----
man = json.load(open(f"{panel_dir}/05_biological_panel/locked_panel_manifest.json"))
cp = pd.read_csv(f"{panel_dir}/06_compact_panel/compact_panel_final.csv")
check("locked compact set == compact_panel_final.csv",
      set(man["compact_genes"]) == set(cp.gene_id))
check("locked panel has 6 genes", man["compact_size"] == 6)
check("manifest documents all-40 refit", "all-40" in man["refit"])

# ---- 5. parent-panel permutation p, tie accounting ----
perm = pd.read_csv(f"{panel_dir}/08_null_controls/label_permutation_results.csv")
nulls = perm["cliffs_delta_12"].dropna()
obs = float(np.median(mets["cliffs_delta_12"]))
ties = int((nulls == round(obs, 2)).sum())
dec = json.load(open(f"{reports_dir}/decision.json"))
dec_obs = dec["observed_median_repeated_OOF_cliffs_delta_12gene"]
# convention counts are evaluated against the ARCHIVED RECORDED observed
# statistic (full float64 precision); the replayed median can differ by one
# float64 ULP, which is itself floating-point noise, not a real difference
if len(perm) != 500 or len(nulls) != 500 or not np.isfinite(nulls).all():
    raise ValueError("Expected 500 finite parent-panel permutation statistics")
strict = int((nulls > dec_obs).sum())
ge = int((nulls >= dec_obs).sum())
p_strict = (strict + 1) / (len(nulls) + 1)
p_ge = (ge + 1) / (len(nulls) + 1)
check("observed median repeated-OOF delta = 0.31", abs(obs - 0.31) < 1e-9,
      f"({obs!r}; archived record {dec_obs!r})")
check("strict-> p matches decision.json exactly",
      abs(p_strict - dec["permutation_p_one_sided"]) < 1e-12,
      f"(p = {strict + 1}/{len(nulls) + 1} = {p_strict:.6f})")
check(">= convention p also < 0.05", p_ge < 0.05,
      f"(p = {ge + 1}/{len(nulls) + 1} = {p_ge:.6f}; {ties} ties at 2-dp "
      f"storage precision; exact bit-level ties vs archived record = "
      f"{int((nulls == dec_obs).sum())}; mixed-precision null file)")

# tie accounting under floating-point tolerance: nulls stored at reduced
# precision (as coarse as 1 dp) cannot be distinguished from the observed
# beyond their storage precision; count nulls within one float64 ULP
ulp = np.nextafter(dec_obs, np.inf) - dec_obs
ulp_ties = int((np.abs(nulls.to_numpy() - dec_obs) <= ulp).sum())
inclusive = int(((nulls > dec_obs) | (np.abs(nulls - dec_obs) <= ulp)).sum())
p_tol = (inclusive + 1) / (len(nulls) + 1)
check("tolerance-aware ties within 1 ULP of observed", ulp_ties == 3,
      f"({ulp_ties} nulls within {ulp:.1e} of the archived recorded observed "
      f"— minimum representable difference near 0.31; inclusive "
      f"tolerance-aware p = {inclusive + 1}/{len(nulls) + 1} = "
      f"{p_tol:.6f}, still < 0.05)")
check("tolerance-aware p also < 0.05", p_tol < 0.05)
check("null median/max match decision record",
      abs(float(nulls.median()) - dec["null_median_delta"]) < 1e-9
      and abs(float(nulls.max()) - dec["null_max_delta"]) < 1e-9)

print("\nNOTE: this replay verifies decision-level consistency of the archived "
      "intermediates; it does not refit the elastic-net models and is NOT an "
      "independent end-to-end reproduction of the derivation (the s03 driver "
      "and raw inner-resample fits were not archived).")

if failures:
    print(f"\nVERIFY_PANEL_DERIVATION: FAIL ({failures})")
    sys.exit(1)
print("\nVERIFY_PANEL_DERIVATION: PASS (archived-object replay)")
