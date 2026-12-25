#!/usr/bin/env python3
"""verify_fgsea_ranking.py — consistency checks for archived fgsea results and
enrichment-parameter documentation.

Compare archived enrichment tables with the PD versus HC DESeq2 ranking.
The original merged GMT was unavailable. Hallmark matches MSigDB 2024.1.Hs.
The Reactome release remains unresolved. See verify_fgsea_rerun_2024_1.R
for a separate enrichment rerun.

Documented enrichment parameters (from the session record and table inspection)
  tool:            fgsea (fgseaMultilevel)
  ranking:         DESeq2 PD-vs-HC contrast statistic (stat), full 59,892-gene
                   input universe before filtering
  gene sets:       Hallmark (2024.1.Hs) and Reactome (release unresolved)
                   symbol GMTs, merged, names de-prefixed
  sets tested:     1,488 (PD_vs_HC); minSize 10, maxSize 600 (sizes 10-551)
  mult. testing:   BH within contrast (per-contrast family)
  outputs:         NES, size, nominal pval, BH padj, leading-edge genes

Run with --help for controlled input paths. The optional rerun check
estimates leading-edge symbol coverage, not equality of rank order.
"""
import argparse
import os
from pathlib import Path

import numpy as np
import pandas as pd

q1 = Path(os.environ.get("RBD_Q1_ARCHIVE", "."))
axis = Path(os.environ.get("RBD_AXIS_ARCHIVE", "."))
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("pathway_dir", nargs="?", default=q1 / "03_pathway")
parser.add_argument("de_dir", nargs="?", default=q1 / "01_de")
parser.add_argument("rerun_stat", nargs="?", help="Optional DE rerun CSV with gene_id")
parser.add_argument("--evidence", type=Path, default=axis / "biomarker_panel_v2_FINAL" /
                    "03_gene_evidence" / "candidate_gene_evidence_matrix.csv",
                    help="CSV mapping gene_id to symbol")
args = parser.parse_args()
pathway_dir, de_dir, rerun_stat = args.pathway_dir, args.de_dir, args.rerun_stat

failures = []


def check(name, cond, detail=""):
    print(f"[{'PASS' if cond else 'FAIL'}] {name} {detail}")
    if not cond:
        failures.append(name)


fg = pd.read_csv(f"{pathway_dir}/fgsea_PD_vs_HC.csv")
expected_cols = ["pathway", "NES", "size", "pval", "padj_BH", "contrast", "leadingEdge"]
check("archived fgsea table columns", list(fg.columns) == expected_cols)
check("1,488 gene sets tested (PD_vs_HC)", len(fg) == 1488, f"({len(fg)})")
check("sizes within documented minSize/maxSize (10-600)",
      fg["size"].min() >= 10 and fg["size"].max() <= 600,
      f"(range {fg['size'].min()}-{fg['size'].max()})")
check("all rows belong to the PD_vs_HC contrast", fg["contrast"].eq("PD_vs_HC").all())

# manuscript anchors (Figure 2B / SM9)
tnf = fg[fg.pathway == "TNFA_SIGNALING_VIA_NFKB"].iloc[0]
tel = fg[fg.pathway == "EUKARYOTIC_TRANSLATION_ELONGATION"].iloc[0]
check("TNFA_SIGNALING_VIA_NFKB NES = 2.196 (padj < 3e-17)",
      abs(tnf.NES - 2.196) < 5e-3 and tnf.padj_BH < 3e-17)
check("EUKARYOTIC_TRANSLATION_ELONGATION NES = -3.19",
      abs(tel.NES + 3.1926) < 5e-3)

# ranking-direction consistency: leading-edge genes of top up-sets must be
# PD-upregulated in the verified DE table, top down-sets PD-downregulated
arc_full = pd.read_csv(f"{de_dir}/PD_vs_HC_DESeq2_full.csv")
ge = pd.read_csv(args.evidence)
sym_map = dict(zip(ge.gene_id, ge.symbol))

def le_direction(pathway):
    r = fg[fg.pathway == pathway].iloc[0]
    genes = [g for g in str(r.leadingEdge).split(";") if g and g != "nan"]
    ids = [g for g, s in sym_map.items() if s in set(genes)]
    if not ids:
        return None
    s = arc_full.set_index("gene_id").loc[[i for i in ids if i in set(arc_full.gene_id)], "log2FC"]
    return float(np.sign(s.mean()))


up = le_direction("TNFA_SIGNALING_VIA_NFKB")
down = le_direction("EUKARYOTIC_TRANSLATION_ELONGATION")
check("leading-edge direction consistent with verified DE (up-set > 0, down-set < 0)",
      up == 1 and down == -1, f"(up {up}, down {down})")

# Optional symbol coverage of a DE rerun.
if rerun_stat:
    rer = pd.read_csv(rerun_stat)
    symbols = set(ge.loc[ge.gene_id.isin(rer.gene_id), "symbol"].dropna())
    covered = fg[fg.leadingEdge.notna()].leadingEdge.apply(
        lambda s: np.mean([g.strip() in symbols
                           for g in str(s).split(";") if g]))
    check("rerun gene IDs cover leading-edge symbols through the supplied mapping",
          covered.mean() > 0.99, f"(mean coverage {covered.mean():.4f})")

print("Pathway checks only. See config/gene_sets/README.md for Hallmark and Reactome sources.")

if failures:
    print(f"\nVERIFY_FGSEA_RANKING: FAIL ({failures})")
    raise SystemExit(1)
print("\nVERIFY_FGSEA_RANKING: PASS (archived pathway checks)")
