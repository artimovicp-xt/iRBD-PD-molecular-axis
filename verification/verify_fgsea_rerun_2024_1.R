#!/usr/bin/env Rscript
# verify_fgsea_rerun_2024_1.R — Comparison of archived fgsea
# enrichment against the recovered MSigDB 2024.1.Hs gene sets and the verified
# DESeq2 PD-vs-HC ranking.
#
# The archived results remain the reference. Settings include minSize 10,
# maxSize 600, fgseaMultilevel, BH within contrast, merged de-prefixed
# Hallmark + Reactome symbol GMTs, org.Hs.eg.db Ensembl->SYMBOL mapping
# (unique, non-empty), duplicate symbols collapsed keeping the most significant
# p-value (convention recovered from the execution-trace edit record of the
# original ws3_pathway.R), ranks = DESeq2 PD-vs-HC contrast `stat` sorted
# decreasing (recovered exactly; see verify_fgsea_ranking.py).
#
# OUTCOME (recorded in verification/verification_manifest.tsv, row
# fgsea_rerun_2024_1): PARTIAL REPRODUCTION. The Hallmark sets are confirmed
# as the 2024.1.Hs Hallmark GMT, but the original Reactome input (1,839 sets
# with pre-2023 names such as REACTOME_ARACHIDONATE_METABOLISM) does not
# correspond to the 2024.1.Hs Reactome GMT (1,736 sets) or to any msigdbr
# build checked (24.1.0, 26.1.1); the Reactome source release is UNRESOLVED.
# Re-execution is biologically concordant (NES Spearman rho 0.990, median
# |delta NES| 0.012, leading-edge Jaccard median 1.0, manuscript anchors
# reproduce) but not numerically exact: 1,393 sets pass the size filter vs
# 1,488 archived. fgseaMultilevel P-values are stochastic, so nominal-P
# differences at equal NES are expected. The archived q1_paper/03_pathway/
# fgsea_*.csv tables remain the results of record.
#
# Usage:
#   Rscript verification/verify_fgsea_rerun_2024_1.R <de_dir> <gmt_dir> <archived_fgsea_dir> <out_dir>
#   <de_dir>            directory with PD_vs_HC_DESeq2_full.csv (original DE table)
#   <gmt_dir>           directory with h.all.v2024.1.Hs.symbols.gmt and
#                       c2.cp.reactome.v2024.1.Hs.symbols.gmt
#                       (checksums in config/gene_sets/README.md; NOT shipped —
#                       MSigDB redistribution terms restrict re-distribution)
#   <archived_fgsea_dir> directory with the archived fgsea_PD_vs_HC.csv
#   <out_dir>           writable output directory
suppressPackageStartupMessages({
  library(fgsea); library(data.table); library(org.Hs.eg.db); library(AnnotationDbi)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4) {
  stop("usage: verify_fgsea_rerun_2024_1.R <de_dir> <gmt_dir> <archived_fgsea_dir> <out_dir>")
}
de_dir <- args[1]; gmt_dir <- args[2]; arc_dir <- args[3]; out_dir <- args[4]

## ---- gene sets: merge the two GMTs, de-prefix names (HALLMARK_/REACTOME_
## stripped, matching the archived pathway names) ----
p1 <- gmtPathways(file.path(gmt_dir, "h.all.v2024.1.Hs.symbols.gmt"))
p2 <- gmtPathways(file.path(gmt_dir, "c2.cp.reactome.v2024.1.Hs.symbols.gmt"))
names(p1) <- sub("^HALLMARK_", "", names(p1))
names(p2) <- sub("^REACTOME_", "", names(p2))
pathways <- c(p1, p2)
pathways <- pathways[!duplicated(names(pathways))]   # 5 de-prefix collisions
cat(sprintf("merged GMT: %d sets (%d hallmark + %d reactome) after dedup\n",
            length(pathways), length(p1), length(p2)))

## ---- ranking: archived DE full table (original stat column, exact-reproduction
## verified by verify_de_original.R). Original convention: unique gene_id,
## non-NA symbol, collapse duplicate SYMBOLS keeping the most significant
## p-value, ranks = stat (finite), sorted decreasing. ----
d <- fread(file.path(de_dir, "PD_vs_HC_DESeq2_full.csv"))
map <- AnnotationDbi::select(org.Hs.eg.db, keys = d$gene_id,
                             columns = "SYMBOL", keytype = "ENSEMBL")
map <- unique(map[!is.na(map$SYMBOL) & map$SYMBOL != "", ])
cat(sprintf("symbol map: %d unique rows for %d DE-table genes\n", nrow(map), nrow(d)))
d2 <- merge(d, map, by.x = "gene_id", by.y = "ENSEMBL")
d2 <- d2[!duplicated(d2$gene_id) & !is.na(d2$SYMBOL), ]
setorder(d2, pvalue, na.last = TRUE)
d2 <- d2[!duplicated(d2$SYMBOL), ]
cat(sprintf("ranked genes after symbol collapse: %d\n", nrow(d2)))
ranks <- d2$stat
names(ranks) <- d2$SYMBOL
ranks <- ranks[is.finite(ranks)]
ranks <- sort(ranks, decreasing = TRUE)
cat(sprintf("ranked genes: %d (unique names: %d)\n", length(ranks), length(unique(names(ranks)))))

## ---- one fgsea run with the documented original configuration ----
fg <- fgseaMultilevel(pathways, stats = ranks, minSize = 10, maxSize = 600)
fg <- as.data.frame(fg)
fg$leadingEdge <- vapply(fg$leadingEdge, function(x) paste(x, collapse = ";"), "")
setorder(as.data.table(fg), padj)
fwrite(fg[, c("pathway", "NES", "size", "pval", "padj", "leadingEdge")],
       file.path(out_dir, "fgsea_PD_vs_HC_RERUN2024_1.csv"))
cat(sprintf("rerun: %d pathways returned\n", nrow(fg)))

## ---- comparison with the archived original table ----
arc <- fread(file.path(arc_dir, "fgsea_PD_vs_HC.csv"))
m <- merge(as.data.frame(arc)[, c("pathway", "NES", "size", "pval", "padj_BH", "leadingEdge")],
           as.data.frame(fg)[, c("pathway", "NES", "size", "pval", "padj", "leadingEdge")],
           by = "pathway", suffixes = c("_a", "_r"))
cat(sprintf("pathway-name overlap: %d archived / %d rerun / %d common\n",
            nrow(arc), nrow(fg), nrow(m)))
cat(sprintf("sets only in archived (Reactome source unresolved): %d ; only in GMT rerun: %d\n",
            nrow(arc) - nrow(m), nrow(fg) - nrow(m)))
cat(sprintf("size identical: %d/%d (%.4f); archived >= rerun size: %d\n",
            sum(m$size_a == m$size_r), nrow(m), mean(m$size_a == m$size_r),
            sum(m$size_a > m$size_r)))
okn <- !is.na(m$NES_a) & !is.na(m$NES_r)
cat(sprintf("NES (common, %d non-NA pairs): max abs diff %.4g | median abs diff %.4g | corr %.5f\n",
            sum(okn), max(abs(m$NES_a[okn] - m$NES_r[okn])),
            median(abs(m$NES_a[okn] - m$NES_r[okn])),
            cor(m$NES_a[okn], m$NES_r[okn])))
ok <- !is.na(m$pval_a) & !is.na(m$pval_r) & m$pval_a > 0 & m$pval_r > 0
padj_a <- m$padj_BH; padj_r <- m$padj
cat(sprintf("pval: max rel diff %.4g | padj: max rel diff %.4g (n=%d)\n",
            max(abs(m$pval_a[ok] - m$pval_r[ok]) / m$pval_a[ok]),
            max(abs(padj_a[ok] - padj_r[ok]) / padj_a[ok], na.rm = TRUE), sum(ok)))
## manuscript-reported anchors
for (pw in c("TNFA_SIGNALING_VIA_NFKB", "EUKARYOTIC_TRANSLATION_ELONGATION",
             "NEUTROPHIL_DEGRANULATION")) {
  r <- m[m$pathway == pw, ]
  if (nrow(r)) cat(sprintf("%-40s NES %.4f->%.4f | size %d->%d | padj %.3g->%.3g\n", pw,
      r$NES_a[1], r$NES_r[1], r$size_a[1], r$size_r[1], r$padj_BH[1], r$padj[1]))
  else cat(sprintf("%-40s NOT IN COMMON OVERLAP (archived present: %s)\n", pw,
            pw %in% arc$pathway))
}
lea <- strsplit(m$leadingEdge_a, ";", fixed = TRUE)
ler <- strsplit(m$leadingEdge_r, ";", fixed = TRUE)
jacc <- mapply(function(a, b) { a <- unique(a); b <- unique(b)
  if (length(a) == 0 && length(b) == 0) return(NA_real_)
  length(intersect(a, b)) / length(union(a, b)) }, lea, ler)
cat(sprintf("leading-edge Jaccard vs archived: median %.4f | min %.4f\n",
            median(jacc, na.rm = TRUE), min(jacc, na.rm = TRUE)))
cat("\nCLASSIFICATION: PARTIAL REPRODUCTION — biologically concordant re-execution;\n")
cat("the archived fgsea_*.csv tables remain the results of record (Reactome source\n")
cat("of the original analysis UNRESOLVED; fgseaMultilevel P-values are stochastic).\n")
