#!/usr/bin/env Rscript
# run_fgsea.R — pre-ranked gene-set enrichment (fgsea) on the DESeq2 stat ranking.
#
# PROVENANCE: RECONSTRUCTED driver (archived fgsea result CSVs exist under
# q1_paper/03_pathway but the calling script was not archived). Parameters from
# the original session record: MSigDB 2024.1.Hs Hallmark (h.all) + Reactome
# (c2.cp.reactome) symbol GMTs, merged and de-prefixed; 1,488 sets tested;
# minSize 10, maxSize 600 (archived table sizes 10-551); ranking statistic =
# DESeq2 PD-vs-HC contrast stat (RECOVERED EXACTLY — the archived DE tables
# reproduce bit-for-bit from the shipped inputs, see
# verification/verify_de_original.R and verify_fgsea_ranking.py); BH across
# pathways within each contrast.
#
# GENE-SET RELEASE NOTE: the original merged GMT was not archived.
# See config/gene_sets/README.md for retrieval and checksums. Hallmark sets are
# confirmed as the 2024.1.Hs Hallmark GMT. The original Reactome input (1,839
# sets with pre-2023 names) does NOT match the 2024.1.Hs Reactome GMT (1,736
# sets) or any msigdbr build checked; its source release is UNRESOLVED. A
# targeted re-execution with the 2024.1.Hs GMTs is biologically concordant but
# not numerically exact (1,393 sets pass the size filter vs 1,488 archived; NES
# rho 0.990) — classified PARTIAL REPRODUCTION; see
# verification/verify_fgsea_rerun_2024_1.R. The archived result tables remain
# the authoritative original outputs. Ranking recovery is verified separately in
# verification/verify_fgsea_ranking.py.
#
# Archived reference anchors (verification_manifest.tsv):
#   TNFA_SIGNALING_VIA_NFKB  NES 2.196  padj 2.4e-17   (PD vs HC)
#   NEUTROPHIL_DEGRANULATION NES 1.878  padj 3.4e-17   (PD vs HC)
#   translation-related sets NES -2.5 to -3.2           (PD vs HC)

suppressPackageStartupMessages(library(fgsea))
suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
data_dir <- Sys.getenv("RBD_DATA_DIR", "data/original")
out_dir  <- Sys.getenv("RBD_OUT_DIR", "outputs")
config   <- Sys.getenv("RBD_CONFIG_DIR", "config")
msig_fp  <- if (length(args) >= 1) args[1] else {
  cand <- c(file.path(data_dir, "gene_sets", "msigdb_hallmark_reactome.gmt.gz"),
            file.path(data_dir, "gene_sets", "msigdb_hallmark_reactome.gmt"),
            file.path(config, "gene_sets", "msigdb_hallmark_reactome.gmt.gz"),
            file.path(config, "gene_sets", "msigdb_hallmark_reactome.gmt"))
  cand[file.exists(cand)][1]
}
if (is.na(msig_fp)) stop("no msigdb_hallmark_reactome GMT found (see config/gene_sets/README.md)")

# ranking: DESeq2 stat per contrast (script of record: deseq2_primary.R outputs)
de_dir <- file.path(out_dir, "de")
contrasts <- c("PD_vs_HC", "RBD_vs_HC", "PD_vs_RBD")

pathways <- gmtPathways(msig_fp)

dir.create(file.path(out_dir, "pathway"), recursive = TRUE, showWarnings = FALSE)
for (tag in contrasts) {
  fp <- file.path(de_dir, paste0(tag, "_DESeq2_full.csv"))
  if (!file.exists(fp)) { cat("missing", fp, "- run deseq2_primary.R first\n"); next }
  d <- fread(fp)
  ranks <- d$stat
  names(ranks) <- d$gene_id
  ranks <- ranks[!is.na(ranks)]
  ranks <- sort(ranks, decreasing = TRUE)

  fg <- fgseaMultilevel(pathways, stats = ranks, minSize = 10, maxSize = 600)
  fg <- as.data.frame(fg)
  fg$leadingEdge <- vapply(fg$leadingEdge, function(x) paste(x, collapse = ";"), "")
  setorder(as.data.table(fg), padj)
  out <- data.frame(pathway = fg$pathway, NES = fg$NES, size = fg$size,
                    pval = fg$pval, padj_BH = fg$padj,
                    contrast = tag, leadingEdge = fg$leadingEdge)
  fwrite(out, file.path(out_dir, "pathway", paste0("fgsea_", tag, ".csv")))
  cat(sprintf("fgsea %s: %d pathways\n", tag, nrow(out)))
}
