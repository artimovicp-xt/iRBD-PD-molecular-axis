#!/usr/bin/env Rscript
# deseq2_original_71baseline.R — RESTORED ORIGINAL primary differential-expression
# workflow (ws1_deseq2.R of the original analysis record).
#
# PROVENANCE: RESTORED (not reconstructed). The original script was not archived,
# but its head is preserved verbatim in the session execution trace and its design
# is documented in the original session plan. The workflow below reproduces the
# archived result tables EXACTLY (verification/verify_de_original.R):
#
#   - input: the shipped count matrix counts_combined_raw.csv (59,892 genes x 90
#     samples; all-integer, coercion a no-op), subset to the 71 BASELINE samples
#     (20 HC / 31 iRBD / 20 PD)
#   - design: ~ source_dataset + group   (no age/sex term in the primary model)
#   - DESeq2 1.46.0, apeglm 1.28.0 shrinkage
#   - results(..., alpha = 0.05)  <- independent-filtering alpha; REQUIRED to
#     reproduce the archived tables (default alpha = 0.1 gives 159, not 198,
#     with identical p-values and baseMean)
#   - contrasts: PD vs HC, RBD vs HC, PD vs RBD
#   - sensitivity models: ~ source_dataset + group + age + sex; outlier exclusion
#     IDs are supplied at runtime via RBD_DROP_SAMPLES (comma-separated) with the
#     controlled-access data and are NOT disclosed in the public package (two
#     sample-level exclusions under the original convention)
#
# Verified agreement with the archived tables (01_de/):
#   PD_vs_HC  198 FDR genes (membership identical; padj max rel. diff 5.5e-11)
#   RBD_vs_HC  18 FDR genes (membership identical)
#   PD_vs_RBD  90 FDR genes (membership identical)
#
# NOTE ON STAGES. This is the 71-baseline biological-characterisation DE stage.
# The FINAL cross-sectional analysis frame (74 participants = 40 development
# samples + 34 iRBD index samples; RBD vs HC with 111 FDR genes; the age/sex-
# adjusted n34 sensitivity with 5 genes) is a separate, later stage and is
# implemented in deseq2_n34_agesex.R. The two stages use different sample sets
# and are not interchangeable.

suppressPackageStartupMessages({library(DESeq2); library(apeglm)})
options(stringsAsFactors = FALSE)

UP  <- Sys.getenv("RBD_DATA_DIR", "data/original")
OUT <- Sys.getenv("RBD_OUT_DIR", "outputs/original_de")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

## ---- inputs (as in the original script head, recovered from the trace) ----
counts <- read.csv(file.path(UP, "counts_combined_raw.csv"), row.names = 1, check.names = FALSE)
counts <- as.matrix(counts); storage.mode(counts) <- "integer"   # no-op on the shipped matrix
meta <- read.csv(file.path(UP, "metadata_combined_clean.csv"), stringsAsFactors = FALSE)
base <- read.csv(file.path(UP, "metadata_baseline_only.csv"), stringsAsFactors = FALSE)

meta_b <- meta[match(base$sample_id, meta$sample_id), ]
stopifnot(nrow(meta_b) == 71, all(meta_b$sample_id == base$sample_id))
counts_b <- counts[, meta_b$sample_id]

meta_b$source_dataset <- factor(meta_b$source_dataset)
meta_b$group          <- factor(meta_b$group)          # levels: HC, PD, RBD (alphabetical)

run_one <- function(cnts, md, label, alpha = 0.05) {
  dds <- DESeqDataSetFromMatrix(cnts, md, ~ source_dataset + group)
  dds <- DESeq(dds, quiet = TRUE)
  export <- function(contrast, tag) {
    res0 <- results(dds, contrast = contrast, alpha = alpha)   # alpha = 0.05 is REQUIRED
    coef_name <- paste0("group_", contrast[2], "_vs_", contrast[3])
    if (coef_name %in% resultsNames(dds)) {
      shr <- lfcShrink(dds, coef = coef_name, type = "apeglm", res = res0, quiet = TRUE)
      shr_lfc <- shr$log2FoldChange
    } else {
      # apeglm shrinkage is coefficient-based; the PD-vs-RBD contrast has no
      # single coefficient in the 3-level factor, so the unshrunken contrast
      # LFC is exported (the archived table carries the same unshrunken LFC).
      shr_lfc <- rep(NA_real_, nrow(res0))
    }
    out <- data.frame(gene_id = rownames(res0), baseMean = res0$baseMean,
                      log2FC = res0$log2FoldChange, lfcSE = res0$lfcSE,
                      log2FC_shrunk = shr_lfc,
                      stat = if (is.null(res0$stat)) NA_real_ else res0$stat,
                      pvalue = res0$pvalue, padj = res0$padj, check.names = FALSE)
    write.csv(out, file.path(OUT, paste0(tag, "_DESeq2_full.csv")), row.names = FALSE)
    sig <- out[!is.na(out$padj) & out$padj < 0.05, ]
    write.csv(sig, file.path(OUT, paste0(tag, "_FDR_genes.csv")), row.names = FALSE)
    cat(sprintf("%s: %d genes tested, %d padj<0.05\n",
                tag, sum(!is.na(res0$pvalue)), nrow(sig)))
    invisible(out)
  }
  export(c("group", "PD",  "HC"),  "PD_vs_HC")
  export(c("group", "RBD", "HC"),  "RBD_vs_HC")
  export(c("group", "PD",  "RBD"), "PD_vs_RBD")

  ## ---- sensitivity 1: age + sex ----
  md2 <- md; md2$age <- as.numeric(md2$age); md2$sex <- factor(md2$sex)
  dds2 <- DESeqDataSetFromMatrix(cnts, md2, ~ source_dataset + group + age + sex)
  dds2 <- DESeq(dds2, quiet = TRUE)
  for (spec in list(c("PD", "HC", "PD_vs_HC"), c("RBD", "HC", "RBD_vs_HC"))) {
    r <- results(dds2, contrast = c("group", spec[1], spec[2]), alpha = alpha)
    o <- data.frame(gene_id = rownames(r), baseMean = r$baseMean, log2FC = r$log2FoldChange,
                    lfcSE = r$lfcSE, stat = r$stat, pvalue = r$pvalue, padj = r$padj)
    write.csv(o, file.path(OUT, paste0("sens_cov_", spec[3], "_DESeq2_full.csv")), row.names = FALSE)
    s <- o[!is.na(o$padj) & o$padj < 0.05, ]
    write.csv(s, file.path(OUT, paste0("sens_cov_", spec[3], "_FDR_genes.csv")), row.names = FALSE)
    cat(sprintf("sens_cov_%s: FDR<0.05 = %d\n", spec[3], nrow(s)))
  }

  ## ---- sensitivity 2: outlier exclusion (original convention) ----
  keep <- !(colnames(cnts) %in% drop_ids)
  md3  <- md[keep, ]; cnts3 <- cnts[, keep]
  md3$age <- as.numeric(md3$age); md3$sex <- factor(md3$sex)
  dds3 <- DESeqDataSetFromMatrix(cnts3, md3, ~ source_dataset + group + age + sex)
  dds3 <- DESeq(dds3, quiet = TRUE)
  for (spec in list(c("PD", "HC", "PD_vs_HC"), c("RBD", "HC", "RBD_vs_HC"))) {
    r <- results(dds3, contrast = c("group", spec[1], spec[2]), alpha = alpha)
    o <- data.frame(gene_id = rownames(r), baseMean = r$baseMean, log2FC = r$log2FoldChange,
                    lfcSE = r$lfcSE, stat = r$stat, pvalue = r$pvalue, padj = r$padj)
    write.csv(o, file.path(OUT, paste0("sens_out_", spec[3], "_DESeq2_full.csv")), row.names = FALSE)
    s <- o[!is.na(o$padj) & o$padj < 0.05, ]
    write.csv(s, file.path(OUT, paste0("sens_out_", spec[3], "_FDR_genes.csv")), row.names = FALSE)
    cat(sprintf("sens_out_%s: FDR<0.05 = %d\n", spec[3], nrow(s)))
  }

  ## ---- VST on the 71 baselines (original 01_de/vst_baseline_71samples.csv) ----
  vsd <- vst(dds, blind = FALSE)
  write.csv(assay(vsd), file.path(OUT, "vst_baseline_71samples.csv"))
  cat("WS1 done.\n")
}

# Validate the two controlled-access sample IDs before writing any results.
drop_ids <- trimws(strsplit(Sys.getenv("RBD_DROP_SAMPLES", ""), ",", fixed = TRUE)[[1]])
if (length(drop_ids) != 2L || any(!nzchar(drop_ids)) || anyDuplicated(drop_ids) ||
    !all(drop_ids %in% colnames(counts_b)) || anyDuplicated(colnames(counts_b))) {
  stop("Set RBD_DROP_SAMPLES to two distinct, exact baseline count-column IDs.")
}
run_one(counts_b, meta_b, "primary")
