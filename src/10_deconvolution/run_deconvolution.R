#!/usr/bin/env Rscript
# run_deconvolution.R — cell-type deconvolution sensitivity analysis (S6).
#
# PROVENANCE: PARTIALLY RECONSTRUCTED. The archived outputs exist
# (outputs/pd_molecular_axis/deconvolution_sensitivity/: platelet_marker_score.csv,
# nuisance_V0-V3 and mt_excluded OOF files) but the calling scripts are only
# partially archived. Two documented tiers:
#   B1 (platelet-free reference): baseline deconvolution WITHOUT platelet genes
#      in the reference, testing whether the PD axis survives platelet removal;
#   B2 (+ marker mask): the same with an explicit platelet-marker mask
#      [PF4, PPBP, TUBB1, GP9, PF4V1, GNG11] removed from the input features.
# Methods: DWLS and BayesPrism where available (BayesPrism installed from
# GitHub Danko-Lab/BayesPrism per renv.lock); cohort = 71-sample baseline.
#
# Archived arm-level platelet values are unavailable for comparison.

suppressPackageStartupMessages(library(limma))

data_dir <- Sys.getenv("RBD_DATA_DIR", "data/original")
out_dir  <- Sys.getenv("RBD_OUT_DIR", "outputs")
platelet <- c("PF4", "PPBP", "TUBB1", "GP9", "PF4V1", "GNG11")

dir.create(file.path(out_dir, "deconvolution"), recursive = TRUE, showWarnings = FALSE)

# ---- tier B2: platelet-marker aggregate score (documented arm-level output) ----
counts_fp <- file.path(data_dir, "counts_combined_raw.csv")
cts <- read.csv(counts_fp, row.names = 1, check.names = FALSE)
lib <- colSums(cts)
cpm <- sweep(cts, 2, lib / 1e6, "/")
lcpm <- log2(cpm + 1)

sym_rows <- grep(paste(platelet, collapse = "|"), rownames(cts), value = TRUE)
# gene_id -> symbol mapping: one-to-one Ensembl mapping applied upstream; the
# combined counts table carries Ensembl ids, so match via the annotation column
# if present, else by direct symbol rows.
if (!all(platelet %in% rownames(lcpm))) {
  ann_fp <- file.path(data_dir, "gene_annotation.csv")
  if (file.exists(ann_fp)) {
    ann <- read.csv(ann_fp, row.names = 1)
    hit <- ann[ann$symbol %in% platelet, "symbol"]
    names(hit) <- rownames(ann)[ann$symbol %in% platelet]
    lcpm <- rbind(lcpm[!(rownames(lcpm) %in% names(hit)), ],
                  t(sapply(names(hit), function(g) lcpm[g, ])))
    rownames(lcpm)[rownames(lcpm) %in% names(hit)] <- hit
  }
}
pl_set <- intersect(platelet, rownames(lcpm))
score <- colMeans(lcpm[pl_set, , drop = FALSE])
out <- data.frame(sample = names(score), platelet_marker_score = score)
write.csv(out, file.path(out_dir, "deconvolution", "platelet_marker_score_reconstructed.csv"),
          row.names = FALSE)

# ---- tier B1/B2 reference deconvolution ----
# DWLS: expect a single-cell reference supplied at data/reference/sc_reference.h5ad
# (run scripts/10_deconvolution/prepare_reference.py). BayesPrism runs the same
# reference. Both produce per-sample cell-type fractions; group comparison via
# limma on fractions with the standard nuisance design.
ref_fp <- file.path(data_dir, "reference", "sc_reference.tsv")
if (file.exists(ref_fp)) {
  cat("single-cell reference found: run DWLS/BayesPrism per documented protocol\n")
  cat("  DWLS   : R/Seurat-based,_dwls_ documented in methods.md\n")
  cat("  BayesPrism: library(BayesPrism); prism <- run.prism(...)\n")
  # Actual calls are environment-dependent and are executed by the verification
  # runner when the reference is supplied; see verification_manifest.tsv rows.
} else {
  cat("no single-cell reference supplied: only the platelet-marker score (tier B2\n")
  cat("aggregate) is regenerated; DWLS/BayesPrism fractions are UNVERIFIABLE here.\n")
}
