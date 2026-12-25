#!/usr/bin/env Rscript
# deseq2_primary.R — primary differential expression analysis (PD vs HC,
# iRBD vs HC, PD vs iRBD) on the combined 90-sample cohort.
#
# PROVENANCE: RECONSTRUCTED driver — DIFFERENT ANALYSIS FRAME from the original
# primary DE. The ORIGINAL primary workflow (71 baseline samples, full
# 59,892-gene universe, ~ source_dataset + group, results(alpha = 0.05), apeglm)
# is RESTORED in deseq2_original_71baseline.R and reproduces the archived
# 01_de/ tables EXACTLY (198 / 18 / 90 FDR genes; see
# verification/verify_de_original.R and verification/verify_de_original.log).
# THIS script implements the LATER 74-participant cross-sectional analysis
# frame (40 development samples + 34 iRBD index samples; gene prefiltering;
# default independent-filtering alpha) that supports the final n=34 iRBD
# cross-sectional tables — it is NOT the origin of the archived 01_de/ tables
# and must not be cited as such.

suppressPackageStartupMessages(library(DESeq2))

args <- commandArgs(trailingOnly = TRUE)
data_dir  <- Sys.getenv("RBD_DATA_DIR", "data/original")
out_dir   <- Sys.getenv("RBD_OUT_DIR", "outputs")
counts_fp <- if (length(args) >= 1) args[1] else file.path(data_dir, "counts_combined_raw.csv")
meta_fp   <- if (length(args) >= 2) args[2] else file.path(data_dir, "metadata_combined_clean.csv")

cts <- read.csv(counts_fp, row.names = 1, check.names = FALSE)
meta <- read.csv(meta_fp, row.names = 1, check.names = FALSE)
stopifnot(all(colnames(cts) %in% rownames(meta)))

meta <- meta[colnames(cts), ]

# Published design: PD-HC contrast on the 40-sample development cohort;
# iRBD-HC contrast on the 34 INDEX samples (each iRBD participant's first
# available valid sample). The DESeq2 model is fitted on the 74-sample set
# (dev + index) with design ~ source_dataset + group, HC reference.
cs_fp <- Sys.getenv("RBD_INDEX_TABLE", "")
if (nzchar(cs_fp) && file.exists(cs_fp)) {
  cs <- read.csv(cs_fp, row.names = 1)
  if (!all(rownames(cs) %in% colnames(cts)))
    stop("RBD_INDEX_TABLE contains sample ids absent from the count matrix")
  idx34 <- rownames(cs)
} else if (Sys.getenv("RBD_MODE", "demo") == "full") {
  stop("full mode requires the curated analytical T0 table via RBD_INDEX_TABLE ",
       "(cross_sectional_n34.csv, controlled access); raw timepoint flags must ",
       "not be used to derive the 34 index samples")
} else {
  # reconstructed index rule: one sample per iRBD participant, baseline preferred
  idx34 <- c()
  for (pid in unique(meta$patient_id[meta$group == "RBD"])) {
    s <- rownames(meta[meta$patient_id == pid, ])
    base <- intersect(s, rownames(meta)[meta[s, "timepoint"] == "baseline"])
    idx34 <- c(idx34, if (length(base)) base[1] else s[1])
  }
}
keep <- c(rownames(meta)[meta$group %in% c("HC", "PD")], idx34)
cat(sprintf("design samples: %d (40 dev + %d iRBD index)\n", length(keep), length(idx34)))
meta <- meta[keep, ]
cts <- cts[, keep]

meta$group <- relevel(factor(meta$group), ref = "HC")
meta$source_dataset <- factor(meta$source_dataset)

dds <- DESeqDataSetFromMatrix(round(as.matrix(cts)), meta, design = ~ source_dataset + group)
dds <- DESeq(dds)

res_for <- function(coef_or_contrast, tag) {
  is_coef <- length(coef_or_contrast) == 1
  r <- as.data.frame(if (is_coef) results(dds, name = coef_or_contrast)
                     else results(dds, contrast = coef_or_contrast))
  r$gene_id <- rownames(r)
  # DESeq2 normal-type shrink (no extra dependencies)
  rs <- as.data.frame(if (is_coef) lfcShrink(dds, coef = coef_or_contrast, type = "normal")
                      else lfcShrink(dds, contrast = coef_or_contrast, type = "normal"))
  rs$gene_id <- rownames(rs)
  out <- data.frame(gene_id = r$gene_id,
                    baseMean = r$baseMean,
                    log2FC = r$log2FoldChange,
                    lfcSE = r$lfcSE,
                    log2FC_shrunk = rs$log2FoldChange[match(r$gene_id, rs$gene_id)],
                    stat = r$stat,
                    pvalue = r$pvalue,
                    padj = r$padj)
  out <- out[order(out$pvalue, na.last = TRUE), ]
  write.csv(out, file.path(out_dir, "de", paste0(tag, "_DESeq2_full.csv")), row.names = FALSE, quote = TRUE)
  sig <- subset(out, !is.na(padj) & padj < 0.05)
  write.csv(sig, file.path(out_dir, "de", paste0(tag, "_FDR_genes.csv")), row.names = FALSE, quote = TRUE)
  cat(sprintf("%s: %d genes tested, %d padj<0.05\n", tag, sum(!is.na(out$padj)), nrow(sig)))
  out
}

dir.create(file.path(out_dir, "de"), recursive = TRUE, showWarnings = FALSE)
r1 <- res_for("group_PD_vs_HC",  "PD_vs_HC")
r2 <- res_for("group_RBD_vs_HC", "RBD_vs_HC")
r3 <- res_for(c("group", "PD", "RBD"), "PD_vs_RBD")

# VST matrix used downstream (label-blind transformation, all 90 samples)
vsd <- varianceStabilizingTransformation(dds, blind = TRUE)
write.csv(as.data.frame(assay(vsd)), file.path(out_dir, "de", "vst_baseline_90samples.csv"), quote = TRUE)

# expected archived reference counts: PD vs HC 198 TOTAL (174 up / 24 down;
# 176 protein-coding); n34 primary iRBD vs HC 111 TOTAL (23 up / 88 down; 30
# protein-coding); the age/sex-adjusted model is a separate SENSITIVITY
# (deseq2_n34_agesex.R); see verification_manifest.tsv
saveRDS(dds, file.path(out_dir, "de", "dds_primary.rds"))
