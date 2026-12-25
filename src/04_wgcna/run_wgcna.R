#!/usr/bin/env Rscript
# run_wgcna.R — WGCNA modules on the development cohort and module preservation
# HC -> PD, with module-trait correlation against the PD molecular-state axis.
#
# PROVENANCE: RECONSTRUCTED driver (original wgcna/ scripts not archived; the
# exported module eigengene tables and preservation statistics ARE archived).
# Parameters follow the archived methods record: signed networks on the
# development (HC+PD) VST samples, soft-thresholding by scale-free topology,
# module-trait Spearman for diagnosis; preservation Zsummary for HC vs PD.
#
# Archived reference anchors (verification_manifest.tsv):
#   MEpink  rho = 0.726  p = 1.16e-7  (axis association)
#   MEbrown rho = 0.636
#   preservation Zsummary: pink 17.48, brown 33.28 (HC vs PD)

suppressPackageStartupMessages(library(WGCNA))
options(stringsAsFactors = FALSE)
allowWGCNAThreads(nThreads = 4)

data_dir <- Sys.getenv("RBD_DATA_DIR", "data/original")
out_dir  <- Sys.getenv("RBD_OUT_DIR", "outputs")

vst_fp <- file.path(out_dir, "de", "vst_baseline_90samples.csv")
if (!file.exists(vst_fp)) stop("run deseq2_primary.R first (needs VST matrix)")
vst <- read.csv(vst_fp, row.names = 1, check.names = FALSE)
meta <- read.csv(file.path(data_dir, "metadata_combined_clean.csv"), row.names = 1, check.names = FALSE)

dev <- intersect(rownames(meta)[meta$group %in% c("HC", "PD")], colnames(vst))
datExpr <- t(vst[, dev])                      # samples x genes
group <- factor(meta[dev, "group"], levels = c("HC", "PD"))

# variable-gene preselection (documented: top 5,000 by variance)
v <- apply(datExpr, 2, var)
datExpr <- datExpr[, order(-v)[seq_len(min(5000, sum(v > 0)))]]

# soft threshold
powers <- c(1:10, seq(12, 20, 2))
sft <- pickSoftThreshold(datExpr, powerVector = powers, verbose = 0)
ok <- which(sft$fitIndices$sft.R.sq > 0.8)
softPower <- if (length(ok)) powers[min(ok)] else 6
cat(sprintf("softPower = %d\n", softPower))

net <- blockwiseModules(datExpr, power = softPower, TOMType = "signed",
                        networkType = "signed", minModuleSize = 30,
                        deepSplit = 2, pamRespectsDendro = FALSE,
                        numericLabels = TRUE, verbose = 0)
MEs <- orderMEs(moduleEigengenes(datExpr, net$colors)$eigengenes)

dir.create(file.path(out_dir, "wgcna"), recursive = TRUE, showWarnings = FALSE)
write.csv(MEs, file.path(out_dir, "wgcna", "module_eigengenes_dev.csv"), quote = TRUE)

# module-trait correlation (diagnosis) + association with archived axis positions
axis_fp <- file.path(out_dir, "axis", "primary_axis_oof_median.csv")
me_cor <- data.frame()
for (m in colnames(MEs)) {
  ct <- cor.test(MEs[, m], as.numeric(group), method = "spearman")
  row <- data.frame(module = m, rho_diagnosis = ct$estimate, p_diagnosis = ct$p.value)
  if (file.exists(axis_fp)) {
    ax <- read.csv(axis_fp, row.names = 1, check.names = FALSE)
    common <- intersect(rownames(ax), dev)
    if (length(common) > 10) {
      ca <- cor.test(MEs[common, m], ax[common, 1], method = "spearman")
      row$rho_axis <- ca$estimate; row$p_axis <- ca$p.value
    }
  }
  me_cor <- rbind(me_cor, row)
}
write.csv(me_cor, file.path(out_dir, "wgcna", "module_trait_correlation.csv"), row.names = FALSE)

# preservation HC -> PD (modulePreservation on the two groups)
multiExpr <- list(HC = list(data = datExpr[group == "HC", , drop = FALSE]),
                  PD = list(data = datExpr[group == "PD", , drop = FALSE]))
# goodSamplesGenes per set (required by modulePreservation); keep the gene
# intersection so both sets share the same gene space
gs <- lapply(names(multiExpr), function(s) {
  g <- goodSamplesGenes(multiExpr[[s]]$data, verbose = 0)
  list(data = multiExpr[[s]]$data[g$goodSamples, g$goodGenes, drop = FALSE])
})
names(gs) <- names(multiExpr)
common_genes <- intersect(colnames(gs$HC$data), colnames(gs$PD$data))
common_samples <- function(s) intersect(rownames(gs[[s]]$data), rownames(multiExpr[[s]]$data))
multiExpr <- lapply(names(gs), function(s) {
  list(data = gs[[s]]$data[rownames(gs[[s]]$data), common_genes, drop = FALSE])
})
names(multiExpr) <- names(gs)
multiColor <- lapply(names(multiExpr), function(s) {
  g <- colnames(multiExpr[[s]]$data)
  net$colors[match(g, names(net$colors))]
})
names(multiColor) <- names(multiExpr)
stopifnot(!any(is.na(unlist(multiColor))))
mp <- modulePreservation(multiExpr, multiColor = multiColor, verbose = 0)
saveRDS(mp, file.path(out_dir, "wgcna", "mp_object.rds"))
ztab <- NULL
try({ztab <- mp$Z$inWords}, silent = TRUE)
if (is.null(ztab)) {
  nm <- names(mp)[1]
  z1 <- mp[[nm]]
  if (!is.null(z1$Z$inWords)) ztab <- z1$Z$inWords
  else if (!is.null(z1$inWords)) ztab <- z1$inWords
  else if (is.data.frame(z1)) ztab <- z1
}
if (!is.null(ztab)) {
  zsum <- ztab[, intersect(c("moduleLabel", "Zsummary.pres"), colnames(ztab)), drop = FALSE]
  write.csv(zsum, file.path(out_dir, "wgcna", "preservation_zsummary.csv"), row.names = FALSE)
} else {
  write.csv(data.frame(moduleLabel = character(0), Zsummary.pres = numeric(0)),
            file.path(out_dir, "wgcna", "preservation_zsummary.csv"), row.names = FALSE)
  cat("WARN: Zsummary structure not recognised; mp names:", paste(names(mp), collapse=","), "\n")
}
cat("WGCNA done. Reference anchors: MEpink rho 0.726 (p 1.16e-7); Z pink 17.48 / brown 33.28\n")
