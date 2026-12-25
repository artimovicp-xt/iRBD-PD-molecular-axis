#!/usr/bin/env Rscript
# verify_wgcna_module_axis.R — archived-object verification of the manuscript
# module-axis associations from archived eigengenes.
#
# Mode: recalculation of reported statistics from archived objects
# (module eigengenes + primary molecular-state axis scores). This does not
# reproduce the network topology or module membership (the original ws4_wgcna.R
# and fitted network RDS objects were not archived); it verifies the reported
# module-axis numbers conditional on the archived modules.
#
# Reference results: all 11 modules reproduce with
# max |delta rho| = 2.2e-16 and matching nominal p-values. The archived
# integration table uses the PRIMARY axis (not the consensus axis).
#
# Usage: Rscript verify_wgcna_module_axis.R <eigengenes.csv> <primary_axis.csv> <integration.csv>

args <- commandArgs(trailingOnly = TRUE)
eig_csv <- if (length(args) >= 1) args[1] else "/mnt/results/q1_paper/04_wgcna/wgcna_eigengenes.csv"
axis_csv <- if (length(args) >= 2) args[2] else "/mnt/results/outputs/pd_molecular_axis/scores/primary_axis.csv"
integ_csv <- if (length(args) >= 3) args[3] else "/mnt/results/outputs/pd_molecular_axis/pathways/wgcna_axis_integration.csv"

suppressPackageStartupMessages(library(stats))

eig <- read.csv(eig_csv, check.names = FALSE)
ax  <- read.csv(axis_csv)
integ <- read.csv(integ_csv)

# axis file: subject-level axis_position for the 40 development samples
stopifnot(all(c("subject", "axis_position") %in% names(ax)))
ax <- ax[!duplicated(ax$subject), ]

# eigengenes: sample ids in the first (unnamed) column, module columns named ME*
ids <- as.character(eig[[1]])
me_cols <- grep("^ME", names(eig), value = TRUE)
eig <- eig[, me_cols, drop = FALSE]
keep <- ids %in% ax$subject
eig40 <- eig[keep, , drop = FALSE]
rownames(eig40) <- ids[keep]
ax_i <- ax[match(rownames(eig40), ax$subject), ]
stopifnot(nrow(eig40) == 40)

mod_cols <- grep("^ME", names(eig40), value = TRUE)
res <- data.frame(module = mod_cols, rho = NA_real_, p = NA_real_,
                  rho_arch = NA_real_, p_arch = NA_real_)
integ_key <- if ("module" %in% names(integ)) integ$module else rownames(integ)
get_arch <- function(mod, col) {
  i <- match(mod, integ_key)
  if (is.na(i)) return(NA_real_)
  v <- integ[[col]][i]; suppressWarnings(as.numeric(v))
}
for (k in seq_along(mod_cols)) {
  m <- mod_cols[k]
  rho_arch <- get_arch(m, "spearman_axis"); p_arch <- get_arch(m, "p")
  # integration table may use different column names; try common variants
  if (is.na(rho_arch)) rho_arch <- get_arch(m, "cor"); if (is.na(p_arch)) p_arch <- get_arch(m, "p")
  x <- eig40[[m]]
  ct <- cor.test(x, ax_i$axis_position, method = "spearman", exact = FALSE)
  res$rho[k] <- unname(ct$estimate); res$p[k] <- ct$p.value
  res$rho_arch[k] <- rho_arch; res$p_arch[k] <- p_arch
}
res$drho <- res$rho - res$rho_arch
res$p_log10_diff <- abs(log10(res$p) - log10(res$p_arch))

print(res, digits = 6)
max_drho <- max(abs(res$drho), na.rm = TRUE)
max_dlogp <- max(res$p_log10_diff, na.rm = TRUE)
cat(sprintf("\nmax |delta rho| = %.3g ; max |delta log10(p)| = %.3g\n", max_drho, max_dlogp))

# spot-check the manuscript anchors
pink <- res[res$module == "MEpink", ]; brown <- res[res$module == "MEbrown", ]
cat(sprintf("MEpink  rho=%.4f p=%.3g | MEbrown rho=%.4f p=%.3g\n",
            pink$rho_arch, pink$p_arch, brown$rho_arch, brown$p_arch))

ok <- max_drho < 1e-6 && max_dlogp < 0.01
cat(if (ok) "VERIFY_WGCNA_MODULE_AXIS: PASS (exact recalculation from archived objects)\n"
    else "VERIFY_WGCNA_MODULE_AXIS: FAIL\n")
quit(status = if (ok) 0 else 1)
