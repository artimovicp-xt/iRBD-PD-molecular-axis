# Sensitivity analysis: DESeq2 at n=34 index samples with age+sex covariates
# Archived paths refer to the controlled study environment. Adapt locally before use.
# Design ~ source_dataset + group + age + sex (HC reference), contrast RBD vs HC.
suppressPackageStartupMessages({library(DESeq2)})

UP <- '/mnt/user-uploads'
OUT <- '/workspace/recompute'

meta <- read.csv(file.path(UP, 'metadata_combined_clean.csv'), stringsAsFactors = FALSE)
cs <- read.csv('/mnt/results/q1_paper/08_clinical_update/tables/cross_sectional_n34.csv',
               row.names = 1, check.names = FALSE)
index34 <- rownames(cs)
need <- unique(c(index34, meta$sample_id[meta$group %in% c('HC', 'PD')]))

chunks <- list()
con <- file(path.expand(file.path(UP, 'counts_combined_raw.csv')), 'r')
header <- strsplit(readLines(con, n = 1), ',')[[1]]
header[1] <- 'gene_id'
keep_idx <- which(header %in% need)
repeat({
  lines <- readLines(con, n = 2000L)
  if (!length(lines)) break
  txt <- textConnection(paste0(lines, collapse = '\n'))
  mat <- read.csv(txt, header = FALSE, row.names = 1, check.names = FALSE)
  close(txt)
  colnames(mat) <- header[-1]
  chunks[[length(chunks) + 1]] <- mat[, header[keep_idx], drop = FALSE]
})
close(con)
counts <- do.call(rbind, chunks)
rm(chunks); gc()
rownames(counts) <- sub('\\..*$', '', rownames(counts))
counts <- counts[!duplicated(rownames(counts)), ]

m74 <- meta[match(need, meta$sample_id), ]
rownames(m74) <- m74$sample_id
m74 <- m74[need, ]
m74$group <- factor(m74$group, levels = c('HC', 'RBD', 'PD'))
m74$source_dataset <- factor(m74$source_dataset)
m74$sex <- factor(m74$sex)
stopifnot(!any(is.na(m74$age)), !any(is.na(m74$sex)))
counts <- as.matrix(counts[, rownames(m74)])
mode(counts) <- 'integer'

dds <- DESeqDataSetFromMatrix(counts, m74, design = ~ source_dataset + group + age + sex)
dds <- DESeq(dds)
res <- results(dds, contrast = c('group', 'RBD', 'HC'), alpha = 0.05)
res.df <- as.data.frame(res)
res.df$gene_id <- rownames(res.df)
write.csv(res.df, file.path(OUT, 'RBD_vs_HC_DESeq2_full_n34_agesex.csv'), row.names = FALSE)

sig <- res.df[which(!is.na(res.df$padj) & res.df$padj < 0.05), ]
cat('FDR<0.05 total:', nrow(sig), '\n')

ann <- read.csv('/mnt/shared-workspace/shared/panel_v2/full_gene_annotation.csv', stringsAsFactors = FALSE)
ann <- ann[!duplicated(ann$ensembl), ]
sig$symbol <- ann$symbol[match(sub('\\..*$', '', sig$gene_id), ann$ensembl)]
sig$biotype <- ann$biotype[match(sub('\\..*$', '', sig$gene_id), ann$ensembl)]
pc <- sig[which(!is.na(sig$biotype) & sig$biotype == 'protein_coding'), ]
cat('protein-coding FDR<0.05:', nrow(pc), '\n')
print(pc[order(pc$padj), c('gene_id', 'symbol', 'baseMean', 'log2FoldChange', 'padj')])
write.csv(sig[order(sig$padj), ], file.path(OUT, 'RBD_vs_HC_FDR_genes_n34_agesex.csv'), row.names = FALSE)
