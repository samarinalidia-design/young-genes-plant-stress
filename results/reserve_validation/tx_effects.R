#!/usr/bin/env Rscript
# tximport check, one contrast: salmon quant.sf files -> tximport (gene counts with average-transcript-length
# offsets) -> DESeqDataSetFromTximport -> DESeq2 Wald test (independent filtering disabled), output in the format of
# effects_from_counts.R plus the raw counts needed for the eligibility rules.
# Usage: Rscript tx_effects.R samples.tsv tx2gene.tsv contrast.json out.tsv
#   samples.tsv: sample_id, condition (control/treated), quant (path to quant.sf)
#   tx2gene.tsv: transcript_id, gene_id (gene ids already mapped to the feature-table universe)
suppressPackageStartupMessages({library(DESeq2); library(tximport); library(jsonlite)})
a <- commandArgs(trailingOnly = TRUE)
meta <- read.delim(a[1], colClasses = "character")
t2g <- read.delim(a[2], header = FALSE, col.names = c("tx", "gene"), colClasses = "character")
spec <- fromJSON(a[3])
files <- setNames(meta$quant, meta$sample_id)
txi <- tximport(files, type = "salmon", tx2gene = t2g, countsFromAbundance = "no")
meta$condition <- relevel(factor(meta$condition), "control")
rownames(meta) <- meta$sample_id
dds <- DESeqDataSetFromTximport(txi, meta, ~condition)
dds <- DESeq(dds, quiet = TRUE)
res <- results(dds, contrast = c("condition", "treated", "control"), independentFiltering = FALSE)
raw <- round(txi$counts)
norm <- counts(dds, normalized = TRUE)
out <- data.frame(gene_id = rownames(dds), contrast_id = spec$contrast_id,
                  control_mean = rowMeans(norm[, meta$condition == "control", drop = FALSE]),
                  log2fc = res$log2FoldChange, lfc_se = res$lfcSE, pvalue = res$pvalue,
                  n_ctrl_ge10 = rowSums(raw[, meta$condition == "control", drop = FALSE] >= 10),
                  n_all_ge10 = rowSums(raw >= 10), stringsAsFactors = FALSE)
write.table(out, a[4], sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
writeLines(capture.output(sessionInfo()), paste0(a[4], ".sessionInfo.txt"))
