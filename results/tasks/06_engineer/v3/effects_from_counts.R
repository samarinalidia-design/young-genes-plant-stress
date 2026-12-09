#!/usr/bin/env Rscript
# One matched biological experiment. Complex/paired designs need a validated adapter.
# Usage: Rscript effects_from_counts.R counts.tsv samples.tsv features.tsv contrast.json effects.tsv
#   counts.tsv   raw integer counts, first column gene_id, one column per sample_id
#   samples.tsv  sample_id biological_unit condition batch species tissue genotype time_hours
#   features.tsv the project feature table (all species); the rows of this species are used
#   contrast.json {"control","treatment","contrast_id","study_id","experiment_cluster","taxonomic_family","stress"}
suppressPackageStartupMessages(library(DESeq2))
suppressPackageStartupMessages(library(jsonlite))
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=5) stop("Usage: counts.tsv samples.tsv features.tsv contrast.json effects.tsv")
cts <- read.delim(args[1],row.names=1,check.names=FALSE)
# Identifiers are read as text: a sample called 007 or a numeric gene identifier must not be
# reformatted as a number.
meta <- read.delim(args[2],check.names=FALSE,colClasses="character")
features <- read.delim(args[3],check.names=FALSE,colClasses="character")
spec <- fromJSON(args[4])
required <- c("sample_id","biological_unit","condition","batch","species","tissue","genotype","time_hours")
if(!all(required %in% names(meta))) stop("Incomplete biological sample metadata")
needed <- c("control","treatment","contrast_id","study_id","experiment_cluster","taxonomic_family","stress")
if(!all(needed %in% names(spec))) stop("contrast.json lacks one of: control treatment contrast_id study_id experiment_cluster taxonomic_family stress")
if(anyDuplicated(meta$sample_id) || anyDuplicated(meta$biological_unit)) stop("Collapse verified technical libraries first; repeated biological units require a paired adapter")
if(!setequal(colnames(cts),meta$sample_id)) stop("Count columns do not match biological samples")
if(length(unique(meta$species))!=1 || length(unique(meta$tissue))!=1 ||
   length(unique(meta$genotype))!=1 || length(unique(meta$time_hours))!=1) stop("Reference adapter supports one matched species tissue genotype time stratum")
meta <- meta[match(colnames(cts),meta$sample_id),,drop=FALSE]
rownames(meta) <- meta$sample_id
# features.tsv covers every species of the project; this contrast needs the universe of one.
if(!all(c("species","gene_id") %in% names(features))) stop("features.tsv needs the columns species and gene_id")
features <- features[as.character(features$species)==as.character(meta$species[1]),,drop=FALSE]
if(nrow(features)==0) stop("features.tsv holds no gene of the species named in samples.tsv")
if(!setequal(rownames(cts),as.character(features$gene_id)) || anyDuplicated(rownames(cts))) stop("Full canonical gene universe required; never supply a DEG-only matrix")
cts <- as.matrix(cts)
if(any(!is.finite(cts)) || any(cts<0) || any(cts!=floor(cts))) stop("Raw nonnegative integer counts required")
meta$condition <- relevel(factor(meta$condition),spec$control)
if(!setequal(levels(meta$condition),c(spec$control,spec$treatment))) stop("Use exactly the registered matched comparison")
if(any(table(meta$condition)<3)) stop("Confirmatory reference design requires three independent biological units per condition")
meta$batch <- factor(meta$batch)
design <- if(nlevels(meta$batch)>1) ~ batch + condition else ~ condition
mm <- model.matrix(design,meta)
if(qr(mm)$rank<ncol(mm)) stop("Batch or design is confounded with treatment")
dds <- DESeqDataSetFromMatrix(round(cts),meta,design)
dds <- DESeq(dds,quiet=TRUE)
res <- results(dds,contrast=c("condition",spec$treatment,spec$control),independentFiltering=FALSE)
norm <- counts(dds,normalized=TRUE)
# Eligibility is a fixed count rule that does not look at the test statistic. The adjusted
# probability is Benjamini-Hochberg among eligible genes only, so gene models that cannot be
# tested do not dilute the adjustment of those that can.
eligible <- as.vector(rowSums(cts>=10)>=3 & is.finite(res$log2FoldChange) &
                      is.finite(res$lfcSE) & is.finite(res$pvalue))
padj <- rep(NA_real_,nrow(cts))
padj[eligible] <- p.adjust(res$pvalue[eligible],method="BH")
out <- data.frame(species=meta$species[1],gene_id=rownames(cts),
    contrast_id=spec$contrast_id,study_id=spec$study_id,experiment_cluster=spec$experiment_cluster,
    taxonomic_family=spec$taxonomic_family,stress=spec$stress,
    control_mean=rowMeans(norm[,meta$condition==spec$control,drop=FALSE]),
    log2fc=res$log2FoldChange,lfc_se=res$lfcSE,pvalue=res$pvalue,padj=padj,eligible=as.integer(eligible),
    stringsAsFactors=FALSE)
out <- out[order(out$species,out$contrast_id,out$gene_id),]
write.table(out,args[5],sep="\t",quote=FALSE,row.names=FALSE,na="NA")
writeLines(capture.output(sessionInfo()),paste0(args[5],".sessionInfo.txt"))
write_json(list(spec=spec,design=deparse(design),n_biological_units=nrow(meta),
    control_samples=meta$sample_id[meta$condition==spec$control],
    treatment_samples=meta$sample_id[meta$condition==spec$treatment],
    data_kind="real",independent_filtering=FALSE,
    eligibility_rule="at least 3 samples with >=10 raw counts and finite log2FC, SE and p value",
    padj_scope="Benjamini-Hochberg among eligible genes"),paste0(args[5],".provenance.json"),auto_unbox=TRUE,pretty=TRUE)
