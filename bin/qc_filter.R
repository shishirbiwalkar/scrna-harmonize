#!/usr/bin/env Rscript
#QC metrics + modality-specific filtering + gene min-cell filter

suppressPackageStartupMessages({
    library(Seurat)
    library(optparse)
})

opt_list <- list(
    make_option("--sample_id", type = "character"),
    make_option("--modality",  type = "character"),
    make_option("--input",     type = "character"),
    make_option("--outdir",    type = "character", default = ".")
)
opt <- parse_args(OptionParser(option_list = opt_list))

sample_id <- opt$sample_id
modality  <- opt$modality
outdir    <- opt$outdir

obj <- readRDS(opt$input)
cells_before <- ncol(obj)

#compute QC covariates
obj[["percent.mt"]]  <- PercentageFeatureSet(obj, pattern = "^MT-")
obj[["percent.hb"]]  <- PercentageFeatureSet(obj, pattern = "^HB[AB]")
obj[["log10_umi"]]   <- log10(obj$nCount_RNA + 1)

#per-modality cell filters
if (identical(modality, "sc")) {
    cell_keep <- obj$nFeature_RNA >= 200 &
                 obj$nFeature_RNA <= 6000 &
                 obj$percent.mt  <  20 &
                 obj$percent.hb  <  10
} else {
    cell_keep <- obj$nFeature_RNA >= 200 &
                 obj$nFeature_RNA <= 8000 &
                 obj$percent.mt  <  5 &
                 obj$percent.hb  <  10 &
                 obj$log10_umi   >= 2.5
}

obj <- subset(obj, cells = colnames(obj)[cell_keep])

#gene filter: expressed in >= 3 cells
counts_mat  <- GetAssayData(obj, layer = "counts")
gene_keep   <- rowSums(counts_mat > 0) >= 3
obj <- subset(obj, features = rownames(obj)[gene_keep])

cells_after <- ncol(obj)

saveRDS(obj, file.path(outdir, paste0(sample_id, "_qcfiltered.rds")))

write.table(
    data.frame(sample_id   = sample_id,
               modality    = modality,
               cells_before = cells_before,
               cells_after  = cells_after,
               pct_removed  = round((1 - cells_after / cells_before) * 100, 2),
               n_genes      = nrow(obj),
               stage        = "qc"),
    file.path(outdir, paste0(sample_id, "_qc.tsv")),
    sep = "\t", quote = FALSE, row.names = FALSE
)

cat(sprintf("#qc %s: %d -> %d cells (%d genes kept)\n",
            sample_id, cells_before, cells_after, nrow(obj)))
