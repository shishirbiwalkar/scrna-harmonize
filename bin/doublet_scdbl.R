#!/usr/bin/env Rscript
#scDblFinder doublet detection per sample; remove doublets

suppressPackageStartupMessages({
    library(Seurat)
    library(scDblFinder)
    library(SingleCellExperiment)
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

#convert to SCE and run scDblFinder
sce <- as.SingleCellExperiment(obj)
set.seed(42)
sce <- scDblFinder(sce, verbose = FALSE)

#transfer scores back
obj$dbl_score <- sce$scDblFinder.score
obj$dbl_class <- as.character(sce$scDblFinder.class)

#keep singlets only
obj <- subset(obj, cells = colnames(obj)[obj$dbl_class %in% "singlet"])
cells_after <- ncol(obj)

saveRDS(obj, file.path(outdir, paste0(sample_id, "_nodbl.rds")))

write.table(
    data.frame(sample_id    = sample_id,
               modality     = modality,
               cells_before = cells_before,
               cells_after  = cells_after,
               n_doublets   = cells_before - cells_after,
               pct_doublets = round((1 - cells_after / cells_before) * 100, 2),
               stage        = "doublet"),
    file.path(outdir, paste0(sample_id, "_doublet_qc.tsv")),
    sep = "\t", quote = FALSE, row.names = FALSE
)

cat(sprintf("#doublets %s: %d removed, %d remain\n",
            sample_id, cells_before - cells_after, cells_after))
