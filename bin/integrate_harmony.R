#!/usr/bin/env Rscript
#Harmony batch correction on PCA; batch vars sample_id + modality, theta 1.5 2.5
#then UMAP and FindNeighbors on harmony embedding

suppressPackageStartupMessages({
    library(Seurat)
    library(harmony)
    library(optparse)
})

opt_list <- list(
    make_option("--input",  type = "character"),
    make_option("--outdir", type = "character", default = ".")
)
opt <- parse_args(OptionParser(option_list = opt_list))
outdir <- opt$outdir

obj <- readRDS(opt$input)
cat(sprintf("#running harmony on %d cells\n", ncol(obj)))

obj <- RunHarmony(obj,
                  group.by.vars  = c("sample_id", "modality"),
                  theta          = c(1.5, 2.5),
                  reduction      = "pca",
                  reduction.save = "harmony",
                  verbose        = FALSE)

obj <- RunUMAP(obj,
               reduction = "harmony",
               dims      = 1:30,
               verbose   = FALSE)

obj <- FindNeighbors(obj,
                     reduction = "harmony",
                     dims      = 1:30,
                     verbose   = FALSE)

saveRDS(obj, file.path(outdir, "integrated_harmony.rds"))

write.table(
    data.frame(n_cells   = ncol(obj),
               batch_vars = "sample_id,modality",
               theta      = "1.5,2.5",
               n_pcs      = 30,
               stage      = "harmony"),
    file.path(outdir, "harmony_summary.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE
)

cat(sprintf("#harmony done: %d cells\n", ncol(obj)))
