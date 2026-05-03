#!/usr/bin/env Rscript
#read 10x filtered mtx dir or h5; tag with sample_id and modality

suppressPackageStartupMessages({
    library(Seurat)
    library(Matrix)
    library(optparse)
})

opt_list <- list(
    make_option("--sample_id", type = "character"),
    make_option("--modality",  type = "character"),
    make_option("--path",      type = "character"),
    make_option("--raw_path",  type = "character", default = ""),
    make_option("--outdir",    type = "character", default = ".")
)
opt <- parse_args(OptionParser(option_list = opt_list))

sample_id <- opt$sample_id
modality  <- opt$modality
path      <- opt$path
outdir    <- opt$outdir

if (file.info(path)$isdir) {
    counts <- Read10X(data.dir = path)
} else {
    counts <- Read10X_h5(path)
}

#multi-modal h5 returns list; take gene expression
if (is.list(counts)) {
    counts <- counts[["Gene Expression"]]
}

obj <- CreateSeuratObject(counts   = counts,
                          project  = sample_id,
                          min.cells = 0,
                          min.features = 0)
obj$sample_id <- sample_id
obj$modality  <- modality

out_rds <- file.path(outdir, paste0(sample_id, "_loaded.rds"))
saveRDS(obj, out_rds)

write.table(
    data.frame(sample_id = sample_id,
               modality  = modality,
               n_cells   = ncol(obj),
               n_genes   = nrow(obj),
               stage     = "load"),
    file.path(outdir, paste0(sample_id, "_load_qc.tsv")),
    sep = "\t", quote = FALSE, row.names = FALSE
)

cat(sprintf("#loaded %s (%s): %d cells %d genes\n",
            sample_id, modality, ncol(obj), nrow(obj)))
