#!/usr/bin/env Rscript
#SoupX ambient correction for sc; passthrough for sn or missing raw_path

suppressPackageStartupMessages({
    library(Seurat)
    library(optparse)
})

opt_list <- list(
    make_option("--sample_id", type = "character"),
    make_option("--modality",  type = "character"),
    make_option("--input",     type = "character"),
    make_option("--raw_path",  type = "character", default = ""),
    make_option("--outdir",    type = "character", default = ".")
)
opt <- parse_args(OptionParser(option_list = opt_list))

sample_id <- opt$sample_id
modality  <- opt$modality
raw_path  <- opt$raw_path
outdir    <- opt$outdir

obj <- readRDS(opt$input)

skip_soup <- identical(modality, "sn") ||
             !nzchar(raw_path) ||
             !file.exists(raw_path)

if (skip_soup) {
    cat(sprintf("#skipping SoupX for %s (modality=%s)\n", sample_id, modality))
    saveRDS(obj, file.path(outdir, paste0(sample_id, "_soupx.rds")))

    write.table(
        data.frame(sample_id    = sample_id,
                   modality     = modality,
                   cells_before = ncol(obj),
                   cells_after  = ncol(obj),
                   soup_rho     = NA,
                   stage        = "soupx"),
        file.path(outdir, paste0(sample_id, "_soupx_qc.tsv")),
        sep = "\t", quote = FALSE, row.names = FALSE
    )
    quit(save = "no", status = 0)
}

#SoupX path for sc with raw_path available
suppressPackageStartupMessages(library(SoupX))
cat(sprintf("#running SoupX for %s\n", sample_id))

cells_before <- ncol(obj)

#load raw/unfiltered counts
if (file.info(raw_path)$isdir) {
    raw_counts <- Read10X(data.dir = raw_path)
} else {
    raw_counts <- Read10X_h5(raw_path)
}
if (is.list(raw_counts)) raw_counts <- raw_counts[["Gene Expression"]]

filtered_counts <- GetAssayData(obj, layer = "counts")

sc <- SoupChannel(tod = raw_counts, toc = filtered_counts)

#quick clustering for soup estimation
obj_tmp <- NormalizeData(obj, verbose = FALSE)
obj_tmp <- FindVariableFeatures(obj_tmp, nfeatures = 2000, verbose = FALSE)
obj_tmp <- ScaleData(obj_tmp, verbose = FALSE)
obj_tmp <- RunPCA(obj_tmp, npcs = 20, verbose = FALSE)
obj_tmp <- FindNeighbors(obj_tmp, dims = 1:20, verbose = FALSE)
obj_tmp <- FindClusters(obj_tmp, resolution = 0.5, verbose = FALSE)

sc <- setClusters(sc, setNames(as.character(obj_tmp$seurat_clusters),
                               colnames(obj_tmp)))
sc <- autoEstCont(sc, verbose = FALSE)
corrected <- adjustCounts(sc, roundToInt = TRUE)

#rebuild seurat with corrected counts
obj <- CreateSeuratObject(counts  = corrected,
                          project = sample_id,
                          min.cells = 0,
                          min.features = 0)
obj$sample_id <- sample_id
obj$modality  <- modality

saveRDS(obj, file.path(outdir, paste0(sample_id, "_soupx.rds")))

write.table(
    data.frame(sample_id    = sample_id,
               modality     = modality,
               cells_before = cells_before,
               cells_after  = ncol(obj),
               soup_rho     = sc$fit$rhoEst,
               stage        = "soupx"),
    file.path(outdir, paste0(sample_id, "_soupx_qc.tsv")),
    sep = "\t", quote = FALSE, row.names = FALSE
)

cat(sprintf("#soupx done %s: rho=%.3f\n", sample_id, sc$fit$rhoEst))
