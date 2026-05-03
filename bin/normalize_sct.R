#!/usr/bin/env Rscript
#per-sample SCTransform, trim scale.data, merge trimmed objects, ScaleData + PCA
#splitting heavy steps minimises peak RAM inside Docker

suppressPackageStartupMessages({
    library(Seurat)
    library(optparse)
})

opt_list <- list(
    make_option("--outdir", type = "character", default = ".")
)
opt <- parse_args(OptionParser(option_list = opt_list))
outdir <- opt$outdir

rds_files <- list.files(pattern = "\\.rds$", full.names = TRUE)
if (length(rds_files) < 1) stop("no rds files found in working directory")
cat(sprintf("#found %d rds files\n", length(rds_files)))

#pass 1: SCTransform per sample, strip scale.data, write trimmed rds
sct_files  <- character(length(rds_files))
sample_ids <- character(length(rds_files))

for (i in seq_along(rds_files)) {
    obj <- readRDS(rds_files[i])
    sid <- unique(obj$sample_id)[1]
    sample_ids[i] <- sid
    cat(sprintf("#SCTransform %s (%d cells)\n", sid, ncol(obj)))

    obj <- SCTransform(obj,
                       vst.flavor      = "v1",
                       vars.to.regress = "percent.mt",
                       verbose         = FALSE)

    #strip dense scale.data to keep merge RAM-safe; rebuild after merge
    obj[["SCT"]]@scale.data <- matrix(nrow = 0, ncol = 0)

    sct_file <- paste0(sid, "_sct_trim.rds")
    saveRDS(obj, sct_file)
    sct_files[i] <- sct_file
    rm(obj)
    invisible(gc())
}

cat(sprintf("#all SCTransforms done: %s\n", paste(sample_ids, collapse = ", ")))

#pass 2: load trimmed objects, select features, merge
obj_list <- lapply(sct_files, readRDS)
names(obj_list) <- sample_ids

#shared variable features across samples
var_features <- SelectIntegrationFeatures(object.list = obj_list, nfeatures = 3000)
cat(sprintf("#variable features selected: %d\n", length(var_features)))

merged <- merge(obj_list[[1]],
                y            = obj_list[-1],
                add.cell.ids = sample_ids,
                merge.data   = TRUE)

rm(obj_list)
invisible(gc())
cat(sprintf("#merged: %d cells %d genes\n", ncol(merged), nrow(merged)))

#rebuild scale.data on merged object for variable features only
VariableFeatures(merged) <- var_features
merged <- ScaleData(merged, assay = "SCT", features = var_features, verbose = FALSE)

#PCA
merged <- RunPCA(merged, npcs = 30, assay = "SCT", verbose = FALSE)

saveRDS(merged, file.path(outdir, "merged_normalized.rds"))

write.table(
    data.frame(n_cells   = ncol(merged),
               n_genes   = nrow(merged),
               n_samples = length(sample_ids),
               samples   = paste(sample_ids, collapse = ";"),
               stage     = "normalize"),
    file.path(outdir, "normalize_summary.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE
)

cat(sprintf("#normalize done: %d cells %d samples\n",
            ncol(merged), length(sample_ids)))
