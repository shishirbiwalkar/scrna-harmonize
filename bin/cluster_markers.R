#!/usr/bin/env Rscript
#Leiden clustering (algorithm=4); fallback louvain (algorithm=1)
#FindAllMarkers via presto backend

suppressPackageStartupMessages({
    library(Seurat)
    library(presto)
    library(optparse)
})

opt_list <- list(
    make_option("--input",      type = "character"),
    make_option("--resolution", type = "double",    default = 0.5),
    make_option("--outdir",     type = "character", default = ".")
)
opt <- parse_args(OptionParser(option_list = opt_list))

obj <- readRDS(opt$input)
res    <- opt$resolution
outdir <- opt$outdir

cat(sprintf("#clustering res=%g\n", res))

#Leiden needs leidenbase; if unavailable fall back to Louvain
alg_used <- 4L
tryCatch({
    obj <- FindClusters(obj,
                        resolution = res,
                        algorithm  = 4L,
                        verbose    = FALSE)
    cat("#leiden ok\n")
}, error = function(e) {
    cat(sprintf("#leiden failed (%s) -> louvain\n", conditionMessage(e)))
    obj    <<- FindClusters(obj, resolution = res, algorithm = 1L, verbose = FALSE)
    alg_used <<- 1L
})

n_clust <- length(levels(obj$seurat_clusters))
cat(sprintf("#%d clusters (algorithm %d)\n", n_clust, alg_used))

Idents(obj) <- "seurat_clusters"

#JoinLayers only needed for Assay5 (RNA); SCTAssay is already single-layer
if (inherits(obj[[DefaultAssay(obj)]], "Assay5")) {
    obj <- JoinLayers(obj)
}

cat("#finding markers (presto wilcox)\n")
markers <- FindAllMarkers(obj,
                          only.pos         = TRUE,
                          min.pct          = 0.25,
                          logfc.threshold  = 0.25,
                          test.use         = "wilcox",
                          verbose          = FALSE)

saveRDS(obj, file.path(outdir, "clustered.rds"))

write.table(markers,
            file.path(outdir, "cluster_markers.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

write.table(
    data.frame(n_cells    = ncol(obj),
               n_clusters = n_clust,
               resolution = res,
               algorithm  = alg_used,
               n_markers  = nrow(markers),
               stage      = "cluster"),
    file.path(outdir, "cluster_summary.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE
)

cat(sprintf("#done: %d clusters %d marker rows\n", n_clust, nrow(markers)))
