#!/usr/bin/env Rscript
#Seurat v5 -> h5ad: write intermediates from R, assemble with Python anndata
#bypasses sceasy which uses deprecated slot= API incompatible with SeuratObject 5

suppressPackageStartupMessages({
    library(Seurat)
    library(Matrix)
    library(optparse)
})

opt_list <- list(
    make_option("--input",   type = "character"),
    make_option("--outfile", type = "character", default = "kidney_harmonized.h5ad"),
    make_option("--outdir",  type = "character", default = ".")
)
opt <- parse_args(OptionParser(option_list = opt_list))

outdir  <- opt$outdir
outfile <- file.path(outdir, opt$outfile)
tmpdir  <- file.path(outdir, "h5ad_tmp")
dir.create(tmpdir, showWarnings = FALSE)

obj <- readRDS(opt$input)
cat(sprintf("#exporting %d cells to %s\n", ncol(obj), outfile))

DefaultAssay(obj) <- "SCT"

#write sparse counts (genes x cells) as matrix market, Python reads transposed
cat("#writing counts\n")
counts <- GetAssayData(obj, assay = "SCT", layer = "counts")
writeMM(counts, file.path(tmpdir, "counts.mtx"))

cat("#writing data\n")
data_mat <- GetAssayData(obj, assay = "SCT", layer = "data")
writeMM(data_mat, file.path(tmpdir, "data.mtx"))

#barcodes and features
writeLines(colnames(obj),  file.path(tmpdir, "barcodes.txt"))
writeLines(rownames(obj),  file.path(tmpdir, "features.txt"))

#cell metadata
write.csv(obj@meta.data, file.path(tmpdir, "obs.csv"))

#embeddings
for (red in c("pca", "harmony", "umap")) {
    if (red %in% names(obj@reductions)) {
        write.csv(Embeddings(obj, red),
                  file.path(tmpdir, paste0(red, ".csv")))
        cat(sprintf("#wrote %s embedding\n", red))
    }
}

#write python assembly script and run it
py_script <- sprintf('
import scipy.io, anndata, pandas as pd, numpy as np, os

tmpdir = "%s"
outfile = "%s"

def load_emb(name):
    p = os.path.join(tmpdir, name + ".csv")
    if os.path.exists(p):
        return pd.read_csv(p, index_col=0).values
    return None

barcodes = [s.strip() for s in open(os.path.join(tmpdir, "barcodes.txt")).readlines()]
features = [s.strip() for s in open(os.path.join(tmpdir, "features.txt")).readlines()]

counts = scipy.io.mmread(os.path.join(tmpdir, "counts.mtx")).T.tocsr()
data   = scipy.io.mmread(os.path.join(tmpdir, "data.mtx")).T.tocsr()

obs = pd.read_csv(os.path.join(tmpdir, "obs.csv"), index_col=0)
#pandas 2.x uses StringArray by default; anndata 0.10 cannot write it
#convert index and all string columns to plain object dtype
obs.index = pd.Index(obs.index.tolist(), dtype=object)
for col in obs.columns:
    if hasattr(obs[col], "dtype") and isinstance(obs[col].dtype, pd.StringDtype):
        obs[col] = obs[col].astype(object)
var = pd.DataFrame(index=pd.Index(features, dtype=object))

adata = anndata.AnnData(X=data, obs=obs, var=var)
adata.layers["counts"] = counts

for name, key in [("pca","X_pca"),("harmony","X_harmony"),("umap","X_umap")]:
    emb = load_emb(name)
    if emb is not None:
        adata.obsm[key] = emb

adata.write_h5ad(outfile)
print("exported:", adata)
', tmpdir, outfile)

py_file <- file.path(tmpdir, "build_h5ad.py")
writeLines(py_script, py_file)

cat("#running python assembly\n")
ret <- system(paste("python3", py_file))
if (ret != 0) stop("python3 h5ad assembly failed")

cat(sprintf("#done: %s\n", outfile))
