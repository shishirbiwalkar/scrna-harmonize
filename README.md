# scrna-harmonize

A Nextflow pipeline for harmonizing single-cell (scRNA) and single-nucleus (snRNA) RNA-seq data across multiple GEO datasets. Integrates samples from [GSE159115](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE159115) and [GSE171306](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE171306) using Seurat, SoupX, and Harmony, then exports a joint AnnData object for downstream analysis.

## Pipeline overview

```
LOAD_COUNTS → AMBIENT_SOUPX → QC_FILTER → DOUBLET_SCDBL
    → NORMALIZE_SCT → INTEGRATE_HARMONY → CLUSTER_MARKERS → EXPORT_H5AD
```

| Step | Tool | Description |
|------|------|-------------|
| Load counts | Seurat | Read filtered H5 / 10x MEX matrices |
| Ambient RNA | SoupX | Estimate and remove ambient RNA contamination |
| QC filter | Seurat | Filter by nFeature, nCount, and % mitochondrial reads |
| Doublet detection | scDblFinder | Flag and remove doublets |
| Normalization | SCTransform | Variance-stabilizing normalization per sample |
| Integration | Harmony | Batch correction across sample_id and modality (theta 1.5 / 2.5) |
| Clustering | Seurat | Leiden clustering + marker gene detection |
| Export | sceasy | Convert Seurat object to AnnData (.h5ad) |

## Requirements

- [Nextflow](https://www.nextflow.io/) ≥ 23.04
- [Docker](https://docs.docker.com/get-docker/)

## Quick start

**1. Download raw data from GEO**

```bash
bash bin/fetch_geo.sh geo_data
```

This downloads supplementary files for GSE159115 and GSE171306 into `geo_data/`. Update `assets/samplesheet.csv` with the local paths if needed.

**2. Build Docker images and run the pipeline**

```bash
bash run.sh
```

On the first run this builds two Docker images (`scrna-seurat` and `scrna-sceasy`), which takes 20–40 minutes. Subsequent runs can skip the build:

```bash
bash run.sh --skip-build
```

Use a custom samplesheet:

```bash
bash run.sh --skip-build --samplesheet path/to/samplesheet.csv
```

## Samplesheet format

`assets/samplesheet.csv` maps each sample to its data path and modality:

```
sample_id,modality,path,raw_path
SI_18854,sc,/path/to/filtered.h5,
ccRCC1,sn,/path/to/10x_dir/,
```

- `modality`: `sc` (single-cell) or `sn` (single-nucleus)
- `raw_path`: required for SoupX ambient correction on `sc` samples; leave blank for `sn`

## Parameters

| Parameter | Default | Description |
|-----------|---------|-------------|
| `samplesheet` | `assets/samplesheet.csv` | Input samplesheet |
| `outdir` | `results` | Output directory |
| `n_pcs` | 30 | Number of PCs for UMAP and neighbour graph |
| `leiden_res` | 0.5 | Leiden clustering resolution |

Override any parameter at runtime:

```bash
nextflow run main.nf -profile docker --leiden_res 0.8
```

## Outputs

```
results/
├── 01_load/          # Per-sample Seurat RDS objects
├── 02_soupx/         # SoupX-corrected RDS + QC TSVs
├── 03_qc/            # QC-filtered RDS objects
├── 04_doublets/      # Doublet-scored RDS objects
├── 05_normalize/     # SCTransform-normalized merged object
├── 06_integrate/     # Harmony-integrated object with UMAP
├── 07_cluster/       # Clustered object + marker gene tables
├── 08_export/        # Final AnnData (.h5ad) for Python/scanpy
└── plots/            # QC violin, UMAP, cluster, and dotplots
```

## Docker images

| Image | Dockerfile | Key packages |
|-------|------------|--------------|
| `scrna-seurat` | `containers/Dockerfile.seurat` | R, Seurat, SoupX, scDblFinder, harmony |
| `scrna-sceasy` | `containers/Dockerfile.sceasy` | R, sceasy, Python, anndata |
