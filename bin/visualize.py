#!/usr/bin/env python3
#inspect h5ad and generate UMAPs + QC plots + scanpy markers

import anndata
import scanpy as sc
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import warnings
warnings.filterwarnings("ignore")

H5AD   = "results/08_export/kidney_harmonized.h5ad"
OUTDIR = "results/plots"

import os; os.makedirs(OUTDIR, exist_ok=True)

print("#loading h5ad")
adata = anndata.read_h5ad(H5AD)
print(adata)

#set obsm keys that scanpy expects
sc.settings.verbosity = 0

#--- QC summary ---------------------------------------------------------------
print("#QC summary")
qc_cols = ["nFeature_RNA","nCount_RNA","percent.mt","percent.hb","dbl_score"]
qc = adata.obs[["sample_id","modality"] + qc_cols].copy()

print(qc.groupby("modality")[qc_cols].median().round(2).to_string())
print()
print("cells per sample:")
print(adata.obs["sample_id"].value_counts().to_string())
print()
print("cells per modality:")
print(adata.obs["modality"].value_counts().to_string())
print()
print("clusters:")
print(adata.obs["seurat_clusters"].value_counts().sort_index().to_string())

#--- figure 1: QC violin per sample -------------------------------------------
fig, axes = plt.subplots(1, 3, figsize=(18, 5))
metrics = ["nFeature_RNA","nCount_RNA","percent.mt"]
labels  = ["nFeature","nCount","% mito"]

for ax, m, lab in zip(axes, metrics, labels):
    for mod, grp in adata.obs.groupby("modality"):
        vals = grp[m].values
        x    = list(set(grp["sample_id"]))
        for i, sid in enumerate(sorted(set(grp["sample_id"]))):
            v = grp.loc[grp["sample_id"] == sid, m].values
            pos = i + (0.3 if mod == "sn" else 0)
            ax.violinplot(v, positions=[pos], widths=0.25,
                          showmedians=True, showextrema=False)
    ax.set_title(lab)
    ax.set_xticks([])

fig.suptitle("QC metrics by sample (sc=left, sn=right per pair)")
fig.tight_layout()
fig.savefig(f"{OUTDIR}/01_qc_violin.png", dpi=120)
plt.close()
print("#saved 01_qc_violin.png")

#--- figure 2: UMAP grid ------------------------------------------------------
adata.obsm["X_umap"] = adata.obsm["X_umap"]  #already present

color_keys = ["seurat_clusters","modality","sample_id","percent.mt","nFeature_RNA"]
fig, axes = plt.subplots(1, len(color_keys), figsize=(6*len(color_keys), 5))

umap = adata.obsm["X_umap"]

for ax, key in zip(axes, color_keys):
    vals = adata.obs[key]
    if vals.dtype == object or str(vals.dtype) == "category":
        cats = vals.astype("category")
        codes = cats.cat.codes.values
        n_cat = len(cats.cat.categories)
        cmap  = plt.cm.get_cmap("tab20", n_cat)
        sc_plot = ax.scatter(umap[:,0], umap[:,1], c=codes,
                             cmap=cmap, s=1, alpha=0.5, linewidths=0)
        #legend
        handles = [plt.Line2D([0],[0], marker="o", color="w",
                               markerfacecolor=cmap(i/n_cat), markersize=6,
                               label=str(cat))
                   for i, cat in enumerate(cats.cat.categories)]
        ax.legend(handles=handles, fontsize=5, loc="lower right",
                  ncol=2, framealpha=0.5)
    else:
        sc_plot = ax.scatter(umap[:,0], umap[:,1], c=vals.values,
                             cmap="viridis", s=1, alpha=0.5, linewidths=0)
        plt.colorbar(sc_plot, ax=ax, shrink=0.6)

    ax.set_title(key, fontsize=10)
    ax.set_xlabel("UMAP1"); ax.set_ylabel("UMAP2")
    ax.set_aspect("equal")

fig.suptitle("Kidney sc+sn harmonized — Harmony batch correction", fontsize=12)
fig.tight_layout()
fig.savefig(f"{OUTDIR}/02_umap_grid.png", dpi=150)
plt.close()
print("#saved 02_umap_grid.png")

#--- figure 3: cluster × modality composition bar ----------------------------
comp = (adata.obs
        .groupby(["seurat_clusters","modality"])
        .size()
        .unstack(fill_value=0))
comp_pct = comp.div(comp.sum(axis=1), axis=0) * 100

fig, ax = plt.subplots(figsize=(12, 4))
comp_pct.plot(kind="bar", stacked=True, ax=ax,
              color=["steelblue","tomato"], edgecolor="none")
ax.set_xlabel("Cluster"); ax.set_ylabel("% cells")
ax.set_title("Modality composition per cluster")
ax.legend(title="modality", bbox_to_anchor=(1,1))
fig.tight_layout()
fig.savefig(f"{OUTDIR}/03_cluster_modality_bar.png", dpi=120)
plt.close()
print("#saved 03_cluster_modality_bar.png")

#--- scanpy markers (rank_genes_groups on X = SCT data) ----------------------
print("#running scanpy rank_genes_groups")
adata.obs["seurat_clusters"] = adata.obs["seurat_clusters"].astype(str).astype("category")
sc.tl.rank_genes_groups(adata, groupby="seurat_clusters",
                         method="wilcoxon", n_genes=20, use_raw=False)

#extract and save
marker_dfs = []
for clust in adata.obs["seurat_clusters"].cat.categories:
    df = sc.get.rank_genes_groups_df(adata, group=clust)
    df["cluster"] = clust
    marker_dfs.append(df)

markers_df = pd.concat(marker_dfs)
markers_df = markers_df[markers_df["pvals_adj"] < 0.05]
markers_df.to_csv(f"{OUTDIR}/scanpy_markers.tsv", sep="\t", index=False)
print(f"#scanpy markers: {len(markers_df)} rows (adj p<0.05)")

#top 3 per cluster
top3 = (markers_df
        .sort_values(["cluster","scores"], ascending=[True,False])
        .groupby("cluster").head(3))
print(top3[["cluster","names","scores","pvals_adj"]].to_string(index=False))

#--- figure 4: dotplot top markers -------------------------------------------
top_genes = (markers_df
             .sort_values(["cluster","scores"], ascending=[True,False])
             .groupby("cluster").head(5)["names"]
             .tolist())
top_genes = list(dict.fromkeys(top_genes))  #deduplicate preserving order

if top_genes:
    sc.pl.dotplot(adata, var_names=top_genes, groupby="seurat_clusters",
                  show=False, save=False)
    plt.savefig(f"{OUTDIR}/04_dotplot_markers.png", dpi=120, bbox_inches="tight")
    plt.close()
    print("#saved 04_dotplot_markers.png")

print(f"\n#all plots -> {OUTDIR}/")
print("#done")
