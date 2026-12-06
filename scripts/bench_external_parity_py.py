import json
import sys
import warnings
warnings.filterwarnings("ignore")

import scanpy as sc

if len(sys.argv) < 3:
    print("Usage: bench_external_parity_py.py <mtx_dir> <out_json>")
    sys.exit(1)

mtx_dir = sys.argv[1]
out_json = sys.argv[2]

adata = sc.read_10x_mtx(mtx_dir, var_names="gene_symbols", cache=False)
adata.var_names_make_unique()
sc.pp.filter_cells(adata, min_genes=200)
sc.pp.filter_genes(adata, min_cells=3)
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
sc.pp.highly_variable_genes(adata, n_top_genes=2000)
adata_hvg = adata[:, adata.var.highly_variable].copy()
sc.pp.scale(adata_hvg, max_value=10)
sc.tl.pca(adata_hvg, n_comps=30, svd_solver="arpack", random_state=42)
sc.pp.neighbors(adata_hvg, n_neighbors=20, n_pcs=30, random_state=42)
from sklearn.cluster import SpectralClustering

adata.obsp["connectivities"] = adata_hvg.obsp["connectivities"]
conn = adata_hvg.obsp["connectivities"]
# Graph-based spectral clustering on scanpy kNN connectivities (leidenalg/igraph not installed)
sc_clust = SpectralClustering(n_clusters=6, affinity="precomputed", random_state=42, assign_labels="kmeans")
labels = sc_clust.fit_predict(conn)
adata.obs["leiden"] = [str(x) for x in labels]
adata.obs["leiden"] = adata.obs["leiden"].astype("category")
sc.tl.rank_genes_groups(adata, groupby="leiden", method="wilcoxon", use_raw=False)

clusters = {str(k): str(v) for k, v in adata.obs["leiden"].items()}
markers = {}
groups = list(adata.obs["leiden"].cat.categories)
for g in groups:
    names = [str(x) for x in adata.uns["rank_genes_groups"]["names"][g][:20]]
    markers[str(g)] = names

out = {
    "scanpy_version": sc.__version__,
    "n_cells": int(adata.n_obs),
    "n_genes": int(adata.n_vars),
    "clusters": clusters,
    "top20_markers": markers,
}
with open(out_json, "w", encoding="utf-8") as f:
    json.dump(out, f, indent=2)
print(f"scanpy {sc.__version__}: {adata.n_obs} cells, {len(groups)} clusters -> {out_json}")
