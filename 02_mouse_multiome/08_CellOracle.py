# State-specific regulatory links used to filter candidate Xenium target sets.
# The prior contains promoter motif links for the selected RNA model genes.
from pathlib import Path
import os
import numpy as np
import pandas as pd
import anndata as ad
import scanpy as sc
import celloracle as co
from scipy import sparse, io

project = Path(os.environ.get("MET_ROOT", "../.."))
I = (
    project
    / "outputs/MET_activity_footprint_20261017/100_E16_WNN_DIM5_footprint_CellOracle_20261106/inputs"
)
md = pd.read_csv(I / "metadata.csv", index_col="cell", float_precision="round_trip")
genes = (I / "model_genes.txt").read_text().splitlines()
counts = io.mmread(I / "model_raw_counts.mtx").T.tocsr().astype(float)
assert counts.shape == (2222, len(genes)) and np.equal(counts.data, np.round(counts.data)).all()
xy = np.fromfile(I / "UMAP_exact.f64", "<f8").reshape((2222, 2), order="F")
depth = np.fromfile(I / "full_RNA_UMI_exact.f64", "<f8")
assert np.array_equal(depth, md.full_RNA_UMI.to_numpy())
edges = (
    pd.read_csv(I / "own_promoter_edges.csv.gz", usecols=["source", "target"])
    .drop_duplicates()
    .sort_values(["source", "target"])
    .reset_index(drop=True)
)
assert set(edges.source) | set(edges.target) <= set(genes)

# Scale by total RNA depth before restricting interpretation to the model genes.
obs = pd.DataFrame(index=md.index)
obs["perturbation_state"] = pd.Categorical(md.state, categories=["M", "T", "E"])
obs["celltype"] = pd.Categorical(md.celltype, categories=["NPC", "PTA", "RV"])
a = ad.AnnData(counts.copy(), obs=obs, var=pd.DataFrame(index=genes))
a.layers["raw_count"] = counts.copy()
a.obsm["X_umap"] = xy.copy()
a.X = sparse.diags(10000.0 / depth).dot(counts).tocsr()
sc.pp.log1p(a)
oracle = co.Oracle()
oracle.import_anndata_as_normalized_count(
    a, cluster_column_name="perturbation_state", embedding_name="X_umap"
)
oracle.adata.layers["raw_count"] = counts.copy()
np.random.seed(20261105)
oracle.perform_PCA(n_components=30)
oracle.knn_imputation(n_pca_dims=15, k=30, balanced=True, b_sight=240, b_maxl=120, n_jobs=24)
# Estimate links independently for NPC, PTA and RV. Feed the filtered tables into Xenium script 02.
oracle.import_TF_data(
    TFdict=edges.groupby("target").source.apply(lambda v: sorted(set(v))).to_dict()
)
np.random.seed(20261105)
links = oracle.get_links(
    cluster_name_for_GRN_unit="perturbation_state", alpha=10, bagging_number=20, n_jobs=24
)
links.filter_links(p=0.001, weight="coef_abs", threshold_number=10000)
for state, frame in links.filtered_links.items():
    print(state, len(frame))
