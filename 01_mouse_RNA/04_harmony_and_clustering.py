from pathlib import Path
import os

import anndata as ad
import numpy as np
import pandas as pd
import rapids_singlecell as rsc
import scipy.sparse as sp

project = Path(os.environ.get("MET_ROOT", "../.."))
results = project / "outputs/MET_activity_footprint_20261017"

import cupy as cp
import cupyx.scipy.sparse as csp
import inspect
import scanpy as sc

# The atlas and its nephron subset each had their own variable genes and PCA.
# Only the selected parameters from the dimension and resolution scans are shown.
matrix = ad.read_h5ad(
    results
    / "78_alltime15r15_nephron_scan_20261103/objects/alltime_30case_context_annotated.h5ad",
    backed="r",
)
counts = sp.csr_matrix(matrix.layers["analysis_counts"])
cells = matrix.obs_names.copy()
genes = matrix.var_names.copy()
matrix.file.close()
keep = np.asarray((counts >= 1).sum(axis=1)).ravel() >= 200
counts = counts[keep].astype(np.float64)
meta = pd.read_csv(
    results
    / "84_alltime_gene200_DIM25_DIM30_res150_200_NPC_Stroma_20261103/annotation/final_metadata.csv",
    low_memory=False,
).set_index("cell")
assert meta.index.tolist() == cells[keep].tolist()
core = meta.celltype_d25_r200.isin(["NPC", "PTA", "RV/CSB"]).to_numpy()
assert core.sum() == 12758

for selected, n_pc, dim, resolution in [
    (np.ones(len(meta), bool), 50, 25, 2.0),
    (core, 30, 5, 0.3),
]:
    log = counts[selected].copy()
    total = np.asarray(log.sum(1)).ravel()
    log.data = np.log1p(log.data * np.repeat(10000 / total, np.diff(log.indptr)))
    obs = meta.loc[selected, ["study", "age", "sample_id"]].copy()
    obs["study"] = obs.study.astype("category")
    a = ad.AnnData(log, obs=obs, var=pd.DataFrame(index=genes))
    a.uns["log1p"] = {"base": None}
    rsc.get.anndata_to_GPU(a)
    rsc.pp.highly_variable_genes(a, n_top_genes=3000, flavor="seurat", batch_key="study")
    h = a[:, a.var.highly_variable.to_numpy()].copy()
    h.X = h.X.astype(cp.float32)
    rsc.pp.scale(h, zero_center=True, max_value=10)
    rsc.pp.pca(h, n_comps=n_pc, svd_solver="auto", rng=20261103, dtype="float32")
    a.obsm["X_pca"] = cp.asnumpy(h.obsm["X_pca"])
    rsc.pp.harmony_integrate(
        a,
        key="study",
        basis="X_pca",
        adjusted_basis="X_pca_harmony",
        max_iter_harmony=10,
        rng=20261103,
    )
    a.obsm["selected_pcs"] = cp.asarray(a.obsm["X_pca_harmony"][:, :dim])
    # RAPIDS releases differ in the keyword used for a random seed.
    seeds = {}
    for method in (rsc.pp.neighbors, rsc.tl.umap, rsc.tl.leiden):
        key = "rng" if "rng" in inspect.signature(method).parameters else "random_state"
        seeds[method] = {key: 20261103}
    rsc.pp.neighbors(
        a,
        n_neighbors=30,
        n_pcs=dim,
        use_rep="selected_pcs",
        metric="cosine",
        algorithm="brute",
        **seeds[rsc.pp.neighbors],
    )
    rsc.tl.umap(a, min_dist=0.3, spread=1, init_pos="spectral", **seeds[rsc.tl.umap])
    rsc.tl.leiden(
        a,
        adjacency=csp.csr_array(a.obsp["connectivities"]),
        resolution=resolution,
        key_added="cluster",
        **seeds[rsc.tl.leiden],
    )
    # Test each cluster against the remaining cells. Exclude genes seen in fewer than three cells.
    tested = np.asarray((counts[selected] > 0).sum(axis=0)).ravel() >= 3
    rsc.tl.rank_genes_groups(
        a,
        groupby="cluster",
        reference="rest",
        method="wilcoxon",
        tie_correct=True,
        n_genes=int(tested.sum()),
        use_raw=False,
        pts=True,
        mask_var=tested,
    )
    print(pd.DataFrame(a.uns["rank_genes_groups"]["names"]).head(10))
    rsc.get.anndata_to_CPU(a)
    sc.pl.umap(a, color=["cluster", "study"], frameon=False, show=True)
# Numerical cluster IDs can change between fits. Apply the curated labels only to the original graph.
