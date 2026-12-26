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

# These two calculations flank the Seurat WNN step. Read the stored graph for clustering.
full = results / "93_E16_RNA_WNN_DIM10_30_res100_20261105"
core = results / "97_E16_RNA_WNN_core_DIM5_30_PHATE_20261105"
for d in (full / "inputs/raw_RNA", core / "inputs/WNN/raw_RNA"):
    genes = (d / "genes.txt").read_text().splitlines()
    cells = (d / "cells.txt").read_text().splitlines()
    counts = sp.csc_matrix(
        (
            np.fromfile(d / "data.f64", "<f8"),
            np.fromfile(d / "indices.i32", "<i4"),
            np.fromfile(d / "indptr.i32", "<i4"),
        ),
        shape=(len(genes), len(cells)),
    ).T.tocsr()
    total = np.asarray(counts.sum(1)).ravel()
    assert (total > 0).all()
    log = counts.copy()
    log.data = np.log1p(log.data * np.repeat(1e4 / total, np.diff(log.indptr)))
    a = ad.AnnData(log, obs=pd.DataFrame(index=cells), var=pd.DataFrame(index=genes))
    a.uns["log1p"] = {"base": None}
    rsc.get.anndata_to_GPU(a)
    rsc.pp.highly_variable_genes(a, n_top_genes=3000, flavor="seurat")
    h = a[:, a.var.highly_variable.to_numpy()].copy()
    h.X = h.X.astype(cp.float32)
    rsc.pp.scale(h, zero_center=True, max_value=10)
    rsc.pp.pca(h, n_comps=30, svd_solver="auto", dtype="float32", rng=20261105)
    pcs = pd.DataFrame(cp.asnumpy(h.obsm["X_pca"]), index=cells)
    print(pcs.shape)

# The graph is fixed across the full-cohort resolution scan. Only resolution 2 is shown.
a = ad.read_h5ad(full / "inputs/RNA_native_prepared.h5ad")
g = sp.load_npz(full / "native/WNN_d10_r100/connectivities.npz")
rsc.get.anndata_to_GPU(a)
key = "rng" if "rng" in inspect.signature(rsc.tl.leiden).parameters else "random_state"
rsc.tl.leiden(
    a,
    resolution=2.0,
    adjacency=csp.csr_array(g.astype(np.float32)),
    key_added="native_clusters",
    n_iterations=100,
    use_weights=True,
    **{key: 20261105},
)
mask = a.var.native_marker_tested.to_numpy()
rsc.tl.rank_genes_groups(
    a,
    groupby="native_clusters",
    reference="rest",
    method="wilcoxon",
    tie_correct=True,
    n_genes=int(mask.sum()),
    use_raw=False,
    pts=True,
    mask_var=mask,
    corr_method="benjamini-hochberg",
)
print(pd.DataFrame(a.uns["rank_genes_groups"]["names"]).head(10))
