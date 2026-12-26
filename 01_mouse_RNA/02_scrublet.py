from pathlib import Path
import os

import anndata as ad
import numpy as np
import pandas as pd
import rapids_singlecell as rsc
import scipy.sparse as sp

project = Path(os.environ.get("MET_ROOT", "../.."))
results = project / "outputs/MET_activity_footprint_20261017"

# Each row represents a cell. The project stored genes by cells in sparse CSC form.
D = results / "73_core_doublet_decontam_RAPIDS_20261103" / "inputs"
md = pd.read_csv(D / "all47526_context.csv", low_memory=False)
genes = (D / "genes.txt").read_text().splitlines()
ids = (D / "cells.txt").read_text().splitlines()
assert ids == md.cell.tolist()
x = sp.csc_matrix(
    (
        np.fromfile(D / "data.f64", "<f8"),
        np.fromfile(D / "indices.i32", "<i4"),
        np.fromfile(D / "indptr.i32", "<i4"),
    ),
    shape=(len(genes), len(ids)),
).T.tocsr()
# OMIX was processed by sample. For GEO we also split barcode partitions.
# The saved processing_unit includes the partition suffix and fixes the seed order.
assert md.processing_unit.notna().all()
old = md.filter(items=["predicted_doublet", "predict_doublet"])
md["existing_doublet_positive"] = (
    old.astype(str).apply(lambda s: s.str.lower().eq("true")).any(axis=1)
)
md["new_doublet_call"] = pd.Series(pd.NA, index=md.index, dtype="boolean")
md["new_doublet_score"] = np.nan

for j, (name, part) in enumerate(md.groupby("processing_unit", sort=True)):
    if len(part) < 200:
        continue
    idx = part.index
    a = ad.AnnData(
        x[idx].astype(np.float32), obs=pd.DataFrame(index=part.cell), var=pd.DataFrame(index=genes)
    )
    rsc.pp.scrublet(
        a,
        sim_doublet_ratio=2.0,
        expected_doublet_rate=0.06,
        n_prin_comps=30,
        threshold=None,
        rng=20261103 + j,
    )
    md.loc[idx, "new_doublet_score"] = a.obs["doublet_score"].to_numpy()
    cutoff = a.uns["scrublet"].get("threshold")
    if cutoff is not None and np.isfinite(cutoff) and "predicted_doublet" in a.obs:
        md.loc[idx, "new_doublet_call"] = a.obs["predicted_doublet"].to_numpy()

# A missing second call does not override an earlier positive call.
md["exclude_doublet"] = md.existing_doublet_positive | md.new_doublet_call.fillna(False)
print(md.groupby("study")["exclude_doublet"].agg(["sum", "size"]))
print("Retained", (~md.exclude_doublet).sum())  # 47,191 in the study
