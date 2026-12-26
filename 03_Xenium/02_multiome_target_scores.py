# Figure 3C–E and S4. Combine promoter evidence in E16.5 multiome with measured Xenium genes.
from pathlib import Path
import os
import numpy as np
import pandas as pd
import h5py
import gseapy as gp
from scipy.sparse import csr_matrix

project = Path(os.environ.get("MET_ROOT", "../.."))
raw = Path(os.environ.get("MET_RAW", project / "raw"))
results = project / "outputs/MET_activity_footprint_20261017"
base = results / "100_E16_WNN_DIM5_footprint_CellOracle_20261106"
d = results / "105_Figure/Night_review_20261225/data"

# The BED start is zero-based. Each row links a motif to a TSS within 2 kb of its centre.
sites = pd.read_csv(d / "WNN2222_promoter_evidence.csv.gz")
midpoint = (sites.TFBS_start + sites.TFBS_end + 1) / 2
assert ((midpoint - sites.TSS).abs() <= 2000).all()
prior = pd.read_csv(base / "inputs/own_promoter_edges.csv.gz")
edges = set(zip(prior.source.str.upper(), prior.target))
models = sites.TF.str.split("::")
keep = np.array(
    [any((tf, gene) in edges for tf in model) for model, gene in zip(models, sites.gene)]
)

# Require both a link and a bound call in the same state. A dimer can match either partner.
supported = np.zeros(len(sites), dtype=bool)
for code, label in [("M", "NPC"), ("T", "PTA"), ("E", "RV")]:
    net = pd.read_csv(base / f"CellOracle/networks/{code}_filtered_links.csv.gz")
    links = set(zip(net.source.str.upper(), net.target))
    linked = [any((tf, gene) in links for tf in model) for model, gene in zip(models, sites.gene)]
    supported |= sites[label].to_numpy() & np.array(linked)
assert np.array_equal(keep & supported, sites.candidate_peer)
q = sites.loc[keep & supported]


def obscol(obs, key):
    a = obs[key]
    if isinstance(a, h5py.Group):
        return (
            np.array([a["categories"].asstr()[:][0]])
            if len(a["categories"]) == 1
            else a["categories"].asstr()[:][a["codes"][:]]
        )
    return a.asstr()[:] if h5py.check_string_dtype(a.dtype) else a[:]


paths = sorted((raw / "mouse/OMIX014646").glob("*.h5ad"))
assert len(paths) == 2
with h5py.File(paths[0]) as h:
    genes = h["var/_index"].asstr()[:].tolist()
assert len(genes) == 5006
sets = {}
for tf in ["SP1", "SP3", "AP1", "JUN", "JUNB", "FOS", "FOSL1", "FOSL2"]:
    s = q[q.family.str.startswith("AP1")] if tf == "AP1" else q[q.TF == tf]
    measured = sorted((set(s.gene) - {tf.title()}) & set(genes))
    if 5 <= len(measured) <= 5000:
        sets["Multiome_" + tf] = measured
assert len(sets) == 7

# Use raw enrichment scores (ES), not the set-normalized NES returned by GSEApy.
allres = []
for path in paths:
    with h5py.File(path) as h:
        obs = h["obs"]
        stage = str(obscol(obs, "stage")[0])
        cell = obscol(obs, "cell_id").astype(str)
        keys = pd.Index(["XENIUM_" + stage + "__" + s for s in cell], name="cell")
        X = csr_matrix(
            (h["X/data"][:], h["X/indices"][:], h["X/indptr"][:]),
            shape=tuple(h["X"].attrs["shape"]),
        )
        ok = np.where(np.asarray(X.sum(1)).reshape(-1) > 0)[0]
        out = pd.DataFrame(np.nan, index=keys, columns=list(sets))
        for start in range(0, len(ok), 256):
            idx = ok[start : start + 256]
            names = keys[idx]
            expr = pd.DataFrame(X[idx, :].T.tocsc().toarray(), index=genes, columns=names)
            ans = gp.ssgsea(
                expr,
                gene_sets=sets,
                organism="mouse",
                outdir=None,
                sample_norm_method="rank",
                correl_norm_type="rank",
                weight=0.25,
                ascending=False,
                min_size=5,
                max_size=5000,
                permutation_num=0,
                threads=8,
                no_plot=True,
                verbose=False,
                seed=42,
            )
            block = (
                ans.res2d.pivot(index="Name", columns="Term", values="ES")
                .astype(float)
                .reindex(index=names, columns=list(sets))
            )
            out.loc[names] = block
        allres.append(out)
es = pd.concat(allres)
assert len(es) == 40050 and es.notna().all(axis=1).sum() == 40046
# Use one population SD per program across both sections. Four zero-RNA cells stay missing.
z = (es - es.mean()) / es.std(ddof=0)
print(z.describe())
