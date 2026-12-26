# Differential HINT signal from the matched 200-bp cleavage windows.
# The HMM intervals alone do not contain the per-position cleavage signal.
import json
import os
from pathlib import Path
import numpy as np
import pandas as pd
from rgt.HINT import DifferentialAnalysis as hint

project = Path(os.environ.get("MET_ROOT", "../.."))
root = (
    project
    / "outputs/MET_activity_footprint_20261017/100_E16_WNN_DIM5_footprint_CellOracle_20261106/HINT/native_differential"
)
models = json.loads((root / "partition_readback.json").read_text())["models"]
states = ["M", "T", "E"]
signals = np.zeros((3, len(models), 200), dtype=np.float32)
for i, state in enumerate(states):
    for j, model in enumerate(models):
        path = root / "tasks" / f"{state}__{model['model']}.npy"
        signals[i, j] = np.load(path, allow_pickle=False)

# Estimate correction factors jointly. Normalize by the number of sites for each motif.
factors = hint.compute_factors(signals)
assert all(np.isfinite(v) and v > 0 for v in factors)
rows = []
for j, model in enumerate(models):
    for i in range(3):
        signals[i, j] = signals[i, j] / (factors[i] * model["count"])
    score = hint.get_ps_tc_results(signals[:, j, :], model["motif_length"], 200)
    for i, state in enumerate(states):
        rows.append(dict(motif=model["model"], state=state, PS=score[0][i], TC=score[1][i]))

scores = pd.DataFrame(rows)
scores["PS_TC"] = scores.PS + scores.TC
state = scores.pivot(index="motif", columns="state", values="PS_TC")
delta = pd.DataFrame(
    {"T_vs_M": state["T"] - state.M, "E_vs_T": state.E - state["T"], "E_vs_M": state.E - state.M}
)
# Reindex to the full motif catalogue when combining methods. Unscored motifs remain missing.
print(delta.head())
