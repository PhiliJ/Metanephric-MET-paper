# Within-section contrasts in Figures 3E and S4C. The observation unit is a paired spatial block.
from pathlib import Path
import os
import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control

project = Path(os.environ.get("MET_ROOT", "../.."))
d = project / "outputs/MET_activity_footprint_20261017/105_Figure/Night_review_20261225/data"
cells = pd.read_csv(d / "Early_MET_targets_cell_ES.csv.gz")
keys = cells.columns.difference(["cell", "stage", "state", "x", "y"])
assert len(keys) == 19 and cells.cell.is_unique and len(cells) == 3348


# Enumerate the sign patterns in two halves so the 28-block test fits in memory.
def sums(x):
    h = np.array([0.0])
    for v in x:
        h = np.concatenate((h - v, h + v))
    return h


def exact(z):
    # Under a symmetric null, signs of the paired block differences are exchangeable.
    # Enumerate both halves separately. Count both tails using symmetry. Include ties.
    u = abs(z.sum())
    tol = np.finfo(float).eps * 128 * max(1.0, np.abs(z).sum())
    if u <= tol:
        return (1.0, 2 ** len(z), 2 ** len(z))
    r = len(z) // 2
    left = sums(z[:r])
    right = np.sort(sums(z[r:]))
    cnt = int(np.sum(len(right) - np.searchsorted(right, u - tol - left, side="left"))) * 2
    p = cnt / 2 ** len(z)
    assert 0 < p <= 1
    return p, cnt, 2 ** len(z)


rows = []
for stage, section in cells.groupby("stage"):
    x = np.floor(section.x / 100).astype(int)
    y = np.floor(section.y / 100).astype(int)
    groups = section.groupby([x, y, "state"])
    n = groups.size().unstack(fill_value=0)
    blocks = n.index[n.min(axis=1) >= 3]
    assert len(blocks) == {"E14.5": 18, "E18.0": 28}[stage]
    avg = groups[list(keys)].mean()
    diff = (
        avg.xs("PTA/RV-like", level="state").loc[blocks] - avg.xs("NPC", level="state").loc[blocks]
    )
    for key in keys:
        p, count, total = exact(diff[key].to_numpy())
        rows.append(
            dict(stage=stage, program=key, blocks=len(blocks), delta_ES=diff[key].mean(), p_ES=p)
        )

# The family includes 12 reference and seven multiome programs in both sections.
stats = pd.DataFrame(rows)
assert len(stats) == 38
stats["q_ES"] = false_discovery_control(stats.p_ES, method="bh")
print(stats[stats.program.str.startswith("Multiome_")])
