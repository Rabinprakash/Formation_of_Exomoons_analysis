import os
from pathlib import Path
import numpy as np
import h5py
import matplotlib.pyplot as plt

path = Path(os.environ.get("SPH_DATA_ROOT", "..")) / "light_Collision/impact_56_200k/result/impact.1500.h5"

with h5py.File(path, "r") as f:
    x = f["x"][:]
    mat = f["material_type"][:].ravel()

primary = np.loadtxt(
    "results/LR56/fof_1.0/fragments.out"
)[0]

x = (x - primary[:3]) / 1e3

fig, ax = plt.subplots(figsize=(7, 7))

for k, color, label in [
    (0, "darkred", "Iron"),
    (1, "steelblue", "Granite")
]:
    mask = mat == k

    ax.scatter(
        x[mask, 0], x[mask, 1],
        s=0.3, c=color,
        label=label, alpha=0.6
    )

ax.set_xlim(-100000, 100000)
ax.set_ylim(-100000, 100000)
ax.set_aspect("equal")
ax.set_xlabel("x [km]")
ax.set_ylabel("y [km]")
ax.set_title(r"$56^\circ$, $t=41.67$ h")
ax.legend(markerscale=8)

fig.tight_layout()
fig.savefig("results/accrection.png", dpi=300)
fig.savefig("results/accrection.pdf")
plt.close()
