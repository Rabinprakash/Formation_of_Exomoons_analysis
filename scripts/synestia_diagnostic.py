import os
import numpy as np
import pandas as pd
import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path

G = 6.67430e-11

BASE = Path(os.environ.get("SPH_DATA_ROOT", "..")).resolve()

RUNS = {
    "LR65": "light_Collision/impact_65_200k/result",
    "LR70": "light_Collision/impact_70_200k/result",
    "HR65": "huge_collision/impact_65_huge/result"
}

OUT = Path("results/synestia")
OUT.mkdir(parents=True, exist_ok=True)

summary = []
profiles = []

for run, folder in RUNS.items():

    classes = np.load(
        Path("results") / run / "fof_1.0"
        / "particle_classes.npy"
    ).ravel()

    with h5py.File(BASE / folder / "impact.1500.h5", "r") as f:
        x = f["x"][:]
        v = f["v"][:]
        m = f["m"][:].ravel()
        rho = f["rho"][:].ravel()

    assert len(classes) == len(m)

    primary = classes == 0

    x = x[primary]
    v = v[primary]
    m = m[primary]
    rho = rho[primary]

    Mp = m.sum()
    Rp = (3 * np.sum(m / rho) / (4*np.pi))**(1/3)

    x -= np.average(x, weights=m, axis=0)
    v -= np.average(v, weights=m, axis=0)

    # Intrinsic angular momentum
    L = np.sum(m[:, None] * np.cross(x, v), axis=0)
    Lmag = np.linalg.norm(L)
    axis = L / Lmag

    # Cylindrical coordinates about the rotation axis
    z = x @ axis
    Rvec = x - z[:, None] * axis
    R = np.linalg.norm(Rvec, axis=1)

    ephi = np.cross(axis, Rvec)
    ephi /= np.maximum(R[:, None], 1.0)

    vphi = np.sum(v * ephi, axis=1)

    # Equivalent rigid-body rotation
    I = np.sum(m * R**2)
    omega = Lmag / I
    omega_K = np.sqrt(G * Mp / Rp**3)

    lambda_spin = Lmag / np.sqrt(G * Mp**3 * Rp)

    summary.append({
        "simulation": run,
        "Mp_kg": Mp,
        "Rp_km": Rp / 1000,
        "L_kg_m2_s": Lmag,
        "dimensionless_L": lambda_spin,
        "rotation_period_h": 2*np.pi / omega / 3600,
        "omega_over_omega_K": omega / omega_K
    })

    # Equatorial rotation profile
    equatorial = np.abs(z) < 0.1 * Rp

    bins = np.arange(0, 3.1, 0.1)

    for lo, hi in zip(bins[:-1], bins[1:]):

        mask = (
            equatorial
            & (R/Rp >= lo)
            & (R/Rp < hi)
            & (R > 0)
        )

        N = mask.sum()

        ratio = (
            vphi[mask] /
            np.sqrt(G * Mp / R[mask])
        )

        profiles.append({
            "simulation": run,
            "R_Rp": (lo + hi)/2,
            "N": N,
            "vphi_over_vK": np.median(ratio)
                if N >= 50 else np.nan
        })

df = pd.DataFrame(summary)
df.to_csv(OUT / "rotation_summary.csv", index=False)

p = pd.DataFrame(profiles)
p.to_csv(OUT / "rotation_profiles.csv", index=False)

fig, ax = plt.subplots(figsize=(9, 5))

for run in RUNS:
    g = p[p.simulation == run]
    ax.plot(g.R_Rp, g.vphi_over_vK,
            marker="o", markersize=3, label=run)

ax.axhline(1, color="black", linestyle="--",
           label="Keplerian reference")

ax.set_xlabel(r"Cylindrical radius [$R_p$]")
ax.set_ylabel(r"$v_\phi/v_{\rm K}$")
ax.legend()
ax.grid(alpha=0.2)

fig.tight_layout()
fig.savefig(OUT / "rotation_diagnostic.pdf")
plt.close(fig)

print(df.to_string(index=False))
