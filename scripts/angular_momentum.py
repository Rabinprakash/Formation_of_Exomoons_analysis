import os
import numpy as np
import pandas as pd
import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path

G = 6.67430e-11
MIN_N = 50

BASE = Path(os.environ.get("SPH_DATA_ROOT", "..")).resolve()
OUT = Path("results/angular_momentum_plots")
OUT.mkdir(exist_ok=True)

RUNS = {
    "LR40": "light_Collision/impact_40_200k/result",
    "LR46": "light_Collision/impact_46_200K/result",
    "LR52": "light_Collision/impact_52_200k/result",
    "LR56": "light_Collision/impact_56_200k/result",
    "LR60": "light_Collision/impact_60_200K/result",
    "LR65": "light_Collision/impact_65_200k/result",
    "LR70": "light_Collision/impact_70_200k/result",
    "HR65": "huge_collision/impact_65_huge/result"
}

bins = np.arange(0, 10.25, 0.25)
rows = []

for run, folder in RUNS.items():

    path = BASE / folder / "impact.1500.h5"
    analysis = Path("results") / run / "fof_1.0"

    classes = np.load(
        analysis / "particle_classes.npy"
    ).ravel()

    with h5py.File(path, "r") as f:
        x = f["x"][:]
        v = f["v"][:]
        m = f["m"][:].ravel()
        rho = f["rho"][:].ravel()

    assert len(classes) == len(m)

    primary = classes == 0
    disk = np.isin(classes, [2, 3])

    Mp = np.sum(m[primary])

    Rp = (
        3 * np.sum(m[primary] / rho[primary])
        / (4 * np.pi)
    )**(1/3)

    xp = np.average(
        x[primary], weights=m[primary], axis=0
    )

    vp = np.average(
        v[primary], weights=m[primary], axis=0
    )

    dx = x[disk] - xp
    dv = v[disk] - vp

    r = np.linalg.norm(dx, axis=1)

    h = np.linalg.norm(
        np.cross(dx, dv), axis=1
    )

    eta = h / np.sqrt(G * Mp * np.maximum(r, 1.0))
    r_norm = r / Rp

    for left, right in zip(bins[:-1], bins[1:]):

        mask = (r_norm >= left) & (r_norm < right)
        N = np.count_nonzero(mask)

        rows.append({
            "simulation": run,
            "r_Rp": (left + right) / 2,
            "N": N,
            "median_h": np.median(h[mask])
                if N >= MIN_N else np.nan,
            "median_eta": np.median(eta[mask])
                if N >= MIN_N else np.nan,
            "eta_q25": np.percentile(eta[mask], 25)
                if N >= MIN_N else np.nan,
            "eta_q75": np.percentile(eta[mask], 75)
                if N >= MIN_N else np.nan
        })

    print(
        f"{run}: Disk N={disk.sum()}, "
        f"Rp={Rp/1000:.2f} km, "
        f"N beyond 10 Rp={np.sum(r_norm >= 10)}"
    )

df = pd.DataFrame(rows)

df.to_csv(
    OUT / "angular_momentum_profiles.csv",
    index=False
)

# Comparative profiles

for name, runs in [
    ("baseline", list(RUNS)[:7]),
    ("resolution_comparison", ["LR65", "HR65"])
]:

    fig, axes = plt.subplots(
        2, 1, figsize=(10, 8), sharex=True
    )

    for run in runs:

        g = df[df.simulation == run]

        line, = axes[0].plot(
            g.r_Rp, g.median_eta,
            label=run, lw=1.8
        )

        color = line.get_color()

        axes[1].plot(
            g.r_Rp, g.N,
            color=color, label=run
        )

        if name == "resolution_comparison":
            axes[0].fill_between(
                g.r_Rp, g.eta_q25, g.eta_q75,
                color=color, alpha=0.15
            )

    axes[0].axhline(
        1, color="black", ls="--",
        label="Keplerian reference"
    )

    axes[0].set_ylabel(r"$\eta_h=h/h_{\rm K}$")
    axes[0].legend(ncol=3, fontsize=9)

    axes[1].axhline(50, color="black", ls="--")
    axes[1].set_yscale("symlog", linthresh=1)
    axes[1].set_ylabel("Particle count per bin")
    axes[1].set_xlabel(r"Radial distance [$R_p$]")

    for ax in axes:
        ax.set_xlim(0, 10)
        ax.grid(alpha=0.2)

    fig.tight_layout()

    fig.savefig(
        OUT / f"angular_momentum_{name}.pdf"
    )

    plt.close(fig)

print("\nValid radial bins:")
print(
    df.groupby("simulation")["median_eta"].count()
)

print("\nAnalysis completed.")
