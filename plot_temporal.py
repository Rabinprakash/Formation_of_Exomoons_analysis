import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

df = pd.read_csv("results/temporal_orbits.csv")

out = Path("results/temporal_plots")
out.mkdir(exist_ok=True)

Rp = {
    "LR46": 15581.404,
    "LR52": 15440.082,
    "LR56": 15252.030,
    "LR60": 15175.879,
    "LR65": 15142.115,
    "LR70": 15007.454,
    "HR65": 15170.260
}

df["Rp_km"] = df["simulation"].map(Rp)
df["a_Rp"] = df["a_km"]/df["Rp_km"]
df["q_Rp"] = df["q_km"]/df["Rp_km"]

fig, axes = plt.subplots(2, 2, figsize=(13, 9))

parameters = [
    ("mass_ML", r"Satellite mass [$M_L$]"),
    ("a_Rp", r"Semi-major axis [$R_p$]"),
    ("eccentricity", "Eccentricity"),
    ("q_Rp", r"Periapsis distance [$R_p$]")
]

for (name, fid), g in df.groupby(
        ["simulation", "candidate"]):

    g = g.sort_values("time_h")

    for ax, (col, ylabel) in zip(
            axes.flat, parameters):

        ax.plot(g.time_h, g[col],
                lw=1.5, label=f"{name}-F{fid}")

        ax.set_ylabel(ylabel)
        ax.set_xlabel("Time [h]")
        ax.grid(alpha=0.25)

axes[0, 1].set_yscale("log")

handles, labels = axes[0, 0].get_legend_handles_labels()

fig.legend(handles, labels, loc="upper center",
           ncol=4, fontsize=10)

fig.tight_layout(rect=[0, 0, 1, 0.91])

fig.savefig(out/"temporal_orbital_evolution.pdf",
            bbox_inches="tight")

fig.savefig(out/"temporal_orbital_evolution.png",
            dpi=300, bbox_inches="tight")

print("Plot completed.")
