import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

OUT = Path("results/partitioning_plots")
OUT.mkdir(exist_ok=True)

df = pd.read_csv("results/combined_temporal_partitioning.csv")
final = pd.read_csv("results/mass_partitioning.csv")

runs = [
    "LR40", "LR46", "LR52", "LR56",
    "LR60", "LR65", "LR70", "HR65"
]

classes = [
    "Primary", "Moon_candidates", "Inner_disk",
    "Outer_disk", "Distant_bound", "Unbound"
]

labels = [
    "Primary remnant", "Moon candidates",
    "Inner disk", "Outer disk",
    "Distant bound", "Unbound"
]

colors = [
    "#34495e", "#27ae60", "#e67e22",
    "#3498db", "#9467bd", "#c0392b"
]

plt.rcParams.update({
    "font.size": 12,
    "axes.labelsize": 13,
    "legend.fontsize": 10,
    "figure.dpi": 150
})

# 1. Temporal evolution for individual simulations

for run in runs:

    d = df[df.simulation == run].pivot(
        index="time_h",
        columns="class",
        values="mass_ML"
    ).sort_index()

    fig, ax = plt.subplots(figsize=(9, 5))

    for c, label, color in zip(
        classes[1:], labels[1:], colors[1:]
    ):
        ax.plot(
            d.index, d[c],
            label=label, color=color, lw=1.8
        )

    ax.set_xlabel("Time [h]")
    ax.set_ylabel(r"Mass [$M_L$]")
    ax.set_title(run)
    ax.legend()
    ax.grid(alpha=0.2)

    fig.tight_layout()
    fig.savefig(OUT / f"{run}_temporal_mass.pdf")
    plt.close(fig)

# 2. Comparative temporal evolution

fig, axes = plt.subplots(
    2, 2, figsize=(13, 9), sharex=True
)

for run in runs:

    d = df[df.simulation == run].pivot(
        index="time_h",
        columns="class",
        values="mass_ML"
    ).sort_index()

    for ax, c in zip(
        axes.flat,
        ["Moon_candidates", "Inner_disk",
         "Outer_disk", "Unbound"]
    ):
        ax.plot(
            d.index, d[c],
            label=run,
            ls="--" if run == "HR65" else "-",
            lw=1.6
        )

for ax, title in zip(
    axes.flat,
    ["Moon candidates", "Inner disk",
     "Outer disk", "Unbound material"]
):
    ax.set_title(title)
    ax.set_ylabel(r"Mass [$M_L$]")
    ax.set_xlabel("Time [h]")
    ax.grid(alpha=0.2)

handles, names = axes[0, 0].get_legend_handles_labels()

fig.legend(
    handles, names,
    loc="upper center", ncol=8
)

fig.tight_layout(rect=[0, 0, 1, 0.94])
fig.savefig(OUT / "comparative_temporal_mass.pdf")
plt.close(fig)

# 3. Final mass partitioning excluding primary

d = final.pivot(
    index="simulation",
    columns="class",
    values="mass_ML"
).reindex(runs)

fig, ax = plt.subplots(figsize=(10, 6))

bottom = np.zeros(len(runs))

for c, label, color in zip(
    classes[1:], labels[1:], colors[1:]
):
    ax.bar(
        runs, d[c], bottom=bottom,
        label=label, color=color
    )
    bottom += d[c].to_numpy()

ax.set_ylabel(r"Mass [$M_L$]")
ax.legend()
ax.grid(axis="y", alpha=0.2)

fig.tight_layout()
fig.savefig(OUT / "final_mass_partitioning.pdf")
plt.close(fig)

# 4. Final particle partitioning

d = final.pivot(
    index="simulation",
    columns="class",
    values="particle_pct"
).reindex(runs)

fig, ax = plt.subplots(figsize=(10, 6))

bottom = np.zeros(len(runs))

for c, label, color in zip(classes, labels, colors):

    ax.bar(
        runs, d[c], bottom=bottom,
        label=label, color=color
    )
    bottom += d[c].to_numpy()

ax.set_ylabel("Particle fraction [%]")
ax.set_ylim(0, 100)
ax.legend(
    loc="upper center",
    bbox_to_anchor=(0.5, 1.15),
    ncol=3
)

fig.tight_layout()
fig.savefig(OUT / "final_particle_partitioning.pdf")
plt.close(fig)

print("All figures generated successfully.")
