import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

df = pd.read_csv(
    "results/combined_temporal_partitioning.csv"
)

OUT = Path("results/partitioning_plots")
OUT.mkdir(exist_ok=True)

classes = [
    "Moon_candidates", "Inner_disk",
    "Outer_disk", "Distant_bound", "Unbound"
]

labels = [
    "Moon candidates", "Inner disk",
    "Outer disk", "Distant bound", "Unbound"
]

colors = [
    "#27ae60", "#e67e22", "#3498db",
    "#9467bd", "#c0392b"
]

plt.rcParams.update({
    "font.size": 12,
    "axes.labelsize": 13,
    "legend.fontsize": 10
})

for run in sorted(df.simulation.unique()):

    d = df[df.simulation == run].pivot(
        index="time_h",
        columns="class",
        values="mass_ML"
    ).sort_index()

    fig, axes = plt.subplots(
        1, 2, figsize=(13, 5)
    )

    for ax, start, title in zip(
        axes,
        [0, 10],
        ["(a) Full simulation",
         "(b) Post-impact evolution"]
    ):

        subset = d[d.index >= start]

        for c, label, color in zip(
            classes, labels, colors
        ):
            ax.plot(
                subset.index,
                subset[c],
                label=label,
                color=color,
                lw=1.8
            )

        ax.set_xlim(start, 41.67)
        ax.set_ylim(bottom=0)
        ax.set_xlabel("Simulation time [h]")
        ax.set_ylabel(r"Mass [$M_L$]")
        ax.set_title(title)
        ax.grid(alpha=0.2)

    handles, names = axes[0].get_legend_handles_labels()

    fig.legend(
        handles, names,
        loc="upper center",
        ncol=5,
        bbox_to_anchor=(0.5, 0.94)
    )

    fig.suptitle(run, fontsize=15)
    fig.tight_layout(rect=[0, 0, 1, 0.85])

    fig.savefig(
        OUT / f"{run}_temporal.pdf",
        bbox_inches="tight"
    )

    fig.savefig(
        OUT / f"{run}_temporal.png",
        dpi=300,
        bbox_inches="tight"
    )

    plt.close(fig)

    print(run, "Completed")
