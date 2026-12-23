import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path

OUT = Path("results/fof_sensitivity")

df = pd.read_csv(OUT / "membership_overlap.csv")

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 12,
    "axes.labelsize": 13,
    "legend.fontsize": 11,
    "xtick.labelsize": 11,
    "ytick.labelsize": 11,
    "axes.linewidth": 1.1,
    "pdf.fonttype": 42
})

fig, axes = plt.subplots(2, 2, figsize=(11, 8))

candidates = [
    ("LR65", 1, "LR65-F1", "tab:blue", "o"),
    ("HR65", 2, "HR65-F2", "tab:red", "s"),
    ("HR65", 9, "HR65-F9", "tab:green", "^")
]

panels = [
    ("mass_ML", r"Candidate mass ($M_L$)", "(a)"),
    ("period_h", "Orbital period (h)", "(b)"),
    ("eccentricity", r"Eccentricity ($e$)", "(c)"),
    ("jaccard_pct", "Jaccard overlap (%)", "(d)")
]

for ax, (column, ylabel, panel) in zip(axes.flat, panels):

    for sim, fid, label, color, marker in candidates:

        sub = df[
            (df.simulation == sim) &
            (df.reference_fragment == fid)
        ].sort_values("fof_factor")

        x = sub.fof_factor.to_numpy()
        y = sub[column].to_numpy(dtype=float)

        if column == "jaccard_pct":
            valid = np.isfinite(y)
        else:
            valid = (
                sub.identity_pass.to_numpy(dtype=bool)
                & np.isfinite(y)
            )

        ax.plot(
            x, np.where(valid, y, np.nan),
            color=color,
            marker=marker,
            linewidth=1.8,
            markersize=7,
            label=label
        )

        # Open markers indicate unmatched surviving subsets.
        invalid = ~valid & np.isfinite(y)

        if invalid.any():
            ax.scatter(
                x[invalid], y[invalid],
                facecolors="none",
                edgecolors=color,
                marker=marker,
                s=85,
                linewidths=1.8,
                zorder=5
            )

    ax.axvline(
        1.0, color="gray",
        linestyle="--", linewidth=1, alpha=0.7
    )

    ax.set_xlabel(r"FoF linking-length factor ($b_h$)")
    ax.set_ylabel(ylabel)
    ax.set_xticks([0.8, 1.0, 1.2])
    ax.set_xlim(0.75, 1.25)
    ax.grid(alpha=0.2)

    ax.text(
        0.04, 0.94, panel,
        transform=ax.transAxes,
        fontweight="bold",
        va="top"
    )

    if column == "jaccard_pct":
        ax.set_ylim(-3, 108)
    elif column == "eccentricity":
        ax.set_ylim(0, 1)
    else:
        ax.set_ylim(bottom=0)

handles, labels = axes[0, 0].get_legend_handles_labels()

fig.legend(
    handles, labels,
    loc="upper center",
    ncol=3,
    frameon=False,
    bbox_to_anchor=(0.5, 0.99)
)

fig.tight_layout(rect=[0, 0, 1, 0.94])

fig.savefig(
    OUT / "fof_orbital_sensitivity.pdf",
    bbox_inches="tight"
)

fig.savefig(
    OUT / "fof_orbital_sensitivity.png",
    dpi=300,
    bbox_inches="tight"
)

plt.close(fig)

print("Figure saved successfully:")
print(OUT / "fof_orbital_sensitivity.pdf")
print(OUT / "fof_orbital_sensitivity.png")

