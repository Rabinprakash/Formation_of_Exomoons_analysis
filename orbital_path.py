import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from pathlib import Path

df = pd.read_csv("results/screened_candidates.csv")
out = Path("results/orbital_plots")
out.mkdir(exist_ok=True)

theta = np.linspace(0, 2*np.pi, 1000)

for name, group in df.groupby("simulation"):

    fig, ax = plt.subplots(figsize=(10, 8))

    ax.add_patch(Circle(
        (0, 0), 1,
        color="royalblue",
        label="Primary planet"
    ))

    for _, row in group.iterrows():

        a = row.a_Rp
        e = row.eccentricity
        fid = int(row.fragment)

        r = a*(1-e**2)/(1+e*np.cos(theta))

        line, = ax.plot(
            r*np.cos(theta),
            r*np.sin(theta),
            lw=1.8,
            label=f"F{fid}: {row.mass_ML:.2f} $M_L$, e={e:.3f}"
        )

        # Candidate-specific Roche limit
        ax.add_patch(Circle(
            (0, 0), row.Roche_Rp,
            fill=False,
            linestyle="--",
            linewidth=1.5,
            color=line.get_color(),
            alpha=0.8,
            label=f"F{fid} Roche limit: {row.Roche_Rp:.2f} $R_p$"
        ))

    ax.set_aspect("equal")
    ax.autoscale_view()

    ax.set_xlabel(r"$x/R_p$", fontsize=13)
    ax.set_ylabel(r"$y/R_p$", fontsize=13)

    ax.set_title(
        f"{name}: Final-snapshot osculating orbits",
        fontsize=14
    )

    ax.legend(
        fontsize=8,
        loc="upper left",
        bbox_to_anchor=(1.02, 1)
    )

    ax.grid(alpha=0.2)

    fig.tight_layout()

    fig.savefig(
        out/f"{name}_orbits.pdf",
        bbox_inches="tight"
    )

    fig.savefig(
        out/f"{name}_orbits.png",
        dpi=300,
        bbox_inches="tight"
    )

    plt.close(fig)
    print(f"Completed {name}")

