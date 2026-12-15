import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

df = pd.read_csv("results/vapor_proxy.csv")

OUT = Path("results/vapor_plots")
OUT.mkdir(exist_ok=True)

d = df[df.population == "Total_disk"]

fig, axes = plt.subplots(3, 1, figsize=(10, 11),
                         sharex=True)

for ax, threshold in zip(axes, [0.1, 0.2, 0.5]):

    subset = d[d.density_threshold == threshold]

    for run, g in subset.groupby("simulation"):
        g = g.sort_values("time_h")

        ax.plot(g.time_h, g.delta_vap,
                label=run, lw=1.5)

    ax.set_ylabel(r"$\delta_{\mathrm{vap}}$")
    ax.set_title(
        rf"$\rho/\rho_0 \leq {threshold}$"
    )
    ax.set_ylim(-0.02, 1.05)
    ax.grid(alpha=0.2)

axes[0].legend(ncol=4, fontsize=9)
axes[-1].set_xlabel("Simulation time [h]")

fig.tight_layout()
fig.savefig(OUT / "vapor_density_sensitivity.pdf")
plt.close(fig)

# Statistical coverage at threshold 0.5

fig, axes = plt.subplots(2, 1, figsize=(10, 8),
                         sharex=True)

d05 = d[d.density_threshold == 0.5]

for run, g in d05.groupby("simulation"):

    g = g.sort_values("time_h")

    axes[0].plot(
        g.time_h, g.N_selected,
        label=run
    )

    axes[1].plot(
        g.time_h, g.retained_mass_pct,
        label=run
    )

axes[0].set_yscale("symlog", linthresh=1)
axes[0].axhline(50, color="black", ls="--")
axes[0].set_ylabel("Selected particle count")
axes[0].legend(ncol=4, fontsize=9)

axes[1].set_ylabel("Selected disk mass [%]")
axes[1].set_xlabel("Simulation time [h]")

for ax in axes:
    ax.grid(alpha=0.2)

fig.tight_layout()
fig.savefig(OUT / "vapor_statistical_coverage.pdf")
plt.close(fig)

print("Both figures completed.")
