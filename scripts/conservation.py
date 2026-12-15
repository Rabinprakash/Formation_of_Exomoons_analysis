import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path

OUT = Path("results/conservation_plots")
OUT.mkdir(parents=True, exist_ok=True)

BASE = Path(os.environ.get("SPH_DATA_ROOT", "..")).resolve()

runs = {
    f"LR{a}": BASE / Path(
        f"light_Collision/impact_{a}_"
        f"{'200K' if a in [46,60] else '200k'}"
    )
    for a in [40,46,52,56,60,65,70]
}

runs["HR65"] = BASE / Path("huge_collision/impact_65_huge")

summary = []
profiles = {}

for name, folder in runs.items():

    raw = np.loadtxt(folder / "conserved_quantities.log")
    assert raw.shape[1] == 22

    df = pd.DataFrame(raw)
    df = df[df[0].between(0, 150000)]

    duplicates = df[0].duplicated().sum()

    df = df.drop_duplicates(subset=0, keep="last")
    df = df.sort_values(0)
    data = df.to_numpy()

    assert np.isfinite(data).all()
    assert data[0,0] == 0
    assert data[-1,0] == 150000

    t = data[:,0] / 3600
    M = data[:,4]
    E = data[:,5:8].sum(axis=1)
    P = data[:,9:12]
    L_origin = data[:,13:16]
    Xcom = data[:,16:19]

    # Angular momentum in the centre-of-mass frame
    L = L_origin - np.cross(Xcom, P)

    Vcom = P / M[:,None]

    dE = 100 * (E-E[0]) / abs(E[0])
    dL = 100 * np.linalg.norm(
        L-L[0], axis=1
    ) / np.linalg.norm(L[0])

    dP = np.linalg.norm(P-P[0], axis=1)
    dM = 100 * (M-M[0]) / M[0]
    dV = np.linalg.norm(Vcom-Vcom[0], axis=1)

    profiles[name] = (t, dE, dL, dP, dM)

    pd.DataFrame({
        "Time_h": t,
        "Mass_kg": M,
        "Total_Energy_J": E,
        "Energy_error_pct": dE,
        "Angular_momentum_error_pct": dL,
        "Linear_momentum_deviation": dP,
        "Mass_error_pct": dM,
        "COM_velocity_drift_m_s": dV
    }).to_csv(OUT / f"{name}_conservation.csv", index=False)

    summary.append({
        "Simulation": name,
        "Particles": int(data[0,1]),
        "Timestamps": len(t),
        "Duplicates_removed": duplicates,
        "E_max_pct": np.max(abs(dE)),
        "E_final_pct": dE[-1],
        "L_max_pct": np.max(dL),
        "L_final_pct": dL[-1],
        "P_max": np.max(dP),
        "P_final": dP[-1],
        "M_max_pct": np.max(abs(dM)),
        "Vcom_max": np.max(dV),
        "Vcom_final": dV[-1]
    })

def make_plot(names, filename):

    fig, axes = plt.subplots(
        2, 2, figsize=(12,8), sharex=True
    )

    titles = [
        "(a) Energy conservation",
        "(b) Angular momentum conservation",
        "(c) Linear momentum conservation",
        "(d) Mass conservation"
    ]

    labels = [
        r"$\Delta E/|E_0|$ [%]",
        r"$|\Delta\mathbf{L}_{CM}|/|\mathbf{L}_{CM,0}|$ [%]",
        r"$|\Delta\mathbf{P}|$ [kg m/s]",
        r"$\Delta M/M_0$ [%]"
    ]

    for name in names:
        t, *values = profiles[name]

        for ax, y in zip(axes.flat, values):
            ax.plot(t, y, label=name, linewidth=1.5)

    for ax, title, label in zip(axes.flat, titles, labels):
        ax.set_title(title)
        ax.set_ylabel(label)
        ax.axhline(0, color="gray", linestyle="--", alpha=0.5)
        ax.grid(alpha=0.2)
        ax.set_xlim(0, 150000/3600)

    for ax in axes[1]:
        ax.set_xlabel("Simulation time [h]")

    handles, legend = axes[0,0].get_legend_handles_labels()
    fig.legend(handles, legend, loc="upper center",
               ncol=len(names))

    fig.tight_layout(rect=[0,0,1,0.94])
    fig.savefig(OUT / filename, bbox_inches="tight")
    plt.close(fig)

make_plot(
    [n for n in runs if n.startswith("LR")],
    "combined_conservation.pdf"
)

make_plot(
    ["HR65"],
    "HR65_combined_conservation_final.pdf"
)

summary = pd.DataFrame(summary)
summary.to_csv(OUT / "conservation_summary.csv",
               index=False)

print(summary.to_string(index=False))
print("\nAll conservation diagnostics completed.")

