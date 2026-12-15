import os
import numpy as np
import pandas as pd
import h5py
from pathlib import Path

BASE = Path(os.environ.get("SPH_DATA_ROOT", "..")).resolve()
OUT = Path("results")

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

THRESHOLDS = [0.1, 0.2, 0.5]
MIN_N = 50

rows = []

for run, folder in RUNS.items():

    print(f"Processing {run}", flush=True)

    for step in range(0, 1501, 10):

        snap = f"{step:04d}"

        h5path = BASE / folder / f"impact.{snap}.h5"

        classpath = (
            OUT / "temporal" / run / snap /
            "particle_classes.npy"
        )

        classes = np.load(classpath).ravel()

        with h5py.File(h5path, "r") as f:
            m = f["m"][:].ravel()
            rho = f["rho"][:].ravel()
            u = f["e"][:].ravel()
            mat = f["material_type"][:].ravel()

        assert len(classes) == len(m)
        assert np.all(np.isin(mat, [0, 1]))
        assert np.all(np.isfinite(u))
        assert np.all(np.isfinite(rho))
        assert np.all(rho > 0)

        # Material-specific Tillotson parameters
        # Material 0: Iron
        # Material 1: Granite

        rho0 = np.where(mat == 0, 7800., 2680.)
        u_iv = np.where(mat == 0, 2.4e6, 3.5e6)
        u_cv = np.where(mat == 0, 8.67e6, 1.8e7)

        density_ratio = rho / rho0

        proxy = np.clip(
            (u - u_iv) / (u_cv - u_iv),
            0.0, 1.0
        )

        populations = {
            "Total_disk": np.isin(classes, [2, 3]),
            "Inner_disk": classes == 2,
            "Outer_disk": classes == 3
        }

        for name, disk in populations.items():

            N_disk = np.count_nonzero(disk)
            M_disk = np.sum(m[disk])

            for threshold in THRESHOLDS:

                selected = disk & (
                    density_ratio <= threshold
                )

                N_selected = np.count_nonzero(selected)
                M_selected = np.sum(m[selected])

                retained = (
                    100 * M_selected / M_disk
                    if M_disk > 0 else np.nan
                )

                delta_vap = np.nan

                if N_selected >= MIN_N and M_selected > 0:
                    delta_vap = (
                        np.sum(m[selected] * proxy[selected])
                        / M_selected
                    )

                rows.append({
                    "simulation": run,
                    "step": step,
                    "time_h": step * 100 / 3600,
                    "population": name,
                    "density_threshold": threshold,
                    "N_disk": N_disk,
                    "N_selected": N_selected,
                    "disk_mass_ML": M_disk / 7.347e22,
                    "selected_mass_ML": M_selected / 7.347e22,
                    "retained_mass_pct": retained,
                    "delta_vap": delta_vap
                })

    print(f"{run}: Completed", flush=True)

df = pd.DataFrame(rows)

df.to_csv(
    OUT / "vapor_proxy.csv",
    index=False
)

print("\nTotal rows:", len(df))
print("Valid proxy values:", df.delta_vap.notna().sum())

print("\nFinal total disk results:")

print(
    df[
        (df.step == 1500) &
        (df.population == "Total_disk")
    ][[
        "simulation",
        "density_threshold",
        "N_disk",
        "N_selected",
        "retained_mass_pct",
        "delta_vap"
    ]].to_string(index=False)
)
