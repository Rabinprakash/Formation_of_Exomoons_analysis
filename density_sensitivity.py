import os
import numpy as np
import pandas as pd
import h5py
from pathlib import Path

BASE = Path(os.environ.get("SPH_DATA_ROOT", "..")).resolve()

thresholds = [0.0, 0.1, 0.2, 0.5]
results = []

for folder in sorted(Path("results").glob("*/fof_1.0")):

    name = folder.parent.name

    if name == "HR65":
        snapshot = BASE / "huge_collision/impact_65_huge/result/impact.1500.h5"
    else:
        angle = name[2:]
        suffix = "200K" if angle in ["46", "60"] else "200k"
        snapshot = BASE / f"light_Collision/impact_{angle}_{suffix}/result/impact.1500.h5"

    with h5py.File(snapshot, "r") as f:
        m = f["m"][:].ravel()
        rho = f["rho"][:].ravel()
        mat = f["material_type"][:].ravel()

    assert np.all(np.isin(mat, [0, 1]))
    assert np.all(rho > 0)

    rho0 = np.where(mat == 0, 7800.0, 2680.0)

    with open(folder / "membership.txt") as f:

        for line in f:

            if line.startswith("#") or not line.strip():
                continue

            data = np.fromstring(
                line, sep=" ", dtype=np.int64
            )

            fid, N = data[:2]
            idx = data[2:]

            if fid != 0 and N < 50:
                continue

            M_total = m[idx].sum()

            for threshold in thresholds:

                selected = idx[
                    rho[idx] >= threshold*rho0[idx]
                ]

                if len(selected) == 0:
                    continue

                M = m[selected].sum()
                V = np.sum(m[selected]/rho[selected])

                R = (3*V/(4*np.pi))**(1/3)
                density = M/V

                results.append({
                    "simulation": name,
                    "fragment": fid,
                    "threshold": threshold,
                    "N_selected": len(selected),
                    "mass_total_kg": M_total,
                    "mass_selected_kg": M,
                    "retained_mass_pct": 100*M/M_total,
                    "radius_km": R/1000,
                    "radius_REarth": R/6.371e6,
                    "density_kgm3": density
                })

    print(name, "Completed")

df = pd.DataFrame(results)

primary = df[df.fragment == 0][
    ["simulation", "threshold", "radius_km",
     "mass_total_kg"]
].rename(columns={
    "radius_km": "Rp_km",
    "mass_total_kg": "Mp_kg"
})

df = df.merge(primary, on=["simulation", "threshold"])

# Roche estimate using total primary mass
# and threshold-selected satellite density.

df["Roche_km"] = (
    2.44 * (
        3*df.Mp_kg /
        (4*np.pi*df.density_kgm3)
    )**(1/3) / 1000
)

df["Roche_Rp"] = df.Roche_km / df.Rp_km

df.loc[df.fragment == 0,
       ["Roche_km", "Roche_Rp"]] = np.nan

df.to_csv(
    "results/density_sensitivity.csv",
    index=False
)

print("\nPRIMARY REMNANT SENSITIVITY:\n")

print(df[df.fragment == 0][[
    "simulation",
    "threshold",
    "retained_mass_pct",
    "radius_km",
    "density_kgm3"
]].round(3).to_string(index=False))
