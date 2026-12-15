import os
import numpy as np
import pandas as pd
import h5py
from pathlib import Path

BASE = Path(os.environ.get("SPH_DATA_ROOT", "..")).resolve()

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
        m = f["m"][:]
        rho = f["rho"][:]

    frags = np.loadtxt(folder / "fragments.out")
    seen = np.zeros(len(m), dtype=bool)

    with open(folder / "membership.txt") as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue

            data = np.fromstring(line, sep=" ", dtype=np.int64)
            fid, N = data[:2]
            idx = data[2:]

            assert len(idx) == N
            assert np.all((idx >= 0) & (idx < len(m)))
            assert len(np.unique(idx)) == N
            assert not seen[idx].any()

            seen[idx] = True

            M = m[idx].sum()
            assert np.isclose(M, frags[fid, 6], rtol=1e-6)

            if fid != 0 and N < 50:
                continue

            assert np.all(rho[idx] > 0)

            V = np.sum(m[idx] / rho[idx])
            R = (3*V/(4*np.pi))**(1/3)
            density = M/V

            if fid == 0:
                Rp = R
                rhop = density
                Mp = M

            roche = 2.44*Rp*(rhop/density)**(1/3)
            hill = 1.496e11*(Mp/(3*1.98847e30))**(1/3)

            results.append({
                "simulation": name,
                "fragment": fid,
                "N": N,
                "mass_kg": M,
                "radius_km": R/1000,
                "radius_REarth": R/6.371e6,
                "density_kgm3": density,
                "Roche_km": roche/1000 if fid != 0 else np.nan,
                "Roche_Rp": roche/Rp if fid != 0 else np.nan,
                "Hill_049_Rp": 0.49*hill/Rp
            })

    assert seen.all()
    print(name, "Membership verified")

df = pd.DataFrame(results)
df.to_csv("results/radius_density.csv", index=False)

print("\nPRIMARY REMNANTS:")
print(df[df.fragment == 0].to_string(index=False))
