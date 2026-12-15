import os
import numpy as np
import pandas as pd
import h5py
from pathlib import Path

G = 6.67430e-11
M_MOON = 7.347e22
RHO_REF = 2680.0

BASE = Path(os.environ.get("SPH_DATA_ROOT", "..")).resolve()

candidates = pd.read_csv("results/screened_candidates.csv")
radii = pd.read_csv("results/radius_density.csv")

classes = [
    "Primary",
    "Moon_candidates",
    "Inner_disk",
    "Outer_disk",
    "Distant_bound",
    "Unbound"
]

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
        x = f["x"][:]
        v = f["v"][:]
        m = f["m"][:].ravel()

    labels = np.full(len(m), -1, dtype=np.int8)

    selected = set(
        candidates.loc[
            candidates.simulation == name, "fragment"
        ].astype(int)
    )

    primary = radii[
        (radii.simulation == name) &
        (radii.fragment == 0)
    ].iloc[0]

    Mp = primary.mass_kg
    Rp = primary.radius_km * 1000
    RH = primary.Hill_049_Rp * Rp

    RR = 2.44 * (
        3*Mp/(4*np.pi*RHO_REF)
    )**(1/3)

    fragments = np.loadtxt(folder / "fragments.out")

    xp = fragments[0, :3]
    vp = fragments[0, 3:6]

    with open(folder / "membership.txt") as f:

        for line in f:

            if line.startswith("#") or not line.strip():
                continue

            data = np.fromstring(
                line, sep=" ", dtype=np.int64
            )

            fid, N = data[:2]
            idx = data[2:]

            assert len(idx) == N

            if fid == 0:
                labels[idx] = 0

            elif fid in selected:
                labels[idx] = 1

    # Classify remaining particles individually.

    idx = np.where(labels == -1)[0]

    r = np.linalg.norm(x[idx] - xp, axis=1)
    speed2 = np.sum((v[idx] - vp)**2, axis=1)

    energy = 0.5*speed2 - G*Mp/np.maximum(r, 1.0)

    bound = energy < 0

    labels[idx[bound & (r < RR)]] = 2

    labels[idx[
        bound & (r >= RR) & (r < RH)
    ]] = 3

    labels[idx[bound & (r >= RH)]] = 4

    labels[idx[~bound]] = 5

    assert np.all(labels >= 0)

    total_mass = m.sum()

    for k, category in enumerate(classes):

        mask = labels == k
        mass = m[mask].sum()

        results.append({
            "simulation": name,
            "class": category,
            "N": mask.sum(),
            "particle_pct": 100*mask.sum()/len(m),
            "mass_kg": mass,
            "mass_ML": mass/M_MOON,
            "mass_pct": 100*mass/total_mass,
            "Roche_disk_Rp": RR/Rp
        })

    # Save classification for subsequent vapor analysis.
    np.save(folder / "particle_classes.npy", labels)

    print(name, "Completed")

df = pd.DataFrame(results)

df.to_csv("results/mass_partitioning.csv", index=False)

print("\nMASS PARTITIONING [Lunar masses]:\n")

print(df.pivot(
    index="simulation",
    columns="class",
    values="mass_ML"
)[classes].round(3).to_string())

print("\nPARTICLE PARTITIONING:\n")

print(df.pivot(
    index="simulation",
    columns="class",
    values="N"
)[classes].to_string())

print("\nMASS CLOSURE [%]:\n")

print(df.groupby("simulation").mass_pct.sum())
