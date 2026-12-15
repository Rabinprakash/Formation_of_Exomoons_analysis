import os
import sys
import gzip
import numpy as np
import pandas as pd
import h5py
from pathlib import Path
from scipy.spatial.distance import cdist

G = 6.67430e-11
ML = 7.347e22
RHO_REF = 2680.0

name = sys.argv[1]

BASE = Path(os.environ.get("SPH_DATA_ROOT", "..")).resolve()

if name == "HR65":
    INPUT = BASE / "huge_collision/impact_65_huge/result"
else:
    angle = name[2:]
    suffix = "200K" if angle in ["46", "60"] else "200k"
    INPUT = BASE / f"light_Collision/impact_{angle}_{suffix}/result"

OUT = Path("results/temporal") / name

classes = [
    "Primary",
    "Moon_candidates",
    "Inner_disk",
    "Outer_disk",
    "Distant_bound",
    "Unbound"
]

results = []

for step in range(0, 1501, 10):

    snap = f"{step:04d}"
    folder = OUT / snap

    with h5py.File(INPUT / f"impact.{snap}.h5", "r") as f:
        x = f["x"][:]
        v = f["v"][:]
        m = f["m"][:].ravel()
        rho = f["rho"][:].ravel()
        h = f["sml"][:].ravel()

    assert np.all(rho > 0)
    assert np.all(h > 0)

    frags = np.atleast_2d(
        np.loadtxt(folder / "fragments.out")
    )

    primary = frags[0]
    Mp = primary[6]
    xp = primary[:3]
    vp = primary[3:6]

    RH = 0.49 * 1.496e11 * (
        Mp/(3*1.98847e30)
    )**(1/3)

    RR = 2.44 * (
        3*Mp/(4*np.pi*RHO_REF)
    )**(1/3)

    labels = np.full(len(m), -1, dtype=np.int8)

    with gzip.open(
        folder / "membership.txt.gz", "rt"
    ) as f:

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
                Rp = (
                    3*np.sum(m[idx]/rho[idx])/(4*np.pi)
                )**(1/3)
                continue

            if N < 50 or frags[fid, 6] < 1e20:
                continue

            mi = m[idx]
            M = mi.sum()

            xc = np.average(x[idx], axis=0, weights=mi)
            vc = np.average(v[idx], axis=0, weights=mi)

            r = xc - xp
            vel = vc - vp
            R = np.linalg.norm(r)

            if R == 0:
                continue

            mu = G*(Mp+M)
            E = 0.5*np.dot(vel, vel) - mu/R

            if E >= 0:
                continue

            j = np.cross(r, vel)
            ecc = np.linalg.norm(
                np.cross(vel, j)/mu - r/R
            )

            a = -mu/(2*E)
            q = np.dot(j, j)/(mu*(1+ecc))
            apo = a*(1+ecc)

            density = M/np.sum(mi/rho[idx])

            RR_s = 2.44 * (
                3*Mp/(4*np.pi*density)
            )**(1/3)

            if q <= RR_s or apo >= RH:
                continue

            # Self-binding calculation
            xi = x[idx]
            vi = v[idx]
            hi = h[idx]

            T = 0.5*np.sum(
                mi*np.sum((vi-vc)**2, axis=1)
            )

            W = 0.0

            if N > 50000:
                print(
                    name, snap, "Large candidate:", N,
                    flush=True
                )

            # Limit temporary array memory
            chunk = min(256, max(1, 2000000//N))

            for start in range(0, N, chunk):

                end = min(start+chunk, N)

                d = cdist(xi[start:end], xi)
                hs = hi[start:end, None]

                phi = np.where(
                    d >= hs,
                    1.0/np.maximum(d, hs),
                    (3.0-(d/hs)**2)/(2.0*hs)
                )

                phi[
                    np.arange(end-start),
                    np.arange(start, end)
                ] = 0.0

                W -= 0.5*G*np.sum(
                    mi[start:end, None] *
                    mi[None, :] * phi
                )

            if T+W < 0:
                labels[idx] = 1

    # Classify remaining particles
    idx = np.where(labels == -1)[0]

    r = np.linalg.norm(x[idx]-xp, axis=1)

    energy = (
        0.5*np.sum((v[idx]-vp)**2, axis=1)
        - G*Mp/np.maximum(r, 1.0)
    )

    bound = energy < 0

    labels[idx[bound & (r < RR)]] = 2
    labels[idx[bound & (r >= RR) & (r < RH)]] = 3
    labels[idx[bound & (r >= RH)]] = 4
    labels[idx[~bound]] = 5

    assert np.all(labels >= 0)

    for k, category in enumerate(classes):

        mask = labels == k

        results.append({
            "simulation": name,
            "step": step,
            "time_h": step*100/3600,
            "class": category,
            "N": mask.sum(),
            "mass_ML": m[mask].sum()/ML,
            "mass_pct": 100*m[mask].sum()/m.sum(),
            "Rp_km": Rp/1000,
            "Roche_disk_Rp": RR/Rp
        })

    np.save(folder / "particle_classes.npy", labels)

    print(name, snap, "Completed", flush=True)

    pd.DataFrame(results).to_csv(
        OUT / "temporal_partitioning.csv",
        index=False
    )
