import sys
import os
snapshot = sys.argv[1]
os.chdir(sys.argv[2])
import numpy as np
import h5py
import pandas as pd
from scipy.spatial.distance import cdist

G = 6.67430e-11
M_MOON = 7.347e22
R_PLANET = 1.21e7  # provisional reference radius
MIN_MASS = 1e20

with h5py.File(snapshot, "r") as f:
    x = f["x"][:]
    v = f["v"][:]
    m = f["m"][:]
    h = f["sml"][:]

frags = np.loadtxt("fragments.out")
primary = frags[0]
Mp = primary[6]

results = []

with open("membership.txt") as f:
    for line in f:
        if line.startswith("#"):
            continue

        data = np.fromstring(line, sep=" ", dtype=np.int64)
        fid, N = data[:2]
        idx = data[2:]

        if fid == 0 or frags[fid, 6] < MIN_MASS or N < 2:
            continue

        assert len(idx) == N

        mi = m[idx]
        xi = x[idx]
        vi = v[idx]
        hi = h[idx]
        M = mi.sum()

        assert np.isclose(M, frags[fid, 6], rtol=1e-6)

        xc = np.average(xi, axis=0, weights=mi)
        vc = np.average(vi, axis=0, weights=mi)

        # Internal kinetic energy
        T = 0.5 * np.sum(mi * np.sum((vi-vc)**2, axis=1))

        # Gravitational potential energy
        # Consistent with constant-h gravitational softening
        W = 0.0

        for start in range(0, N, 256):
            end = min(start + 256, N)

            d = cdist(xi[start:end], xi)
            hs = hi[start:end, None]

            phi = np.where(
                d >= hs,
                1.0 / np.maximum(d, hs),
                (3.0 - (d/hs)**2) / (2.0*hs)
            )

            phi[np.arange(end-start),
                np.arange(start, end)] = 0.0

            W -= 0.5 * G * np.sum(
                mi[start:end, None] * mi[None, :] * phi
            )

        # Orbital parameters relative to primary
        r = xc - primary[:3]
        vel = vc - primary[3:6]

        R = np.linalg.norm(r)
        mu = G * (Mp + M)

        Eorb = 0.5*np.dot(vel, vel) - mu/R

        j = np.cross(r, vel)
        ecc = np.linalg.norm(
            np.cross(vel, j)/mu - r/R
        )

        q = np.dot(j, j)/(mu*(1+ecc))

        a = np.nan
        period = np.nan

        if Eorb < 0:
            a = -mu/(2*Eorb)
            period = 2*np.pi*np.sqrt(a**3/mu)/3600

        results.append({
            "fragment": fid,
            "N": N,
            "mass_ML": M/M_MOON,
            "T_J": T,
            "W_J": W,
            "T_plus_W_J": T+W,
            "T_over_absW": T/abs(W),
            "self_bound": T+W < 0,
            "orbital_energy_Jkg": Eorb,
            "orbit_bound": Eorb < 0,
            "r_Rp": R/R_PLANET,
            "a_Rp": a/R_PLANET,
            "eccentricity": ecc,
            "q_Rp": q/R_PLANET,
            "period_h": period
        })

df = pd.DataFrame(results)
df.to_csv("self_binding_results.csv", index=False)

print(df.head(20).to_string(index=False))

print("\nSELF-BOUND AND ORBITALLY BOUND CANDIDATES:")
print(df[df.self_bound & df.orbit_bound].to_string(index=False))

