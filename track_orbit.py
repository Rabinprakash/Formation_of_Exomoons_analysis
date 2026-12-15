import numpy as np
import pandas as pd
import gzip
from pathlib import Path

G = 6.67430e-11
ML = 7.347e22

targets = {
    "LR46": [1],
    "LR52": [1],
    "LR56": [1],
    "LR60": [3],
    "LR65": [1],
    "LR70": [1],
    "HR65": [2, 9]
}

def read_membership(path):
    groups = {}
    with gzip.open(path, "rt") as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            data = np.fromstring(line, dtype=np.int64, sep=" ")
            fid, n = data[:2]
            groups[int(fid)] = data[2:]
    return groups

results = []

for name, candidates in targets.items():

    base = Path("results/temporal") / name
    final = read_membership(base/"1500/membership.txt.gz")

    for candidate in candidates:

        previous = final[candidate]
        rows = []

        for step in range(1500, -1, -10):

            folder = base / f"{step:04d}"

            groups = read_membership(
                folder/"membership.txt.gz"
            )

            best_id = None
            best_overlap = 0

            for fid, idx in groups.items():

                if fid == 0 or len(idx) < 50:
                    continue

                overlap = np.intersect1d(
                    previous, idx, assume_unique=True
                ).size

                if overlap > best_overlap:
                    best_overlap = overlap
                    best_id = fid

            if best_id is None:
                break

            idx = groups[best_id]

            retention = best_overlap / len(previous)
            purity = best_overlap / len(idx)

            if retention < 0.5 or purity < 0.5:
                break

            fragments = np.loadtxt(
                folder/"fragments.out", ndmin=2
            )

            primary = fragments[0]
            moon = fragments[best_id]

            Mp = primary[6]
            Ms = moon[6]

            r = moon[:3] - primary[:3]
            v = moon[3:6] - primary[3:6]

            R = np.linalg.norm(r)
            mu = G*(Mp + Ms)

            E = 0.5*np.dot(v, v) - mu/R

            h = np.cross(r, v)
            e = np.linalg.norm(
                np.cross(v, h)/mu - r/R
            )

            q = np.dot(h, h)/(mu*(1+e))

            a = -mu/(2*E) if E < 0 else np.nan

            P = (
                2*np.pi*np.sqrt(a**3/mu)/3600
                if E < 0 else np.nan
            )

            rows.append({
                "simulation": name,
                "candidate": candidate,
                "fragment": best_id,
                "time_h": step*100/3600,
                "N": len(idx),
                "mass_ML": Ms/ML,
                "a_km": a/1000,
                "eccentricity": e,
                "q_km": q/1000,
                "r_km": R/1000,
                "period_h": P,
                "radial_velocity": np.dot(r,v)/R,
                "retention": retention,
                "purity": purity
            })

            previous = idx

        results.extend(rows)

        print(name, "Candidate", candidate,
              "Tracked snapshots:", len(rows))

df = pd.DataFrame(results)

df = df.sort_values(
    ["simulation", "candidate", "time_h"]
)

df.to_csv("results/temporal_orbits.csv", index=False)

print("Saved results/temporal_orbits.csv")
