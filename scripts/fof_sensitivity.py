import numpy as np
import pandas as pd
import h5py
from pathlib import Path

BASE = Path("/pfs/10/project/bw16g002/Rabin/New_Moon")
R_REF = 1.21e7
ML = 7.342e22
FACTORS = ["0.8", "1.0", "1.2"]

rows = []
matches = []
primary = []

for sim in ["LR65", "HR65"]:

    if sim == "HR65":
        snapshot = BASE / "huge_collision/impact_65_huge/result/impact.1500.h5"
    else:
        snapshot = BASE / "light_Collision/impact_65_200k/result/impact.1500.h5"

    with h5py.File(snapshot, "r") as f:
        m = f["m"][:].ravel()
        rho = f["rho"][:].ravel()

    labels = {}
    tables = {}

    for factor in FACTORS:

        folder = Path("results") / sim / f"fof_{factor}"
        frags = np.loadtxt(folder / "fragments.out")
        df = pd.read_csv(folder / "self_binding_results.csv")

        lab = np.full(len(m), -1, dtype=int)
        properties = {}

        with open(folder / "membership.txt") as f:
            for line in f:
                if line.startswith("#") or not line.strip():
                    continue

                data = np.fromstring(line, sep=" ", dtype=np.int64)
                fid, N = data[:2]
                idx = data[2:]

                assert len(idx) == N
                assert len(np.unique(idx)) == N
                assert np.all((idx >= 0) & (idx < len(m)))
                assert np.all(lab[idx] == -1)

                lab[idx] = fid

                M = m[idx].sum()
                assert np.isclose(M, frags[fid, 6], rtol=1e-6)

                if fid != 0 and N < 50:
                    continue

                assert np.all(rho[idx] > 0)

                V = np.sum(m[idx] / rho[idx])
                R = (3 * V / (4 * np.pi))**(1/3)

                properties[fid] = (M, R, M/V)

        assert np.all(lab >= 0)

        labels[factor] = lab

        Mp, Rp, rhop = properties[0]

        hill = 0.49 * 1.496e11 * (
            Mp / (3 * 1.98847e30)
        )**(1/3)

        primary.append({
            "simulation": sim,
            "fof_factor": factor,
            "primary_mass_ML": Mp/ML,
            "Rp_km": Rp/1000,
            "density_kgm3": rhop
        })

        records = []

        for _, row in df.iterrows():

            fid = int(row.fragment)

            if fid == 0 or row.N < 50:
                continue

            M, R, density = properties[fid]

            # Recover physical distances from the
            # original provisional normalization.
            a = row.a_Rp * R_REF
            q = row.q_Rp * R_REF
            e = row.eccentricity
            apo = a * (1 + e)

            roche = 2.44 * Rp * (rhop/density)**(1/3)

            bound = bool(
                row.self_bound and row.orbit_bound
                and a > 0 and 0 <= e < 1
            )

            roche_pass = bool(bound and q > roche)
            hill_pass = bool(bound and apo < hill)

            record = {
                "simulation": sim,
                "fof_factor": factor,
                "fragment": fid,
                "N": int(row.N),
                "mass_ML": row.mass_ML,
                "Rp_km": Rp/1000,
                "a_km": a/1000,
                "a_Rp": a/Rp,
                "eccentricity": e,
                "period_h": row.period_h,
                "q_Rp": q/Rp,
                "Roche_Rp": roche/Rp,
                "apo_Rp": apo/Rp,
                "Hill_049_Rp": hill/Rp,
                "T_over_absW": row.T_over_absW,
                "self_bound": row.self_bound,
                "orbit_bound": row.orbit_bound,
                "Roche_pass": roche_pass,
                "Hill_pass": hill_pass,
                "screened": (
                    bound and roche_pass and hill_pass
                    and M >= 1e20
                )
            }

            records.append(record)
            rows.append(record)

        tables[factor] = pd.DataFrame(records)

    # Match nominal screened candidates by particle overlap.
    nominal = tables["1.0"]
    nominal = nominal[nominal.screened]

    for _, ref in nominal.iterrows():

        fid = int(ref.fragment)
        mask = labels["1.0"] == fid
        Nref = mask.sum()

        for factor in FACTORS:

            lab = labels[factor]

            ids, counts = np.unique(
                lab[mask], return_counts=True
            )

            best = int(ids[np.argmax(counts)])
            overlap = int(counts.max())
            Nmatch = int(np.sum(lab == best))

            retention = overlap/Nref
            purity = overlap/Nmatch
            jaccard = overlap/(Nref + Nmatch - overlap)

            match = tables[factor]
            match = match[match.fragment == best]

            record = {
                "simulation": sim,
                "reference_fragment": fid,
                "fof_factor": factor,
                "matched_fragment": best,
                "N_reference": Nref,
                "N_matched": Nmatch,
                "overlap": overlap,
                "retention_pct": 100*retention,
                "purity_pct": 100*purity,
                "jaccard_pct": 100*jaccard,
                "identity_pass": (
                    retention >= 0.5 and purity >= 0.5
                )
            }

            for col in [
                "mass_ML", "a_km", "a_Rp",
                "eccentricity", "period_h", "screened"
            ]:
                record[col] = (
                    match.iloc[0][col]
                    if not match.empty else np.nan
                )

            matches.append(record)

out = Path("results/fof_sensitivity")
out.mkdir(parents=True, exist_ok=True)

df = pd.DataFrame(rows)
df.to_csv(out / "all_fragments.csv", index=False)

screened = df[df.screened]
screened.to_csv(out / "screened_candidates.csv", index=False)

pd.DataFrame(primary).to_csv(
    out / "primary_properties.csv", index=False
)

matched = pd.DataFrame(matches)
matched.to_csv(out / "membership_overlap.csv", index=False)

print("\nPRIMARY PROPERTIES:")
print(pd.DataFrame(primary).round(4).to_string(index=False))

print("\nSCREENED CANDIDATES:")
print(screened[[
    "simulation", "fof_factor", "fragment",
    "N", "mass_ML", "a_Rp", "eccentricity", "period_h"
]].round(4).to_string(index=False))

print("\nMEMBERSHIP OVERLAP:")
print(matched.round(4).to_string(index=False))

