import numpy as np
import pandas as pd

df = pd.read_csv("results/temporal_orbits.csv")

results = []

for (name, fid), g in df.groupby(
        ["simulation", "candidate"]):

    g = g.sort_values("time_h")

    t = g.time_h.to_numpy()
    r = g.r_km.to_numpy()
    vr = g.radial_velocity.to_numpy()

    passages = []

    for i in range(1, len(g)-1):

        if (vr[i-1] < 0 and vr[i+1] > 0
                and r[i] <= r[i-1]
                and r[i] < r[i+1]):

            passages.append(t[i])

    final = g.iloc[-1]

    results.append({
        "Simulation": name,
        "Candidate": fid,
        "Mass_ML": final.mass_ML,
        "Eccentricity": final.eccentricity,
        "Period_h": final.period_h,
        "Tracking_start_h": t[0],
        "Tracking_duration_h": t[-1]-t[0],
        "Periapsis_passages": len(passages),
        "Passage_times_h": ", ".join(
            f"{x:.2f}" for x in passages
        )
    })

summary = pd.DataFrame(results)

summary.to_csv(
    "results/orbital_period_summary.csv",
    index=False
)

print(summary.round(3).to_string(index=False))
