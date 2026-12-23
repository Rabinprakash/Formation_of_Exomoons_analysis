# Formation of Exomoons

## Overview

This repository contains the computational analysis, numerical
configurations, processed data, and visualization scripts developed
for the Master's thesis on the formation of exomoons through
giant planetary impacts.

**Author:** Rabin Prakash Dahal  
**Degree:** MSc Astro and Particle Physics  
**University:** Eberhard Karls University of Tübingen  
**Supervisor:** Prof. Dr. Christoph Schäfer  
**Year:** 2026

## Simulation Setup

| Parameter | Value |
|---|---|
| Simulation method | Smoothed Particle Hydrodynamics (SPH) |
| Simulation code | miluphcuda |
| Nominal total mass | 8.96 × 10²⁵ kg |
| Projectile mass fraction | 0.33 |
| Impact velocity | Mutual escape velocity |
| Impact angles | 40°, 46°, 52°, 56°, 60°, 65°, 70° |
| Baseline particle count | 225,372 |
| Higher-resolution particle count | 1,057,026 |
| Simulation duration | 41.67 hours |
| Equation of state | Tillotson |
| Materials | Iron and granite |

## Analysis Methods

- Friends-of-Friends fragment identification
- Gravitational self-binding analysis
- Orbital parameter calculations
- Roche-limit and Hill-radius screening
- Mass and particle partitioning
- Temporal evolution of post-impact material
- Density sensitivity analysis
- Vaporization proxy analysis
- Angular momentum distribution
- Rotational diagnostics
- Numerical conservation analysis

## Main Results

Final screened moon candidates at 41.67 hours:

| Simulation | Candidates | Combined mass (Lunar masses) |
|---|---:|---:|
| LR40 | 0 | 0.000 |
| LR46 | 2 | 0.550 |
| LR52 | 12 | 8.879 |
| LR56 | 5 | 7.353 |
| LR60 | 4 | 7.140 |
| LR65 | 1 | 23.978 |
| LR70 | 1 | 12.878 |
| HR65 | 2 | 5.957 |

A total of 27 moon candidates satisfy the adopted screening criteria.
The baseline 65° configuration produces the most massive candidate.

## FoF Sensitivity Analysis

The sensitivity of moon candidate identification and orbital
properties is investigated for LR65 and HR65 using FoF
linking-length factors of 0.8, 1.0, and 1.2.

The analysis compares candidate masses, semi-major axes,
orbital periods, eccentricities, and particle membership
using the Jaccard index.

All three nominal candidates retain their original particles
at a linking-length factor of 1.2, with orbital period
variations below 0.7%. Reducing the factor to 0.8 introduces
substantial uncertainty in aggregate identification and
mass estimation.

Results and figures are available in `results/fof_sensitivity/`.

![FoF sensitivity analysis](results/fof_sensitivity/fof_orbital_sensitivity.png)
## Repository Structure

- `scripts/` — Analysis, visualization and SLURM scripts
- `tools/` — Friends-of-Friends C source files
- `results/` — Processed datasets and scientific figures
- `simulation_parameters/` — Archived simulation configurations
- `archive/` — Earlier exploratory analysis
- `requirements.txt` — Python dependencies

## Installation

Run commands from the repository root.

```bash
pip install -r requirements.txt
```

Compile the FoF tools using an HDF5-enabled C compiler:

```bash
for factor in 0.8 1.0 1.2; do
    h5cc -O2 tools/fof_${factor}.c \
    -o tools/fof_${factor} -lm
done
```

Configure the simulation data directory:

```bash
export SPH_DATA_ROOT=/path/to/simulation/data
```

The data directory should contain the original light_Collision
and huge_collision directory structures.

## Visualization

Selected figures can be generated from the included processed datasets:

```bash
python scripts/plot_mass_partitioning.py
python scripts/plot_temporal.py
python scripts/plot_vapor.py
```

## Data Availability and Reproducibility

Processed CSV datasets, scientific figures and archived simulation
configurations are included.

Raw HDF5 snapshots, intermediate particle classifications and
compiled executables are excluded due to storage requirements.

The complete analysis requires the original simulation data and
intermediate fragment membership files. End-to-end execution
from a fresh repository checkout has not been verified.

## Scientific Limitations

Moon candidates are not confirmed long-term stable satellites.
The vaporization diagnostic is an energy-based proxy rather than
an equilibrium vapor fraction.

Differences in numerical configurations limit the interpretation
of impact-angle and resolution dependence. The higher-resolution
simulation does not establish numerical convergence.

## Acknowledgements

This research was conducted at the University of Tübingen using
the BINAC2 high-performance computing infrastructure.

Upstream source:
https://github.com/christophmschaefer/miluphcuda

The adapted FoF tools use linking-length factors of
0.8, 1.0 and 1.2. The upstream GPL license is included
in the tools and simulation_parameters directories.
