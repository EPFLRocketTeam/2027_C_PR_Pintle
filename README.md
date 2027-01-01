# Data-Driven Pintle Injector Design

Source code for the Fall 2026 endeavor to tame pintle injector design using data-driven methods (Project Weisshorn, B4 LOx/ethanol engine, EPFL Rocket Team — EE-589).

## Overview

This repository contains the automated workflow used to explore and design a double-row staggered-orifice pintle injector:

- **Parametric CAD generation** using the headless SALOME Python API
- **Automated HPC-scale CFD pipeline** built around the OpenFOAM solver `atomizationFoam` (hybrid VOF-to-Lagrangian)
- **Surrogate modeling and sensitivity analysis** (Spearman rank correlation, SVR, GPR, Random Forest)
- **Cold-flow experimental image processing** using Cellpose-SAM (`cpsam_v2`)

## Repository Layout

The main sensitivity analysis workflow follows this structure:

```text
Sensitivity_Analysis/
├── case_data3.csv
├── cases3/
│   ├── case_xxxx/          # Template OpenFOAM case directory
│   └── stl/                # Generated STL geometries
├── Functions/
│   ├── build_pintle_stl.py # Parametric SALOME STL generator
│   ├── lhs_fun.py          # LHS sampling & pre-validation
│   ├── post_fun.py         # Droplet extraction & spray metrics
│   └── run_fun.py          # Case setup & execution helpers
├── simulate_case.py        # Pipeline orchestrator (state.txt)
└── submit_analysis.run     # SLURM job submission script
```

## Setup & Requirements

### Python Environment
Install the Python dependencies into a virtual environment:

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

### OpenFOAM Solver Note
To reproduce Study 2 (and avoid duplicate Lagrangian droplet spawning), apply the `alpha0_` reset patch in `src/libAtomization/phaseCoupling/phaseCoupling.C` and recompile `atomizationFoam`, as documented in Appendix A of the report.

## Data Availability

- **Raw experimental spray images (~3 GB):** Too large to store directly in Git. Available here: [Raw Image Dataset](<PASTE_LINK_HERE>)
- **Full CFD simulation data:** Stored on the `/work/rocket-team/` filesystem on the EPFL SCITAS high-performance computing clusters (internal access required).

## Author

Cyril Xavier Giger — EPFL Rocket Team, Project Weisshorn