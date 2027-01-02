# Data-Driven Pintle Injector Design

Source code for the Fall 2026 endeavor to tame pintle injector design using data-driven methods (Project Weisshorn, B4 LOx/ethanol engine, EPFL Rocket Team — EE-589).

The report is available here: [2027_C_PR_Pintle_Report](https://drive.google.com/drive/folders/1EHiZoy6MxPbdCG6Vw9ZgrwbhYMiKNAD9?usp=sharing)

<sub>Note that currently the code is a bit of a mess (it is also not planned to clean this up due to to time constraints :( ) and contains still a lot of things that I tried and that didn't work out as I had hoped. I think the most important file is Manual_Design.py. If you have any questions please do not hesitate to contact me!</sub>

## Overview

This repository contains the automated workflow used to explore and design a double-row staggered-orifice pintle injector:

- **Manual design script** probably the most useful script here, is setup for the design of the pintle of B4
- **Parametric CAD generation** using the headless SALOME Python API -> you will have to download and set it up!
- **Automated HPC-scale CFD pipeline** built around the OpenFOAM solver `atomizationFoam` (hybrid VOF-to-Lagrangian)
- **Surrogate modeling and sensitivity analysis** (Spearman rank correlation, SVR, GPR, Random Forest and a whole bunch of other stuff which is not really justified with the quality of the surrogate models)
- **Cold-flow experimental image processing** using Cellpose-SAM (`cpsam_v2`)
- **OpenFOAM_Testing** maybe skip this directory - it just contains tests that are absolutely no longer up to date and is even messier than the rest.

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

- **Raw experimental spray images (~3 GB):** Too large to store directly in Git. Available here: [Raw Image Dataset](https://drive.google.com/drive/folders/1EHiZoy6MxPbdCG6Vw9ZgrwbhYMiKNAD9?usp=sharing)
- **Full CFD simulation data:** Stored on the `/work/rocket-team/` filesystem on the EPFL SCITAS high-performance computing clusters (internal access required).

## Author

Cyril Xavier Giger — EPFL Rocket Team, Project Weisshorn