# topotherm examples

Each example folder is self-contained: inputs live in `data/`, and running a
script writes results to `results/` next to it. See
`docs/source/getting_started.rst` for the full description of the
optimization modes.

## Overview

| Example                   | Script       | Optimization mode | Model            |
| ------------------------- | ------------ | ----------------- | ---------------- |
| `single_design_period`    | `run.py`     | `forced`          | single time step |
| `single_design_period`    | `run_eco.py` | `economic`        | single time step |
| `multiple_design_periods` | `run.py`     | `forced`          | multiple time steps |

**Forced** requires every consumer to be connected; **Economic** lets the
model decide which consumers to connect, maximizing revenue minus costs.

## Run

```bash
cd examples/single_design_period
python run.py         # forced mode
python run_eco.py     # economic mode

cd ../multiple_design_periods
python run.py         # forced mode, multiple design periods
```

## Results layout

```
single_design_period/results/sts/
├── forced/        # written by run.py
└── economic/      # written by run_eco.py
multiple_design_periods/results/mts/
└── forced/        # written by run.py
```

Each run directory contains `model.mps`, `results.csv`, and the postprocessed
GeoPackages (`nodes.gpkg`, `edges.gpkg`, `built_nodes.gpkg`, `built_edges.gpkg`).

## Solver note

All scripts default to `SOLVER = "highs"` and pass it to `main(solver=SOLVER)`.
Install the backend with:

```bash
pip install highspy      # HiGHS (default)
pip install pyscipopt    # SCIP alternative
```

If the backend is missing, Pyomo raises an `ApplicationError` and the scripts
print an install hint before exiting. Switch solvers via the `SOLVER` constant.

## Generating inputs

`generating_inputs/from_gisfiles.py` converts raw GIS files (GeoPackage) into
the `nodes.gpkg` / `edges.gpkg` layout that the runners expect.
