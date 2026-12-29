# topotherm examples

Each example folder is self-contained. Inputs are in `data/`, and running a
script writes outputs to `results/`. See
`docs/source/getting_started.rst` for the description of the
optimization modes.

## Overview

| Example                   | Script   | Optimization mode                | Model               |
| ------------------------- | -------- | -------------------------------- | ------------------- |
| `single_design_period`    | `run.py` | `forced` (or `economic` via `MODE`) | single time step    |
| `multiple_design_periods` | `run.py` | `forced` (or `economic` via `MODE`) | multiple time steps |

**Forced** requires every consumer to be connected.
**Economic** lets the model decide which consumers to connect, maximizing
revenue minus costs. To run in economic mode, set `MODE = "economic"` in
`run.py` and adjust `settings.economics.heat_price` as needed.

## Running the examples

```bash
cd examples/single_design_period
python run.py         # single design period

cd ../multiple_design_periods
python run.py         # multiple design periods
```

## Results layout

```
single_design_period/results/
└── forced/        # written by run.py
multiple_design_periods/results/
└── forced/        # written by run.py
```

Each run directory contains `model.mps`, `results.csv`, and the postprocessed
GeoPackages (`nodes.gpkg`, `edges.gpkg`, `built_nodes.gpkg`, `built_edges.gpkg`).

## Solver note

All scripts default to `SOLVER = "highs"` (`highspy` is installed by default) and pass it to `main(solver=SOLVER)`.
To use an alternative open-source solver such as SCIP:

```bash
pip install pyscipopt    # SCIP alternative
```

If the backend is missing, Pyomo raises an `ApplicationError` and the scripts
print an install hint before exiting. Switch solvers via the `SOLVER` constant.

## Generating inputs

`generating_inputs/from_gisfiles.py` converts raw GIS files (GeoPackage) into
the `nodes.gpkg` / `edges.gpkg` layout that the runners expect.
