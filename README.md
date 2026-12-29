# topotherm

[![CI](https://github.com/jylambert/topotherm/actions/workflows/python-package.yml/badge.svg)](https://github.com/jylambert/topotherm/actions/workflows/python-package.yml)
[![Docs](https://img.shields.io/readthedocs/topotherm/latest)](https://topotherm.readthedocs.io/en/latest/)
[![Python](https://img.shields.io/badge/python-3.11%E2%80%933.15-blue)](https://github.com/jylambert/topotherm)
[![License: MIT](https://img.shields.io/badge/license-MIT-green)](LICENSE)
[![DOI](https://img.shields.io/badge/DOI-10.1016%2Fj.energy.2024.132885-blue)](https://doi.org/10.1016/j.energy.2024.132885)

topotherm is a pyomo-based open-source optimization model for
district heating network design.

## Contents

- [topotherm](#topotherm)
  - [Contents](#contents)
  - [Overview](#overview)
    - [Features](#features)
    - [Why should I use this?](#why-should-i-use-this)
    - [How to cite](#how-to-cite)
  - [Install](#install)
    - [Requirements](#requirements)
    - [Get the Code](#get-the-code)
    - [Install the required Python packages](#install-the-required-python-packages)
    - [Anaconda](#anaconda)
    - [Pixi](#pixi)
    - [Docker](#docker)
    - [Solver](#solver)
      - [Gurobi](#gurobi)
      - [Open-source Alternatives](#open-source-alternatives)
  - [Usage](#usage)
  - [Documentation](#documentation)
  - [Contribute](#contribute)
  - [Tests](#tests)
  - [License](#license)

## Overview

topotherm is a pyomo-based mixed-integer linear programming district heating
network design model which scales well into larger districts for single
and multiple time steps.
It has been benchmarked against multiple other open-source models in a
publication available at:

>  Lambert, Jerry and Ceruti, Amedeo and Spliethoff, Hartmut, Benchmark of Mixed-Integer Linear Programming Formulations for District Heating Network Design. Energy, Volume 308, 2024, 132885, ISSN 0360-5442, https://doi.org/10.1016/j.energy.2024.132885

### Features

* Import functions from GIS files and geopandas.GeoDataFrames.
* Thermo-hydraulic precalculation models for district heating pipes.
* Single time-step topology and piping optimization.
  * Multiple time-steps version additionally includes operation with variable
  heating demands.
  * Greenfield optimization
  * Existing networks and multi-period expansion available as closed source for now [8. December 2026]. Contact the development team at <mailto:info@topotherm.com> for further information.
* Forced and economic expansion of the district heating network to consumers.
* Supports all solvers of pyomo

### Why should I use this?

Topotherm has the best scaling properties of multiple open-source models and
has been benchmarked and validated.

### How to cite

If you use topotherm, please cite:

>  Lambert, Jerry and Ceruti, Amedeo and Spliethoff, Hartmut, Benchmark of Mixed-Integer Linear Programming Formulations for District Heating Network Design. Energy, Volume 308, 2024, 132885, ISSN 0360-5442, https://doi.org/10.1016/j.energy.2024.132885

## Install

### Requirements

topotherm requires Python 3.11 to 3.15 (3.13 recommended). We recommend using Anaconda or Mamba to
manage the Python environment and dependencies. The required packages are listed
in the ``environment.yml`` file in the repository.

### Get the Code

Use git to clone this repository into your computer. Then, install topotherm
with a package manager such as Anaconda, or directly with Python.

```bash
git clone https://github.com/jylambert/topotherm.git
```

### Install the required Python packages

```python
cd topotherm
pip install .
```

We strongly recommend to do this with a package manager, Anaconda, mamba, venv or equivalent.

### Anaconda

To install the dependencies with anaconda or mamba:

```bash
cd topotherm
mamba env create -f environment.yml -n topotherm
mamba activate topotherm
```

### Pixi

As an alternative to Anaconda/Mamba, you can manage the environment reproducibly with [Pixi](https://pixi.sh) (`pyproject.toml` + `pixi.lock`):

```bash
cd topotherm
pixi install
pixi shell                  # or prefix commands with `pixi run`
```

Predefined tasks are available for examples, testing, linting, and docs:

```bash
pixi run example-sts        # run the single design period example
pixi run test               # run pytest (dev environment)
pixi run lint               # run ruff check . (dev environment)
pixi run docs               # build HTML docs (docs environment)
```

### Docker

Build and run the standalone image (includes HiGHS):

```bash
docker build -t topotherm .
docker run --rm topotherm python examples/single_design_period/run.py
```

For local development with a bind-mounted workspace (`[dev,docs]` extras and `git`):

```bash
docker compose build
docker compose run --rm dev pytest
```

### Solver

#### Gurobi

The results in the paper were obtained with the commercial solver gurobi.
A free academic license is available and can be installed by following
the documentation [here](https://support.gurobi.com/hc/en-us/articles/360044290292-How-do-I-install-Gurobi-for-Python-).

#### Open-source Alternatives

You can also run the code with several open source solvers, such as SCIP.
Other popular open-source options are COIN-OR's cbc or HiGHS.

```bash
mamba activate topotherm
mamba install -c conda-forge pyscipopt
```

## Usage

A district is defined by GeoPackage files (nodes and edges) plus a YAML settings
file. The scripts in the examples folder show the full workflow - reading the
geodata, building the optimization model, solving, and postprocessing - and are
the recommended starting point for custom districts:

```bash
cd examples/single_design_period
python run.py    # single design period, forced build-out

cd ../multiple_design_periods
python run.py    # multiple design periods
```

The scripts default to the open-source HiGHS solver (included by default via `highspy`);
see [Solver](#solver) for the alternatives.

## Documentation

topotherm has a readthedocs page available at <https://topotherm.readthedocs.io/en/latest/>.
However, the documentation can be built locally with sphinx locally by following the
steps below.

Install the optional requirements:

```bash
conda activate topotherm    # or: mamba activate topotherm / source .venv/bin/activate
pip install .[docs]
```

Build the HTML documentation from the repository root:

```bash
sphinx-build -b html docs/source docs/build/html
# or with Pixi: pixi run docs
# then open: docs/build/html/index.html
```

## Contribute

Pull requests and any feedback regarding the code are very welcome. For major
changes, please open an issue first to discuss what you would like to change.
See CONTRIBUTING.md and the official documentation for additional
information.

## Tests

Testing is done with pytest. Please pass all tests before opening a new pull request.

```bash
pip install .[dev]
pytest
# or with Pixi: pixi run test
```

## License

[MIT](https://en.wikipedia.org/wiki/MIT_License), see LICENSE file.
