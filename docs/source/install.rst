Installation
============

--------------------
Requirements
--------------------

topotherm requires Python 3.11 to 3.15. We recommend using Anaconda or Mamba to
manage the Python environment and dependencies. The required packages are listed
in the ``environment.yml`` file in the repository.

----------------
Get the Code
----------------

Use git to clone topotherm to your computer or download and unzip the files.

Clone the repository::

    git clone https://github.com/jylambert/topotherm.git

----------------------
Install with Python
----------------------

Navigate into the repository and install topotherm::

    cd topotherm
    pip install .

This can also be done inside ``venv`` or equivalent.

-------------------------------
Install with Anaconda or Mamba
-------------------------------

We recommend installing dependencies using Anaconda or Mamba::

    cd topotherm
    mamba env create -f environment.yml -n topotherm
    mamba activate topotherm

------------------
Install with Pixi
------------------

As an alternative, you can use `Pixi <https://pixi.sh>`_ to create a reproducible environment from ``pyproject.toml`` and ``pixi.lock``::

    cd topotherm
    pixi install
    pixi shell            # or prefix commands with `pixi run`

Predefined tasks are provided for examples, testing, linting, and docs (e.g. ``pixi run example-sts``, ``pixi run test``, ``pixi run lint``, ``pixi run docs``).

------
Docker
------

To build and run topotherm locally in a container (includes the HiGHS solver)::

    docker build -t topotherm .
    docker run --rm topotherm python examples/single_design_period/run.py

For development with a bind-mounted workspace (``[dev,docs]`` extras and ``git``)::

    docker compose build
    docker compose run --rm dev pytest

------
Solver
------

topotherm is a MILP optimization model and requires a Mixed-Integer Linear Programming solver.
There are both commercial and open-source solvers available. In our experience,
commercial solvers such as gurobi are able to solve larger instances, while
open-source solvers suffice for smaller districts.

Gurobi
------

The original benchmarking results were obtained with the commercial solver gurobi.
A free academic license is available at https://www.gurobi.com/.
After installing gurobi, the python interface for the corresponding version
needs to be installed, following the documentation:
https://support.gurobi.com/hc/en-us/articles/360044290292-How-do-I-install-Gurobi-for-Python-.

Open Source Alternatives
------------------------

You can try the code on smaller districts with several open source solvers.
HiGHS (``highspy``) is installed by default with topotherm. Other popular
open-source options are COIN-OR's cbc or SCIP::

    mamba activate topotherm
    mamba install -c conda-forge pyscipopt
