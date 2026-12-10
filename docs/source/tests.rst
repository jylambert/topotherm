Tests
=====

topotherm has additional dependencies for testing purposes.
To run them, first install development dependencies contained in pyproject.toml::

    pip install .[dev]

All test scripts are contained in the ``./tests`` folder. If a new feature
is added, please also add tests that cover the new behavior.
Then run all supported tests in ``./tests`` with pytest by running::

    pytest

By default, the optimization model tests use the open-source ``highs`` solver
(installed via ``highspy`` in the ``dev`` extras). To run the test suite with a
different Pyomo-supported MILP solver, pass the ``--solver`` flag::

    pytest --solver scip

Supported ``--solver`` values are ``highs`` (default), ``scip``, ``gurobi``,
``cbc``, ``cplex``, and ``glpk``. If the chosen solver is not available on the
system, optimization tests are skipped automatically.
