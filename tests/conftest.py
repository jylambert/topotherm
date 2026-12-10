"""Pytest configuration file."""

import pyomo.environ as pyo
import pytest


def pytest_addoption(parser):
    parser.addoption(
        "--solver",
        action="store",
        default="highs",
        help="Define the solver to use for the optimization. Default is highs.",
    )


SOLVERS = ["scip", "gurobi", "cbc", "highs", "cplex", "glpk"]


@pytest.fixture
def solver_name(request):
    name = request.config.getoption("--solver")
    assert name in SOLVERS, f"Unsupported solver: {name}"
    if not pyo.SolverFactory(name).available(exception_flag=False):
        pytest.skip(f"Solver '{name}' is not available on this system")
    return name
