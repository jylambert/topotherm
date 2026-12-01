"""Test the single time step optimization workflow."""

from pathlib import Path

import geopandas as gpd
import numpy as np
import pyomo.environ as pyo
import pytest
from pytest import approx

import topotherm as tt

SOLVERS = ["scip", "gurobi", "cbc", "highs", "cplex", "glpk"]
DATAPATH = Path(__file__).parent / "test_data"
CONFIGPATH = DATAPATH / "single_source.yaml"
TOL = 1e-4  # kW, absorbs solver noise (values of 1e-11 occur in results)

# Regression values from the example runs (results/sts/{forced,economic})
EXPECTED = {
    "forced": {"obj": 1306439.62, "p_source": 2696.10},
    "economic": {"obj": -67068.73, "p_source": 1613.62},
}


@pytest.fixture
def solver_name(request):
    name = request.config.getoption("--solver")
    assert name in SOLVERS, f"Unsupported solver: {name}"
    return name


def build_inputs(settings):
    """Load the district and assign pipe parameters (fresh copy per test)."""
    gdf_nodes = gpd.read_file(DATAPATH / "nodes.gpkg")
    gdf_edges = gpd.read_file(DATAPATH / "edges.gpkg")
    gdf_nodes = tt.utils.load_array_columns(gdf_nodes, ["q_snk", "flh_snk"])
    gdf_edges = tt.preprocessing.assign_pipe_parameters(gdf_edges, settings)
    mat = tt.create_matrices.create_matrices_from_gdf(gdf_nodes, gdf_edges)
    return gdf_nodes, gdf_edges, mat


def build_and_solve(settings, mode, solver_name):
    gdf_nodes, gdf_edges, mat = build_inputs(settings)

    regression_inst = {
        "a": gdf_edges["inv_var"].values,
        "b": gdf_edges["inv_fix"].values,
    }
    regression_losses = {
        "a": gdf_edges["heat_var"].values,
        "b": gdf_edges["heat_fix"].values,
    }
    p_max_pipe_const = np.round(
        gdf_edges["power_flow_max"].to_numpy(dtype=float), 2
    )

    model = tt.models.single_timestep.create(
        matrices=mat,
        sets=tt.models.sets.create(mat),
        p_max_pipe_const=p_max_pipe_const,
        regression_inst=regression_inst,
        regression_losses=regression_losses,
        economics=settings.economics,
        optimization_mode=mode,
    )

    opt = pyo.SolverFactory(solver_name)
    opt.options["mipgap"] = settings.solver.mip_gap
    result = opt.solve(model, tee=True)
    assert result.solver.status == pyo.SolverStatus.ok
    return model, mat, gdf_nodes, gdf_edges


def check_solution_consistency(model):
    """Physical sanity checks that hold for any district."""
    for direction, io, edge, t in model.P:
        if io != "in":
            continue
        p_in = pyo.value(model.P[direction, "in", edge, t])
        p_out = pyo.value(model.P[direction, "out", edge, t])
        # Heat losses are never negative
        assert p_in >= p_out - TOL, (direction, edge, t)
        # No flow through pipes that are not built
        if pyo.value(model.lambda_[direction, edge]) < 0.5:
            assert abs(p_in) <= TOL, (direction, edge, t)

    # Each pipe is built in at most one direction
    edges = {edge for _, edge in model.lambda_}
    for edge in edges:
        both = pyo.value(model.lambda_["ij", edge]) + pyo.value(
            model.lambda_["ji", edge]
        )
        assert both <= 1 + TOL, edge


def run_postprocessing(model, mat, gdf_nodes, gdf_edges, outputpath):
    gdf_edges = tt.postprocessing.postprocess_edges(model, gdf_edges)
    gdf_nodes = tt.postprocessing.postprocess_nodes(
        model, mat, gdf_nodes, gdf_edges
    )
    tt.postprocessing.save_results(model, gdf_nodes, gdf_edges, outputpath)


def test_sts_forced(solver_name, tmp_path):
    settings = tt.settings.load(CONFIGPATH)
    model, mat, gdf_nodes, gdf_edges = build_and_solve(
        settings, "forced", solver_name
    )

    check_solution_consistency(model)
    assert pyo.value(model.obj) == approx(EXPECTED["forced"]["obj"], rel=0.01)
    assert pyo.value(model.P_source[0, 0]) == approx(
        EXPECTED["forced"]["p_source"], rel=0.01
    )

    run_postprocessing(model, mat, gdf_nodes, gdf_edges, tmp_path)


def test_sts_eco(solver_name, tmp_path):
    settings = tt.settings.load(CONFIGPATH)
    settings.economics.heat_price = 0.20  # same as optimization_sts_eco.py
    model, mat, gdf_nodes, gdf_edges = build_and_solve(
        settings, "economic", solver_name
    )

    check_solution_consistency(model)
    assert pyo.value(model.obj) == approx(EXPECTED["economic"]["obj"], rel=0.01)
    assert pyo.value(model.P_source[0, 0]) == approx(
        EXPECTED["economic"]["p_source"], rel=0.01
    )

    run_postprocessing(model, mat, gdf_nodes, gdf_edges, tmp_path)