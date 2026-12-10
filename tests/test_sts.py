"""Test the single time step optimization workflow."""

from pathlib import Path

import geopandas as gpd
import numpy as np
import pyomo.environ as pyo
from pytest import approx

import topotherm as tt
from tests.helpers import (
    check_solution_consistency,
    p_max_pipe_const,
    regression_dicts,
    run_postprocessing,
    solve_model,
)

DATAPATH = Path(__file__).parent / "test_data"
CONFIGPATH = DATAPATH / "single_source.yaml"

# Regression values from the example runs (results/sts/{forced,economic})
EXPECTED = {
    "forced": {"obj": 1306439.62, "p_source": 2696.10},
    "economic": {"obj": -67068.73, "p_source": 1613.62},
}


def build_inputs(settings):
    """Load the district and assign pipe parameters."""
    gdf_nodes = gpd.read_file(DATAPATH / "nodes.gpkg")
    gdf_edges = gpd.read_file(DATAPATH / "edges.gpkg")
    gdf_edges["dn_min"] = np.nan
    gdf_edges["dn_max"] = np.nan
    gdf_nodes = tt.utils.load_array_columns(gdf_nodes, ["q_snk", "flh_snk"])
    gdf_edges = tt.preprocessing.assign_pipe_parameters(gdf_edges, settings)
    mat = tt.create_matrices.create_matrices_from_gdf(gdf_nodes, gdf_edges)
    return gdf_nodes, gdf_edges, mat


def build_model(mat, gdf_edges, settings, mode, q_snk_tot=None):
    """Create the single time step model for the given optimization mode."""
    sets = tt.models.sets.create(mat)
    if q_snk_tot is not None:
        sets["q_snk_tot"] = q_snk_tot

    inv, loss = regression_dicts(gdf_edges)
    return tt.models.single_timestep.create(
        matrices=mat,
        sets=sets,
        p_max_pipe_const=p_max_pipe_const(gdf_edges),
        regression_inst=inv,
        regression_losses=loss,
        economics=settings.economics,
        optimization_mode=mode,
    )


def test_sts_forced(solver_name, tmp_path):
    settings = tt.settings.load(CONFIGPATH)
    gdf_nodes, gdf_edges, mat = build_inputs(settings)
    model = build_model(mat, gdf_edges, settings, "forced")
    solve_model(model, settings, solver_name)

    check_solution_consistency(model)
    assert pyo.value(model.obj) == approx(EXPECTED["forced"]["obj"], rel=0.01)
    assert pyo.value(model.P_source[0, 0]) == approx(
        EXPECTED["forced"]["p_source"], rel=0.01
    )

    run_postprocessing(model, mat, gdf_nodes, gdf_edges, tmp_path)


def test_sts_eco(solver_name, tmp_path):
    settings = tt.settings.load(CONFIGPATH)
    settings.economics.heat_price = 0.20  # same as the economic example
    gdf_nodes, gdf_edges, mat = build_inputs(settings)
    model = build_model(mat, gdf_edges, settings, "economic")
    solve_model(model, settings, solver_name)

    check_solution_consistency(model)
    assert pyo.value(model.obj) == approx(EXPECTED["economic"]["obj"], rel=0.01)
    assert pyo.value(model.P_source[0, 0]) == approx(
        EXPECTED["economic"]["p_source"], rel=0.01
    )

    run_postprocessing(model, mat, gdf_nodes, gdf_edges, tmp_path)


def test_sts_sensitivity(solver_name):
    settings = tt.settings.load(CONFIGPATH)
    gdf_nodes, gdf_edges, mat = build_inputs(settings)
    q_snk_tot = 0.5 * float((mat["q_snk"] * mat["flh_snk"]).sum())
    model = build_model(mat, gdf_edges, settings, "sensitivity", q_snk_tot)
    solve_model(model, settings, solver_name)

    check_solution_consistency(model)
    assert np.isfinite(pyo.value(model.obj))
