"""Test the multiple time step optimization workflow.

Uses a small synthetic district (5 nodes, 4 edges, 2 design periods) to keep
the MIP runtime well below a second, so the tests stay fast with any solver.
"""

from pathlib import Path

import geopandas as gpd
import numpy as np
import pyomo.environ as pyo
import pytest
from shapely.geometry import LineString, Point

import topotherm as tt
from tests.helpers import (
    TOL,
    check_solution_consistency,
    p_max_pipe_const,
    regression_dicts,
    run_postprocessing,
    solve_model,
)

CONFIGPATH = Path(__file__).parent / "test_data" / "single_source.yaml"

# Synthetic district: src -> n1 -> n2 -> {c1, c2}
NODES = {
    # node_id: (type, x, y)
    "src": ("source", 0.0, 0.0),
    "n1": ("internal", 1.0, 0.0),
    "n2": ("internal", 2.0, 0.0),
    "c1": ("sink", 3.0, 0.0),
    "c2": ("sink", 2.0, 1.0),
}
EDGES = [
    # (edge_id, start_node, end_node, length)
    ("e0", "src", "n1", 100.0),
    ("e1", "n1", "n2", 100.0),
    ("e2", "n2", "c1", 50.0),
    ("e3", "n2", "c2", 50.0),
]
N_STEPS = 2
Q_SNK = {"c1": [100.0, 80.0], "c2": [150.0, 120.0]}  # kW per time step
FLH_SNK = {"c1": [2000.0, 1500.0], "c2": [2000.0, 1500.0]}  # h/y, for testing only
SOURCE_PRICE = 30.44e-3  # €/kWh


def build_inputs():
    """Build a small synthetic district with two design periods."""
    nodes = gpd.GeoDataFrame(
        {
            "node_id": list(NODES),
            "type": [spec[0] for spec in NODES.values()],
            "geometry": [Point(spec[1], spec[2]) for spec in NODES.values()],
        },
        crs="EPSG:25832",
    )
    for t in range(N_STEPS):
        nodes[f"q_snk_{t}"] = [Q_SNK.get(nid, [np.nan] * N_STEPS)[t] for nid in NODES]
        nodes[f"flh_snk_{t}"] = [
            FLH_SNK.get(nid, [np.nan] * N_STEPS)[t] for nid in NODES
        ]

    edges = gpd.GeoDataFrame(
        {
            "edge_id": [edge[0] for edge in EDGES],
            "start_node": [edge[1] for edge in EDGES],
            "end_node": [edge[2] for edge in EDGES],
            "length": [edge[3] for edge in EDGES],
            "geometry": [
                LineString(
                    [
                        (NODES[edge[1]][1], NODES[edge[1]][2]),
                        (NODES[edge[2]][1], NODES[edge[2]][2]),
                    ]
                )
                for edge in EDGES
            ],
            "dn_min": np.nan,  # nan -> full available diameter range
            "dn_max": np.nan,
        },
        crs="EPSG:25832",
    )

    settings = tt.settings.load(CONFIGPATH)
    # source_price is indexed (source, time step)
    settings.economics.source_price = [[SOURCE_PRICE] * N_STEPS]

    edges["dn_min"] = np.nan
    edges["dn_max"] = np.nan

    edges = tt.preprocessing.assign_pipe_parameters(edges, settings)
    nodes = tt.utils.load_array_columns(nodes, ["q_snk", "flh_snk"])
    mat = tt.create_matrices.create_matrices_from_gdf(nodes, edges)
    return nodes, edges, mat, settings


def build_model(mat, settings, mode, q_snk_tot=None):
    """Create the multiple time step model for the given optimization mode."""
    sets = tt.models.sets.create(mat)
    if q_snk_tot is not None:
        sets["q_snk_tot"] = q_snk_tot

    return tt.models.multi_timestep.create(
        matrices=mat,
        sets=sets,
        economics=settings.economics,
        optimization_mode=mode,
    )


@pytest.mark.parametrize("mode", ["forced", "economic", "sensitivity"])
def test_mts(solver_name, mode, tmp_path):
    nodes, edges, mat, settings = build_inputs()
    if mode == "economic":
        settings.economics.heat_price = 0.20
    q_snk_tot = (
        0.5 * float((mat["q_snk"] * mat["flh_snk"]).sum())
        if mode == "sensitivity"
        else None
    )
    model = build_model(mat, settings, mode, q_snk_tot)
    solve_model(model, settings, solver_name)

    check_solution_consistency(model)

    if mode == "forced":
        # The source must cover the total demand plus (positive) heat losses
        q_tot = mat["q_snk"].sum(axis=0)  # kW per time step
        for t in model.set_t:
            p_source = pyo.value(model.P_source[0, t])
            assert p_source >= q_tot[t] - TOL, t
            assert p_source <= 1.5 * q_tot[t], t  # loose bound: demand + losses
    elif mode == "economic":
        # With heat_price=0.20 €/kWh vs source_price=0.03044 €/kWh, connecting is profitable
        assert pyo.value(model.obj) < 0
        assert sum(pyo.value(model.lambda_b[e]) for e in model.set_n_i) >= 1
    assert np.isfinite(pyo.value(model.obj))

    run_postprocessing(model, mat, nodes, edges, tmp_path)


def test_sets_single_sink_and_1d_arrays():
    """Single-sink networks and 1D adjacency vectors work cleanly in sets.create."""
    settings = tt.settings.load(CONFIGPATH)
    nodes = gpd.GeoDataFrame(
        {
            "node_id": ["src", "n1", "c1"],
            "type": ["source", "internal", "sink"],
            "geometry": [Point(0, 0), Point(1, 0), Point(2, 0)],
            "q_snk_0": [np.nan, np.nan, 100.0],
            "flh_snk_0": [np.nan, np.nan, 2000.0],
        },
        crs="EPSG:25832",
    )
    edges = gpd.GeoDataFrame(
        {
            "edge_id": ["e0", "e1"],
            "start_node": ["src", "n1"],
            "end_node": ["n1", "c1"],
            "length": [50.0, 50.0],
            "geometry": [LineString([(0, 0), (1, 0)]), LineString([(1, 0), (2, 0)])],
            "dn_min": [np.nan, np.nan],
            "dn_max": [np.nan, np.nan]
        },
        crs="EPSG:25832",
    )
    edges = tt.preprocessing.assign_pipe_parameters(edges, settings)
    mat = tt.create_matrices.create_matrices_from_gdf(nodes, edges)
    sets_2d = tt.models.sets.create(mat)
    assert sets_2d["connection_snk_ij"] == [1]
    assert sets_2d["connection_snk_ji"] == []

    # Hand-built 1D vectors (regression test for issue #46)
    mat_1d = {
        "a_i": mat["a_i"],
        "a_src": mat["a_src"].ravel(),
        "a_snk": mat["a_snk"].ravel(),
    }
    sets_1d = tt.models.sets.create(mat_1d)
    assert sets_1d["connection_snk_ij"] == [1]
    assert sets_1d["a_snk_shape"] == (3, 1)
    assert sets_1d["a_src_shape"] == (3, 1)
