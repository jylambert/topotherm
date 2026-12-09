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

SOLVERS = ["scip", "gurobi", "cbc", "highs", "cplex", "glpk"]
CONFIGPATH = Path(__file__).parent / "test_data" / "single_source.yaml"
TOL = 1e-4  # kW, absorbs solver noise (values of 1e-11 occur in results)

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
FLH_SNK = {"c1": [2000.0, 1500.0], "c2": [2000.0, 1500.0]}
SOURCE_PRICE = 30.44e-3  # €/kWh, same as in single_source.yaml


@pytest.fixture
def solver_name(request):
    name = request.config.getoption("--solver")
    assert name in SOLVERS, f"Unsupported solver: {name}"
    if not pyo.SolverFactory(name).available(exception_flag=False):
        pytest.skip(f"Solver '{name}' is not available on this system")
    return name


def build_inputs():
    """Build a small synthetic district with two design periods (fresh copy
    per test, as ``assign_pipe_parameters`` mutates ``settings``)."""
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

    edges = tt.preprocessing.assign_pipe_parameters(edges, settings)
    nodes = tt.utils.load_array_columns(nodes, ["q_snk", "flh_snk"])
    mat = tt.create_matrices.create_matrices_from_gdf(nodes, edges)
    return mat, edges, settings


def build_and_solve(mat, edges, settings, mode, solver_name, q_snk_tot=None):
    sets = tt.models.sets.create(mat)
    if q_snk_tot is not None:
        sets["q_snk_tot"] = q_snk_tot

    regression_inst = {
        "a": edges["inv_var"].values,
        "b": edges["inv_fix"].values,
    }
    regression_losses = {
        "a": edges["heat_var"].values,
        "b": edges["heat_fix"].values,
    }
    p_max_pipe_const = np.round(edges["power_flow_max"].to_numpy(dtype=float), 2)

    model = tt.models.multi_timestep.create(
        matrices=mat,
        sets=sets,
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
    return model, sets


def check_solution_consistency(model):
    """Physical sanity checks that hold for any district."""
    for direction, io, edge, t in model.P:
        if io != "in":
            continue
        p_in = pyo.value(model.P[direction, "in", edge, t])
        p_out = pyo.value(model.P[direction, "out", edge, t])
        # Heat losses are never negative
        assert p_in >= p_out - TOL, (direction, edge, t)
        # No flow through pipes that are not used in this time step
        if pyo.value(model.lambda_[direction, edge, t]) < 0.5:
            assert abs(p_in) <= TOL, (direction, edge, t)

    # Each pipe is used in at most one direction, per time step
    for edge in model.set_n_i:
        for t in model.set_t:
            both = pyo.value(model.lambda_["ij", edge, t]) + pyo.value(
                model.lambda_["ji", edge, t]
            )
            assert both <= 1 + TOL, (edge, t)


def test_mts_forced(solver_name):
    mat, edges, settings = build_inputs()
    model, _ = build_and_solve(mat, edges, settings, "forced", solver_name)

    check_solution_consistency(model)

    # The source must cover the total demand plus (positive) heat losses
    q_tot = mat["q_snk"].sum(axis=0)  # kW per time step
    for t in model.set_t:
        p_source = pyo.value(model.P_source[0, t])
        assert p_source >= q_tot[t] - TOL, t
        assert p_source <= 1.5 * q_tot[t], t  # loose bound: demand + losses
    assert np.isfinite(pyo.value(model.obj))


def test_mts_sensitivity(solver_name):
    mat, edges, settings = build_inputs()
    q_snk_tot = 0.5 * float((mat["q_snk"] * mat["flh_snk"]).sum())
    model, _ = build_and_solve(
        mat, edges, settings, "sensitivity", solver_name, q_snk_tot=q_snk_tot
    )

    check_solution_consistency(model)
    assert np.isfinite(pyo.value(model.obj))


def test_sts_sensitivity(solver_name):
    mat, edges, settings = build_inputs()
    q_snk_tot = 0.5 * float((mat["q_snk"] * mat["flh_snk"]).sum())

    sets = tt.models.sets.create(mat)
    sets["q_snk_tot"] = q_snk_tot
    model = tt.models.single_timestep.create(
        matrices=mat,
        sets=sets,
        p_max_pipe_const=np.round(edges["power_flow_max"].to_numpy(dtype=float), 2),
        regression_inst={"a": edges["inv_var"].values, "b": edges["inv_fix"].values},
        regression_losses={
            "a": edges["heat_var"].values,
            "b": edges["heat_fix"].values,
        },
        economics=settings.economics,
        optimization_mode="sensitivity",
    )

    opt = pyo.SolverFactory(solver_name)
    opt.options["mipgap"] = settings.solver.mip_gap
    result = opt.solve(model, tee=True)
    assert result.solver.status == pyo.SolverStatus.ok
    assert np.isfinite(pyo.value(model.obj))
