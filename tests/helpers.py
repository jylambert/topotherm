"""Shared helpers for the optimization workflow tests (STS and MTS)."""

import numpy as np
import pyomo.environ as pyo

import topotherm as tt

TOL = 1e-4  # kW, absorbs solver noise (values of 1e-11 occur in results)


def regression_dicts(gdf_edges):
    """Investment and heat-loss regression coefficients from the edge table."""
    return (
        {"a": gdf_edges["inv_var"].values, "b": gdf_edges["inv_fix"].values},
        {"a": gdf_edges["heat_var"].values, "b": gdf_edges["heat_fix"].values},
    )


def p_max_pipe_const(gdf_edges):
    """Maximal power flow per pipe (kW), rounded as in the examples."""
    return np.round(gdf_edges["power_flow_max"].to_numpy(dtype=float), 2)


def solve_model(model, settings, solver_name):
    """Solve with the configured MIP gap and assert a clean solver status."""
    opt = pyo.SolverFactory(solver_name)
    opt.options["mipgap"] = settings.solver.mip_gap
    result = opt.solve(model, tee=True)
    assert result.solver.status == pyo.SolverStatus.ok
    return result


def check_solution_consistency(model):
    """Physical sanity checks that hold for any district, for the single and
    the multiple time step model."""
    # The MTS model indexes lambda_ per time step, the STS model does not
    multi = hasattr(model, "lambda_b")

    def lam(direction, edge, t):
        key = (direction, edge, t) if multi else (direction, edge)
        return pyo.value(model.lambda_[key])

    for direction, io, edge, t in model.P:
        if io != "in":
            continue
        p_in = pyo.value(model.P[direction, "in", edge, t])
        p_out = pyo.value(model.P[direction, "out", edge, t])
        # Heat losses are never negative
        assert p_in >= p_out - TOL, (direction, edge, t)
        # No flow through pipes that are not used in this time step
        if lam(direction, edge, t) < 0.5:
            assert abs(p_in) <= TOL, (direction, edge, t)

    # Each pipe is used in at most one direction, per time step
    for edge in model.set_n_i:
        for t in model.set_t:
            both = lam("ij", edge, t) + lam("ji", edge, t)
            assert both <= 1 + TOL, (edge, t)


def run_postprocessing(model, mat, gdf_nodes, gdf_edges, outputpath):
    """Apply the shared postprocessing pipeline and save the results."""
    gdf_edges = tt.postprocessing.postprocess_edges(model, gdf_edges)
    gdf_nodes = tt.postprocessing.postprocess_nodes(model, mat, gdf_nodes, gdf_edges)
    tt.postprocessing.save_results(model, gdf_nodes, gdf_edges, outputpath)
