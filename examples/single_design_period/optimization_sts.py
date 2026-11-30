# -*- coding: utf-8 -*-
"""
@author: Jerry Lambert (jerry.lambert@tum.de); Amedeo Ceruti
(amedeo.ceruti@tum.de)

This file is used to optimize district heating systems with the tool topotherm
of the Chair of Energy Systems.
"""

from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import pyomo.environ as pyo

import topotherm as tt

DATAPATH = Path(__file__).parent / "data"
OUTPUTPATH = Path(__file__).parent / "results" / "sts" / "foced"
CONFIGPATH = Path(__file__).parent / "data" / "single_source.yaml"

MODE = "economic"
SOLVER = "gurobi"
F_SRC = 1.1  # upper limit for each heat source
MIP_GAP = 0.01










def solve(mat, gdf_edges, settings, solver, mode, outputpath):
    """
    Create and solve the single time step model.

    Returns
    -------
    model : pyo.ConcreteModel
        The solved model.
    """
    # write regression values into an iterable dictionary
    r_thermal_cap = {'a': gdf_edges['inv_var'].values, 'b': gdf_edges['inv_fix'].values}
    r_heat_loss = {'a': gdf_edges['heat_var'].values, 'b': gdf_edges['heat_fix'].values}

    # convert values for maximal thermal flow into a numpy array
    p_max_pipe_const = np.round(gdf_edges['power_flow_max'].to_numpy(dtype=float), 2)
    model_sets = tt.models.sets.create(mat)

    model = tt.models.single_timestep.create(
        matrices=mat,
        sets=model_sets,
        p_max_pipe_const=p_max_pipe_const,
        regression_inst=r_thermal_cap,
        regression_losses=r_heat_loss,
        economics=settings.economics,
        optimization_mode=mode,
    )

    opt = pyo.SolverFactory(solver)
    opt.options["mipgap"] = MIP_GAP
    opt.solve(model, tee=True)
    model.write(str(outputpath / "model.mps"), format="mps")

    return model


def postprocess_edges(model, mat, r, gdf_edges):
    """
    Add installed capacity, losses, direction, built status and costs to the edges.

    Returns
    -------
    gdf_edges : gpd.GeoDataFrame
        Edges with result columns.
    """
    # losses as computed by in - out
    p_loss = (
        (r["P"].loc[("ij", "in", slice(None), 0)] -
            r["P"].loc[("ij", "out", slice(None), 0)]) -
        (r["P"].loc[("ji", "out", slice(None), 0)] -
            r["P"].loc[("ji", "in", slice(None), 0)])
    )
    # pipes that are built, conserving directions
    dirs = np.around(
        r["lambda_"].loc[("ij", slice(None))] - r["lambda_"].loc[("ji", slice(None))]
    ).astype(int)
    # mask the used pipes
    idxs = mat["edge_id"][dirs != 0]

    gdf_edges.loc[idxs.index, "P_inst"] = pd.Series(
        {i: pyo.value(model.pipe_capacity[i]) for i in idxs.index}
    )
    gdf_edges.loc[idxs.index, "P_loss"] = p_loss[idxs.index]
    gdf_edges.loc[idxs.index, "direction"] = dirs[idxs.index]
    gdf_edges["built"] = [pyo.value(model.is_built[i]) for i in model.set_n_i]
    gdf_edges["is_built"] = gdf_edges["built"] > 0.5

    # Track costs
    gdf_edges.loc[idxs.index, "fixed_cost_ann"] = pd.Series({
        i: pyo.value(model.pipe_capex_fix[i]) for i in idxs.index
    })
    gdf_edges.loc[idxs.index, "fixed_cost"] = pd.Series({
        i: (pyo.value(model.pipe_capex_fix[i]) / model.annuity_pipes) for i in idxs.index
    })
    gdf_edges.loc[idxs.index, "variable_cost_ann"] = pd.Series({
        i: pyo.value(model.pipe_capex_var[i]) for i in idxs.index
    })
    gdf_edges.loc[idxs.index, "variable_cost"] = pd.Series({
        i: (pyo.value(model.pipe_capex_var[i]) / model.annuity_pipes) for i in idxs.index
    })
    gdf_edges["total_cost"] = gdf_edges["variable_cost"] + gdf_edges["fixed_cost"]
    gdf_edges["total_cost_ann"] = gdf_edges["variable_cost_ann"] + gdf_edges["fixed_cost_ann"]

    return gdf_edges


def postprocess_nodes(mat, r, gdf_nodes, gdf_edges):
    """
    Add installed source capacity and energy, and the connection status and
    energy of the sinks to the nodes. Needs gdf_edges with the column is_built.

    Returns
    -------
    gdf_nodes : gpd.GeoDataFrame
        Nodes with result columns.
    """
    # Sources: row position in a_src = node position, column = source index
    src_pos, src_idx = np.nonzero(mat["a_src"] == -1)
    src_rows = gdf_nodes.index[src_pos]
    gdf_nodes.loc[src_rows, "p_src_inst"] = r["P_source_inst"].loc[src_idx].to_numpy()

    # flh_src has shape (n_sources, n_steps); single time step -> column 0
    gdf_nodes.loc[src_rows, "flh_src_inst"] = mat["flh_src"][src_idx, 0]
    gdf_nodes["e_src_inst"] = gdf_nodes["p_src_inst"] * gdf_nodes["flh_src_inst"]

    # Sinks: connected if they are an endpoint of a built edge
    built_edges = gdf_edges[gdf_edges["is_built"]]
    built_node_ids = set(built_edges["start_node"]) | set(built_edges["end_node"])

    is_sink = gdf_nodes["type"] == "sink"
    gdf_nodes["is_connected"] = is_sink & gdf_nodes["node_id"].isin(built_node_ids)

    gdf_nodes["q_snk_built"] = gdf_nodes["q_snk"].where(gdf_nodes["is_connected"])
    gdf_nodes["flh_snk_built"] = gdf_nodes["flh_snk"].where(gdf_nodes["is_connected"])
    gdf_nodes["e_snk_built"] = gdf_nodes["q_snk_built"] * gdf_nodes["flh_snk_built"]
    gdf_nodes["e_snk"] = gdf_nodes["q_snk"] * gdf_nodes["flh_snk"]

    return gdf_nodes


def save_results(model, gdf_nodes, gdf_edges, outputpath):
    """Save model results, all edges and nodes, and the built ones."""
    dfres = tt.utils.model_to_df(model)
    dfres.to_csv(outputpath / "results.csv", sep=";")

    built_edges = gdf_edges[gdf_edges["is_built"]]
    built_node_ids = set(built_edges["start_node"]) | set(built_edges["end_node"])

    gdf_edges.to_file(outputpath / "edges.gpkg")
    built_edges.to_file(outputpath / "built_edges.gpkg")
    gdf_nodes.to_file(outputpath / "nodes.gpkg")
    gdf_nodes[gdf_nodes["node_id"].isin(built_node_ids)].to_file(
        outputpath / "built_nodes.gpkg"
    )


def main(
        filepath,
        outputpath,
        solver="scip",
        mode="forced"):

    """Main function to run the optimization"""
    tt.utils.create_dir(outputpath)
    settings = tt.settings.load(CONFIGPATH)

    gdf_nodes, gdf_edges, mat = load_network(filepath, settings)
    gdf_edges = assign_pipe_parameters(gdf_edges, settings)

    model = solve(mat, gdf_edges, settings, solver, mode, outputpath)

    r = extract_results(model)
    gdf_edges = postprocess_edges(model, mat, r, gdf_edges)
    gdf_nodes = postprocess_nodes(mat, r, gdf_nodes, gdf_edges)

    save_results(model, gdf_nodes, gdf_edges, outputpath)


if __name__ == "__main__":
    main(
        filepath=DATAPATH,
        outputpath=OUTPUTPATH,
        solver=SOLVER,
        mode=MODE,
    )
    print(f"Finished {OUTPUTPATH}")