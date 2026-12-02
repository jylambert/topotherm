import pandas as pd
import numpy as np
import pyomo.environ as pyo

from topotherm.utils import model_to_df, flatten_array_columns

NODE_ARRAY_COLUMNS = [
    "q_snk", "flh_snk", "q_snk_built", "flh_snk_built", "flh_src_inst", "p_src",
]
EDGE_ARRAY_COLUMNS = ["P_loss", "direction"]

def _stack(column: pd.Series) -> np.ndarray:
    """
    Converts an array column into a 2D array.

    Parameters
    ----------
    column : pd.Series
        Column with one 1D array per row, all of the same length.

    Returns
    -------
    np.ndarray
        Array of shape (n_rows, n_steps).
    """
    return np.vstack(column.to_numpy())


def _as_array_column(values: np.ndarray, index: pd.Index) -> pd.Series:
    """
    Converts a 2D array into an array column.

    Parameters
    ----------
    values : np.ndarray
        Array of shape (n_rows, n_steps).
    index : pd.Index
        Index of the DataFrame the column is assigned to.

    Returns
    -------
    pd.Series
        Object column with one 1D array per row.
    """
    return pd.Series(list(values), index=index, dtype=object)


def _values(component, index, steps=None) -> np.ndarray:
    """
    Values of an indexed pyomo Var or Expression as an array.

    Parameters
    ----------
    component : pyomo Var or Expression
        Indexed by ``i`` or, if steps is given, by ``(i, t)``.
    index : iterable
        Indices ``i`` in the desired order, e.g. ``model.set_n_i``.
    steps : iterable, optional
        Time steps ``t`` in the desired order, e.g. ``model.set_t``.

    Returns
    -------
    np.ndarray
        Shape (len(index),) or, if steps is given, (len(index), len(steps)).
    """
    if steps is None:
        return np.array([pyo.value(component[i]) for i in index], dtype=float)
    return np.array(
        [[pyo.value(component[i, t]) for t in steps] for i in index], dtype=float
    )


def _values(component, index, steps=None) -> np.ndarray:
    """
    Values of an indexed pyomo Var or Expression as an array.

    Returns shape (len(index),) or, if steps is given, (len(index), len(steps))
    for components indexed by (i, t).
    """
    if steps is None:
        return np.array([pyo.value(component[i]) for i in index], dtype=float)
    return np.array(
        [[pyo.value(component[i, t]) for t in steps] for i in index], dtype=float
    )


def postprocess_edges(model, gdf_edges):
    """
    Add installed capacity, losses and direction per time step, built status
    and costs to the edges. Works for the single and the multiple time step
    model.

    Returns
    -------
    gdf_edges : gpd.GeoDataFrame
        Edges with result columns; P_loss and direction hold one array per
        edge (one value per time step, NaN for edges that are not built).
    """
    edges = list(model.set_n_i)
    steps = list(model.set_t)
    if len(edges) != len(gdf_edges):
        raise ValueError(
            f"The model has {len(edges)} edges, gdf_edges has {len(gdf_edges)}."
        )

    built_value = _values(model.is_built, edges)
    is_built = built_value > 0.5
    built_mask = is_built[:, None]

    # losses per time step: (in - out) in both directions
    p = model.P
    p_loss = np.array([
        [
            pyo.value(
                p["ij", "in", j, t] - p["ij", "out", j, t]
                + p["ji", "in", j, t] - p["ji", "out", j, t]
            )
            for t in steps
        ]
        for j in edges
    ])
    direction = np.around(_values(model.direction, edges, steps))

    fix_ann = np.where(is_built, _values(model.pipe_capex_fix, edges), np.nan)
    var_ann = np.where(is_built, _values(model.pipe_capex_var, edges), np.nan)

    gdf_edges["P_inst"] = np.where(is_built, _values(model.pipe_capacity, edges), np.nan)
    gdf_edges["P_loss"] = _as_array_column(
        np.where(built_mask, p_loss, np.nan), gdf_edges.index
    )
    gdf_edges["direction"] = _as_array_column(
        np.where(built_mask, direction, np.nan), gdf_edges.index
    )
    gdf_edges["built"] = built_value
    gdf_edges["is_built"] = is_built

    # Track costs
    gdf_edges["fixed_cost_ann"] = fix_ann
    gdf_edges["fixed_cost"] = fix_ann / model.annuity_pipes
    gdf_edges["variable_cost_ann"] = var_ann
    gdf_edges["variable_cost"] = var_ann / model.annuity_pipes
    gdf_edges["total_cost"] = gdf_edges["variable_cost"] + gdf_edges["fixed_cost"]
    gdf_edges["total_cost_ann"] = gdf_edges["variable_cost_ann"] + gdf_edges["fixed_cost_ann"]

    return gdf_edges


def postprocess_nodes(model, mat, gdf_nodes, gdf_edges):
    """
    Add installed source capacity, operation and energy, and the connection
    status and energy of the sinks to the nodes. Works for the single and the
    multiple time step model. Needs gdf_edges with the column is_built.

    Per-time-step values (flh_src_inst, p_src, q_snk_built, flh_snk_built) are
    one array per node, NaN where not applicable. Energies are summed over all
    time steps.

    Returns
    -------
    gdf_nodes : gpd.GeoDataFrame
        Nodes with result columns.
    """
    steps = list(model.set_t)
    sources = list(model.set_n_p)
    no_values = np.full((len(gdf_nodes), len(steps)), np.nan)

    # Sources: row position in a_src = node position, column = source index
    src_pos, src_idx = np.nonzero(mat["a_src"] == -1)
    src_rows = gdf_nodes.index[src_pos]
    gdf_nodes.loc[src_rows, "p_src_inst"] = _values(model.P_source_inst, sources)[src_idx]

    # flh_src and operating power have shape (n_sources, n_steps)
    flh_src = no_values.copy()
    flh_src[src_pos] = mat["flh_src"][src_idx]
    p_src = no_values.copy()
    p_src[src_pos] = _values(model.P_source, sources, steps)[src_idx]

    gdf_nodes["flh_src_inst"] = _as_array_column(flh_src, gdf_nodes.index)
    gdf_nodes["p_src"] = _as_array_column(p_src, gdf_nodes.index)
    # energy summed over all time steps, as in opex_source of both models
    gdf_nodes["e_src_inst"] = (p_src * flh_src).sum(axis=1)

    # Sinks: connected if they are an endpoint of a built edge
    built_edges = gdf_edges[gdf_edges["is_built"]]
    built_node_ids = set(built_edges["start_node"]) | set(built_edges["end_node"])

    is_sink = gdf_nodes["type"] == "sink"
    gdf_nodes["is_connected"] = is_sink & gdf_nodes["node_id"].isin(built_node_ids)

    q_snk = _stack(gdf_nodes["q_snk"])
    flh_snk = _stack(gdf_nodes["flh_snk"])
    connected = gdf_nodes["is_connected"].to_numpy()[:, None]
    q_snk_built = np.where(connected, q_snk, np.nan)
    flh_snk_built = np.where(connected, flh_snk, np.nan)

    gdf_nodes["q_snk_built"] = _as_array_column(q_snk_built, gdf_nodes.index)
    gdf_nodes["flh_snk_built"] = _as_array_column(flh_snk_built, gdf_nodes.index)

    # energy summed over all time steps (NaN for non-sinks / not connected)
    gdf_nodes["e_snk_built"] = (q_snk_built * flh_snk_built).sum(axis=1)
    gdf_nodes["e_snk"] = (q_snk * flh_snk).sum(axis=1)

    return gdf_nodes

def save_results(model, gdf_nodes, gdf_edges, outputpath):
    """
    Save model results, all edges and nodes, and the built ones.

    Array columns are written as one column per time step
    (e.g. q_snk_0, q_snk_1, ...), since GIS formats have no array type.

    Parameters
    ----------
    model : pyo.ConcreteModel
        Solved model.
    gdf_nodes : gpd.GeoDataFrame
        Nodes with result columns from postprocess_nodes.
    gdf_edges : gpd.GeoDataFrame
        Edges with result columns from postprocess_edges.
    outputpath : Path
        Result folder.
    """
    dfres = model_to_df(model)
    dfres.to_csv(outputpath / "results.csv", sep=";")

    edges_out = flatten_array_columns(
        gdf_edges, [c for c in EDGE_ARRAY_COLUMNS if c in gdf_edges.columns]
    )
    nodes_out = flatten_array_columns(
        gdf_nodes, [c for c in NODE_ARRAY_COLUMNS if c in gdf_nodes.columns]
    )

    built_edges = edges_out[edges_out["is_built"]]
    built_node_ids = set(built_edges["start_node"]) | set(built_edges["end_node"])

    edges_out.to_file(outputpath / "edges.gpkg")
    built_edges.to_file(outputpath / "built_edges.gpkg")
    nodes_out.to_file(outputpath / "nodes.gpkg")
    nodes_out[nodes_out["node_id"].isin(built_node_ids)].to_file(
        outputpath / "built_nodes.gpkg"
    )