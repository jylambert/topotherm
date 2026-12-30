"""Module to create incidence matrices for district heating networks from
GeoDataFrames."""

import warnings

import geopandas as gpd
import numpy as np
import pandas as pd

from topotherm._validators import _extract_timesteps, _timestep_columns


def _require_columns(df: pd.DataFrame, required: set[str], name: str) -> None:
    """
    Validates that a DataFrame contains the required columns.

    Parameters
    ----------
    df : pd.DataFrame
        The DataFrame to validate.
    required : set[str]
        Required column names.
    name : str
        Name of the argument, used in the error message.

    Raises
    ------
    ValueError
        If any required column is missing.
    """
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"'{name}' is missing the column(s) {sorted(missing)}.")


def _node_values(gdf: pd.DataFrame, name: str) -> np.ndarray:
    """
    Reads per-time-step values of the given rows as a 2D array.

    Uses the array column ``name`` if present (output of
    connect_sinks_from_gdfs), otherwise the columns ``name_0``, ``name_1``, ...
    (format written by from_gisfiles).

    Parameters
    ----------
    gdf : pd.DataFrame
        Rows to read, e.g. all sink nodes.
    name : str
        Base column name, e.g. "q_snk".

    Returns
    -------
    np.ndarray
        Array of shape (n_rows, n_steps).

    Raises
    ------
    ValueError
        If the columns are missing, time steps are inconsistent or values are
        missing or non-finite.
    """
    if name in gdf.columns:
        try:
            values = np.stack(gdf[name].to_list()).astype(float)
        except (ValueError, TypeError) as err:
            raise ValueError(
                f"'{name}' must contain numeric arrays with the same number of "
                "time steps for every sink."
            ) from err
        if values.ndim != 2:
            raise ValueError(
                f"'{name}' must contain one 1D array of time step values per sink."
            )
    else:
        prefix = f"{name}_"
        columns = _timestep_columns(gdf.columns, prefix)
        if not columns:
            raise ValueError(
                f"Nodes must contain a '{name}' column or '{prefix}<timestep>' columns."
            )
        steps = _extract_timesteps(columns, prefix)
        if steps != list(range(len(steps))):
            raise ValueError(
                f"'{prefix}' columns must start at 0 and increase by 1 without gaps."
            )
        values = gdf[columns].to_numpy(dtype=float)

    if not np.isfinite(values).all():
        raise ValueError(f"'{name}' contains missing or non-finite values for sinks.")
    return values


def create_matrices_from_gdf(
    gdf_nodes: gpd.GeoDataFrame,
    gdf_edges: gpd.GeoDataFrame,
) -> dict:
    """Create the necessary matrices for the optimization in topotherm from GeoDataFrames.

    Parameters
    ----------
    gdf_nodes : gpd.GeoDataFrame
        Nodes containing information on sinks, sources and internal nodes.
        Required columns: node_id (unique), type ("internal", "source", "sink"),
        and per sink the heat demand and full load hours, either as array
        columns q_snk and flh_snk or as one column per time step
        (q_snk_0, ..., flh_snk_0, ...).
    gdf_edges : gpd.GeoDataFrame
        Edges describing how the nodes are connected. Required columns:
        edge_id, start_node, end_node, length.

    Returns
    -------
    mat : dict
        Incidence matrices and related data:

        - a_i : (n_nodes, n_edges) int8, +1 at the start node, -1 at the end node
        - l_i : (n_edges,) edge lengths
        - a_src : (n_nodes, n_sources) int8, -1 at each source node
        - a_snk : (n_nodes, n_sinks) int8, +1 at each sink node
        - q_snk : (n_sinks, n_steps) heat demand
        - flh_snk : (n_sinks, n_steps) full load hours of the sinks
        - flh_src : (n_sources, n_steps) demand-weighted full load hours
        - node_id, edge_id : node and edge ids

    Raises
    ------
    ValueError
        If required columns are missing, node ids are not unique, edges
        reference unknown nodes, there is no source or no sink, or values are
        invalid.
    """
    _require_columns(gdf_nodes, {"node_id", "type"}, "gdf_nodes")
    _require_columns(
        gdf_edges,
        {
            "edge_id",
            "start_node",
            "end_node",
            "length",
            "inv_var",
            "inv_fix",
            "heat_var",
            "heat_fix",
            "power_flow_max",
        },
        "gdf_edges",
    )

    node_index = pd.Index(gdf_nodes["node_id"])
    if not node_index.is_unique:
        raise ValueError("'node_id' values in gdf_nodes must be unique.")

    node_types = gdf_nodes["type"].to_numpy()
    src_pos = np.flatnonzero(node_types == "source")
    snk_pos = np.flatnonzero(node_types == "sink")
    if len(src_pos) == 0:
        raise ValueError("gdf_nodes must contain at least one 'source' node.")
    if len(snk_pos) == 0:
        raise ValueError("gdf_nodes must contain at least one 'sink' node.")

    n_nodes = len(gdf_nodes)
    n_edges = len(gdf_edges)

    mat = {}

    # Edge incidence matrix (A_i): +1 at the start node, -1 at the end node
    start = node_index.get_indexer(gdf_edges["start_node"])
    end = node_index.get_indexer(gdf_edges["end_node"])
    unknown = (start == -1) | (end == -1)
    if unknown.any():
        bad_edges = gdf_edges["edge_id"].to_numpy()[unknown]
        raise ValueError(
            f"{int(unknown.sum())} edge(s) reference unknown nodes, "
            f"e.g. {list(bad_edges[:5])}."
        )

    self_loop = start == end
    if self_loop.any():
        warnings.warn(
            f"{int(self_loop.sum())} edge(s) start and end at the same node; "
            "their columns in a_i stay zero."
        )

    cols = np.arange(n_edges)
    valid = ~self_loop
    mat["a_i"] = np.zeros((n_nodes, n_edges), dtype="int8")
    mat["a_i"][start[valid], cols[valid]] = 1
    mat["a_i"][end[valid], cols[valid]] = -1

    mat["l_i"] = gdf_edges["length"].to_numpy(dtype=float)
    if not np.isfinite(mat["l_i"]).all():
        raise ValueError("'length' in gdf_edges contains missing or non-finite values.")

    # Heat source matrix (A_p)
    mat["a_src"] = np.zeros((n_nodes, len(src_pos)), dtype="int8")
    mat["a_src"][src_pos, np.arange(len(src_pos))] = -1

    # Heat sink matrix (A_c)
    mat["a_snk"] = np.zeros((n_nodes, len(snk_pos)), dtype="int8")
    mat["a_snk"][snk_pos, np.arange(len(snk_pos))] = 1

    # Heat demand and full load hours of the sinks
    gdf_sinks = gdf_nodes.iloc[snk_pos]
    mat["q_snk"] = _node_values(gdf_sinks, "q_snk")
    mat["flh_snk"] = _node_values(gdf_sinks, "flh_snk")
    if mat["q_snk"].shape != mat["flh_snk"].shape:
        raise ValueError(
            "'q_snk' and 'flh_snk' must have the same number of time steps, got "
            f"{mat['q_snk'].shape[1]} and {mat['flh_snk'].shape[1]}."
        )

    # Full load hours of the sources: demand-weighted mean of the sinks per time
    # step (0 for time steps without any demand)
    total_q = mat["q_snk"].sum(axis=0)
    weighted = (mat["q_snk"] * mat["flh_snk"]).sum(axis=0)
    flh_mean = np.divide(
        weighted, total_q, out=np.zeros_like(weighted), where=total_q != 0
    )
    mat["flh_src"] = np.tile(np.round(flh_mean, 2), (len(src_pos), 1))

    # write regression values into an iterable dictionary
    mat["r_inv"] = {"a": gdf_edges["inv_var"].values, "b": gdf_edges["inv_fix"].values}
    mat["r_heat_loss"] = {
        "a": gdf_edges["heat_var"].values,
        "b": gdf_edges["heat_fix"].values,
    }

    # convert values for maximal thermal flow into a numpy array
    mat["q_max_pipe_const"] = np.round(
        gdf_edges["power_flow_max"].to_numpy(dtype=float), 2
    )

    mat["node_id"] = gdf_nodes["node_id"]
    mat["edge_id"] = gdf_edges["edge_id"]

    return mat
