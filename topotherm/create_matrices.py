"""Module to create incidence matrices and geo-spatial data for district heating networks
from files or dataframes."""

import logging
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
from topotherm.utils import create_dir, find_duplicate_cols


def _parse(x):
    if isinstance(x, str):
        return np.array(x.strip("[]").replace(",", " ").split(), dtype=float)
    return np.atleast_1d(np.asarray(x, dtype=float))


def create_matrices_from_gdf(
    gdf_nodes: gpd.GeoDataFrame,
    gdf_edges: gpd.GeoDataFrame,
):
    """Create the necessary matrices for the optimization in topotherm from GeoDataFrames.

    Parameters
    ----------
    gdf_nodes : pd.DataFrame
        Nodes df containing information on sinks, sources and junctions
    gdf_edges : pd.DataFrame
        Edges df containing information on how all nodes are
        connected to each other.
    Returns
    -------
    mat : dict
        Incidence matrices and related data.
    """

    n_nodes = len(gdf_nodes)
    n_roads = len(gdf_edges)

    mat = {}
    mat["a_i"] = np.zeros([n_nodes, n_roads], dtype="int8")
    mat["l_i"] = gdf_edges["length"].values

    # Create lookup dictionary for faster access
    node_id_to_idx = {node_id: idx for idx, node_id in enumerate(gdf_nodes["node_id"])}

    for j, _ in enumerate(gdf_edges["edge_id"]):

        u = gdf_edges.iloc[j]["start_node"]
        v = gdf_edges.iloc[j]["end_node"]

        lu = node_id_to_idx[u]
        r = node_id_to_idx[v]

        if lu != r:
            mat["a_i"][lu, j] = 1
            mat["a_i"][r, j] = -1

    # Create matrices for the heat sources (A_p)
    gdf_nodes_src = gdf_nodes[gdf_nodes["type"] == "source"].index
    mat["a_src"] = np.zeros([len(gdf_nodes), len(gdf_nodes_src)], dtype="int8")
    mat["a_src"][gdf_nodes_src, range(len(gdf_nodes_src))] = -1

    # Create matrices for the heat sinks (A_c)
    gdf_nodes_cons = gdf_nodes[gdf_nodes["type"] == "sink"].index
    mat["a_snk"] = np.zeros([len(gdf_nodes), len(gdf_nodes_cons)], dtype="int8")
    mat["a_snk"][gdf_nodes_cons, range(len(gdf_nodes_cons))] = 1

    # Creating final arrays
    # Can we somehow automate this? Easiest way -> Probably just put them into one column
    # Workaround: extract and sort all integers that start with flh_ or ts_
    # solved temporarily by parsing string input works for sts and mts independent of number of ts
    gdf_nodes_sinks = gdf_nodes[gdf_nodes["type"] == "sink"].copy()
    mat["q_snk"] = np.stack(gdf_nodes_sinks["q_snk"])
    mat["flh_snk"] = np.stack(gdf_nodes_sinks["flh_snk"])
    mat["flh_src"] = (
        np.round(
            np.array(
                [(mat["q_snk"] * mat["flh_snk"]).sum(axis=0) / mat["q_snk"].sum(axis=0)],
            ),
            2,
        ).transpose()
        * np.ones(len(gdf_nodes_src))
    ).transpose()

    mat["substation_cost"] = gdf_nodes_sinks["substation_cost_annualized"].to_numpy()

    mat['node_id'] = gdf_nodes["node_id"]
    mat['edge_id'] = gdf_edges["edge_id"]

    return mat

