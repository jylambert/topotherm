"""Module for importing and preprocessing the geopandas node and edges files into an optimization
(single or multiple design periods)
"""

import numpy as np
import pandas as pd
import geopandas as gpd

from topotherm.create_matrices import create_matrices_from_gdf
from topotherm.utils import nom_pipes, load_array_columns
from topotherm.hydraulic import (calc_power_flow, regression_thermal_capacity,
                                 calc_heat_loss, regression_heat_losses)


def load_network(filepath, settings, f_src):
    """
    Load nodes and edges, assign substations and create the matrices.

    Also sets ``settings.economics.source_max_power`` from the peak demand.

    Returns
    -------
    gdf_nodes, gdf_edges : gpd.GeoDataFrame
        Nodes (with q_snk and flh_snk as plain numbers) and edges.
    mat : dict
        Matrices for the optimization.
    """
    gdf_nodes = gpd.read_file(filepath / "nodes.gpkg")
    gdf_edges = gpd.read_file(filepath / "edges.gpkg")
    gdf_nodes = load_array_columns(gdf_nodes, ["q_snk", "flh_snk"])

    gdf_nodes = settings.substation.assign(gdf_nodes, 'q_snk')

    mat = create_matrices_from_gdf(gdf_nodes, gdf_edges)

    n_steps = mat["q_snk"].shape[1]
    if n_steps != 1:
        raise ValueError(
            f"This script runs the single time step model, but the input has "
            f"{n_steps} time steps."
        )

    # single time step: use plain numbers in the node table from here on
    for col in ["q_snk", "flh_snk"]:
        gdf_nodes[col] = gdf_nodes[col].map(lambda a: float(a[0]))

    # maximal_peak_power is upper bound for various parameters
    maximal_peak_power = mat['q_snk'].sum(axis=0).max() * f_src
    settings.economics.source_max_power = [maximal_peak_power]

    return gdf_nodes, gdf_edges, mat


def assign_pipe_parameters(gdf_edges, settings):
    """
    Assign DN bounds, cost and heat loss regressions and maximal power flow
    to every edge.

    Updates ``settings.piping`` with the nominal pipe table.

    Returns
    -------
    gdf_edges : gpd.GeoDataFrame
        Edges with the columns dn_min, dn_max, inv_var, inv_fix,
        power_flow_max, heat_var and heat_fix.
    """
    df_pipes = nom_pipes(settings)
    dn_min = np.min(df_pipes.index.values)
    dn_max = np.max(df_pipes.index.values)

    # overwrite with tighter dn range
    settings.piping.set_from_dict(df_pipes.to_dict(orient="index"))

    # initialize the dns for min and max with available diameters in regr
    gdf_edges['dn_min'] = pd.to_numeric(gdf_edges['dn_min'], errors="coerce").fillna(dn_min)
    gdf_edges['dn_max'] = pd.to_numeric(gdf_edges['dn_max'], errors="coerce").fillna(dn_max)

    # calculate the nominal power flow values for the whole range
    thermal_cap_adapted = calc_power_flow(settings)
    inv_var_std, inv_fix_std = regression_thermal_capacity(
        settings,
        thermal_cap_adapted['power_flow_max'])

    # set the largest diameter as standard
    power_flow_max_std = thermal_cap_adapted['power_flow_max'][-1] / 1000

    heat_loss_adapted = calc_heat_loss(settings)
    heat_var_std, heat_fix_std = regression_heat_losses(
        thermal_cap_adapted['power_flow_max'],
        heat_loss_adapted["heat_loss"])

    # initialize as floats, needed in every pipe
    _cols = ['inv_fix', 'inv_var', 'power_flow_max', 'heat_fix', 'heat_var']
    gdf_edges[_cols] = np.nan

    # iterate over each pipe and assign based on dn_max and dn_min values for regression and bounds
    for i in range(len(gdf_edges)):
        # standard values (dn_min and dn_max correspond to the smallest and largest available diameter)
        if (gdf_edges.at[i, 'dn_min'] == dn_min) & (gdf_edges.at[i, 'dn_max'] == dn_max):
            gdf_edges.at[i, 'inv_var'] = inv_var_std  # variable regression factor a
            gdf_edges.at[i, 'inv_fix'] = inv_fix_std  # fixed regression factor b
            gdf_edges.at[i, 'power_flow_max'] = power_flow_max_std
            gdf_edges.at[i, 'heat_var'] = heat_var_std  # variable regression factor a
            gdf_edges.at[i, 'heat_fix'] = heat_fix_std  # fixed regression factor b
        # nonstandard values
        else:
            idx_min = np.where(np.array(int(gdf_edges.at[i, 'dn_min'])) == settings.piping.dns)[0][0]
            idx_max = np.where(np.array(int(gdf_edges.at[i, 'dn_max'])) == settings.piping.dns)[0][0]
            gdf_edges.at[i, 'inv_var'], gdf_edges.at[i, 'inv_fix'] = regression_thermal_capacity(
                settings,
                thermal_cap_adapted['power_flow_max'],
                idx_min,
                idx_max)
            gdf_edges.at[i, 'power_flow_max'] = thermal_cap_adapted['power_flow_max'][idx_max] / 1000

            gdf_edges.at[i, 'heat_var'], gdf_edges.at[i, 'heat_fix'] = regression_heat_losses(
                thermal_cap_adapted['power_flow_max'],
                heat_loss_adapted["heat_loss"],
                idx_min,
                idx_max)

    return gdf_edges
