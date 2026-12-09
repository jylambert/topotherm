"""Module for importing and preprocessing the geopandas node and edges files into an optimization
(single or multiple design periods)
"""

import numpy as np
import pandas as pd

from topotherm.hydraulic import (
    calc_power_flow,
    regression_thermal_capacity,
    calc_heat_loss,
    regression_heat_losses,
)

_RESULT_COLUMNS = ["inv_var", "inv_fix", "power_flow_max", "heat_var", "heat_fix"]


def assign_pipe_parameters(gdf_edges, settings):
    """
    Assign DN bounds, cost and heat loss regressions and maximal power flow
    to every edge.

    One regression is computed per distinct (dn_min, dn_max) pair instead of
    per edge. ``settings`` is not modified.

    Parameters
    ----------
    gdf_edges : gpd.GeoDataFrame
        Edges, modified in place. The columns dn_min and dn_max hold the
        nominal size bounds; missing or non-numeric values fall back to the
        smallest / largest available diameter.
    settings : topotherm.settings.Settings
        Settings with the available pipe diameters.

    Returns
    -------
    gdf_edges : gpd.GeoDataFrame
        Edges with the columns dn_min, dn_max, inv_var, inv_fix,
        power_flow_max, heat_var and heat_fix.

    Raises
    ------
    ValueError
        If a DN bound is not among the available diameters.
    """
    dns = [int(dn) for dn in settings.piping.dns]
    dn_to_idx = {dn: k for k, dn in enumerate(dns)}
    dn_smallest, dn_largest = min(dns), max(dns)

    dn_min = (
        pd.to_numeric(gdf_edges["dn_min"], errors="coerce")
        .fillna(dn_smallest)
        .astype(int)
    )
    dn_max = (
        pd.to_numeric(gdf_edges["dn_max"], errors="coerce")
        .fillna(dn_largest)
        .astype(int)
    )
    unknown = (set(dn_min) | set(dn_max)) - set(dn_to_idx)
    if unknown:
        raise ValueError(
            f"Unknown DN value(s) {sorted(unknown)}; available diameters: {dns}."
        )
    gdf_edges["dn_min"] = dn_min
    gdf_edges["dn_max"] = dn_max

    # nominal power flow (W) and heat loss (W/m) per diameter
    thermal_cap = calc_power_flow(settings)["power_flow_max"]
    heat_loss = calc_heat_loss(settings)["heat_loss"]

    # standard case (full diameter range): one shared regression,
    # the largest diameter bounds the maximal power flow
    inv_var_std, inv_fix_std = regression_thermal_capacity(settings, thermal_cap)
    heat_var_std, heat_fix_std = regression_heat_losses(thermal_cap, heat_loss)
    power_flow_max_std = float(np.max(thermal_cap)) / 1000

    is_std = (dn_min == dn_smallest) & (dn_max == dn_largest)
    gdf_edges.loc[is_std, _RESULT_COLUMNS] = [
        inv_var_std,
        inv_fix_std,
        power_flow_max_std,
        heat_var_std,
        heat_fix_std,
    ]

    # nonstandard case: one regression per distinct DN range
    for lo, hi in sorted(set(zip(dn_min[~is_std], dn_max[~is_std]))):
        i_min, i_max = dn_to_idx[int(lo)], dn_to_idx[int(hi)]
        inv_var, inv_fix = regression_thermal_capacity(
            settings, thermal_cap, i_min, i_max
        )
        heat_var, heat_fix = regression_heat_losses(
            thermal_cap, heat_loss, i_min, i_max
        )
        rows = ~is_std & (dn_min == lo) & (dn_max == hi)
        gdf_edges.loc[rows, ["inv_var", "inv_fix"]] = [inv_var, inv_fix]
        gdf_edges.loc[rows, "power_flow_max"] = float(thermal_cap[i_max]) / 1000
        gdf_edges.loc[rows, ["heat_var", "heat_fix"]] = [heat_var, heat_fix]

    return gdf_edges
