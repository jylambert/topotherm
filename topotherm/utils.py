# -*- coding: utf-8 -*-
import numpy as np
import pandas as pd
import geopandas as gpd
import pyomo.environ as pyo
from pyomo.core.base.componentuid import ComponentUID

from topotherm._validators import _extract_timesteps, _timestep_columns


def model_to_df(model):
    """
    Converts a solved pyomo model to a pandas dataframe.

    Parameters
    ----------
    model : pyomo.core.base.PyomoModel
        Solved Pyomo model.

    Returns
    -------
    pandas.Series
        Series containing variable, parameter, and objective values.
    """

    solution = {}

    # generate cuid names efficiently in bulk
    # labels = generate_cuid_names(model)
    labels = ComponentUID.generate_cuid_string_map(model)

    for var in model.component_data_objects(pyo.Var, active=True):
        solution[labels[var]] = pyo.value(var)
    for prm in model.component_data_objects(pyo.Param, active=True):
        solution[labels[prm]] = pyo.value(prm)
    for obj in model.component_data_objects(pyo.Objective, active=True):
        solution[labels[obj]] = pyo.value(obj)

    df = pd.Series(solution)
    return df


def load_array_columns(gdf: gpd.GeoDataFrame, names: list[str]) -> gpd.GeoDataFrame:
    """
    Rebuilds array columns from one column per time step, i.e. the inverse of
    how nodes.gpkg is written (q_snk_0, q_snk_1, ... -> q_snk).

    Parameters
    ----------
    gdf : gpd.GeoDataFrame
        Nodes read from file.
    names : list[str]
        Base column names, e.g. ["q_snk", "flh_snk"].

    Returns
    -------
    gpd.GeoDataFrame
        Copy of gdf with one array per row in each of the given columns.

    Raises
    ------
    ValueError
        If the time step columns are missing or have gaps.
    """
    gdf = gdf.copy()
    for name in names:
        prefix = f"{name}_"
        # lenient search: ignores result columns such as 'q_snk_built_0'
        columns = _timestep_columns(gdf.columns, prefix, strict=False)
        if not columns:
            raise ValueError(f"Nodes must contain '{prefix}<timestep>' columns.")
        steps = _extract_timesteps(columns, prefix)
        if steps != list(range(len(steps))):
            raise ValueError(
                f"'{prefix}' columns must start at 0 and increase by 1 without gaps."
            )
        values = gdf[columns].to_numpy(dtype=float)
        gdf = gdf.drop(columns=columns)
        gdf[name] = pd.Series(list(values), index=gdf.index, dtype=object)
    return gdf


def flatten_array_columns(
    gdf: gpd.GeoDataFrame, columns: list[str]
) -> gpd.GeoDataFrame:
    """
    Expands columns holding one array per row into one column per array element
    (e.g. q_snk -> q_snk_0, q_snk_1, ...), since GIS formats have no array type.

    Parameters
    ----------
    gdf : gpd.GeoDataFrame
        GeoDataFrame with array-valued columns of equal length per row.
    columns : list[str]
        Names of the array-valued columns.

    Returns
    -------
    gpd.GeoDataFrame
        Copy of gdf with the array columns expanded.
    """
    parts = [gdf.drop(columns=columns)]
    for col in columns:
        values = np.vstack(gdf[col].to_numpy())
        parts.append(
            pd.DataFrame(
                values,
                index=gdf.index,
                columns=[f"{col}_{t}" for t in range(values.shape[1])],
            )
        )
    return gpd.GeoDataFrame(pd.concat(parts, axis=1), geometry=gdf.geometry.name)
