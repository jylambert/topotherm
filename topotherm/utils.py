# -*- coding: utf-8 -*-
import os
import shutil

import numpy as np
import pandas as pd
import geopandas as gpd
import pyomo.environ as pyo
from pyomo.core.base.componentuid import ComponentUID

__all__ = [
    "create_dir",
    "find_duplicate_cols",
    "flatten_array_columns",
    "load_array_columns",
    "model_to_df",
    "nom_pipes",
    "solver_to_df",
]


def create_dir(path: str) -> None:
    """
    Creates a directory if it does not exist and deletes old results.

    Parameters
    ----------
    path : str
        Path to directory.

    Returns
    -------
    None
    """
    # create results directory
    if not os.path.exists(path):
        os.makedirs(path)
    else:
        # delete old results
        for f in os.listdir(path):
            if os.path.isdir(os.path.join(path, f)):
                shutil.rmtree(os.path.join(path, f))
            elif os.path.isfile(os.path.join(path, f)):
                os.remove(os.path.join(path, f))
    return


def solver_to_df(result, model):
    """
    Returns solver results in a dataframe. This needs to be adapted to the
    solver output (gurobi vs cplex have different naming conventions).

    Parameters
    ----------
    result : dict
        Solver result dictionary produced by Pyomo.
    model : pyomo.core.base.PyomoModel
        Pyomo model instance.

    Returns
    -------
    pandas.DataFrame or dict
        DataFrame with solver statistics, or raw solver output if unexpected format.
    """

    # Useful links:
    # https://stackoverflow.com/questions/45034035/meaning-of-time-in-pyomos-results-json

    dfslvr = pd.DataFrame()
    slvr_res = result["Solver"][0]
    try:
        dfslvr.loc["Termination condition", 0] = slvr_res["Termination condition"]
        dfslvr.loc["Termination condition", "unit"] = "-"
        dfslvr.loc = slvr_res["User time"]
        dfslvr.loc["User Time", "unit"] = "s"
        dfslvr.loc["Wall Time", 0] = slvr_res["Wall time"]
        dfslvr.loc["Wall Time", "unit"] = "s"
        dfslvr.loc["Objective", 0] = pyo.value(model.obj)
        dfslvr.loc["Objective", "unit"] = "eur/y"
    except KeyError:
        print("Solver output not as expected. Check the solver output.")
        return slvr_res
    return dfslvr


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


def find_duplicate_cols(data: np.ndarray, minoccur: int = 2) -> list:
    """
    Find duplicate columns in a numpy array.

    Parameters
    ----------
    data : np.ndarray
        Data to check for duplicates.
    minoccur : int
        Minimum number of occurrences to be considered a duplicate.

    Returns
    -------
    list
        List of indices of duplicate columns.
    """
    ind = np.lexsort(data)
    diff = np.any(data.T[ind[1:]] != data.T[ind[:-1]], axis=1)
    edges = np.where(diff)[0] + 1
    result = np.split(ind, edges)
    result = [group for group in result if len(group) >= minoccur]
    return result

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
        found = sorted(
            (int(col[len(prefix):]), col)
            for col in gdf.columns
            if isinstance(col, str)
            and col.startswith(prefix)
            and col[len(prefix):].isdecimal()
        )
        if not found:
            raise ValueError(f"Nodes must contain '{prefix}<timestep>' columns.")
        steps = [step for step, _ in found]
        if steps != list(range(len(steps))):
            raise ValueError(
                f"'{prefix}' columns must start at 0 and increase by 1 without gaps."
            )
        columns = [col for _, col in found]
        values = gdf[columns].to_numpy(dtype=float)
        gdf = gdf.drop(columns=columns)
        gdf[name] = pd.Series(list(values), index=gdf.index, dtype=object)
    return gdf


def nom_pipes(settings):
    """Build a nominal pipe table from settings.

    Returns a DataFrame indexed by DN with properties.
    """
    df = pd.DataFrame(
        index=settings.piping.dns,
        data=np.array([
            settings.piping.inner,
            settings.piping.outer,
            settings.piping.jacket,
            settings.piping.cost,
        ]).T,
        columns=["inner", "outer", "jacket", "cost"],
    )
    return df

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

