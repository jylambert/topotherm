"""Module with validators used to check data formats."""

import geopandas as gpd
import pandas as pd


def _validate_geoseries(gs: gpd.GeoSeries, allowed: set[str], name: str) -> None:
    """
    Validates that a GeoSeries is non-empty and contains only valid geometries
    of the allowed types.

    Parameters
    ----------
    gs : gpd.GeoSeries
        The GeoSeries to validate.
    allowed : set[str]
        Allowed geometry types, e.g. {"Point"}.
    name : str
        Name of the argument, used in the error message.

    Raises
    ------
    TypeError
        If the object is not a GeoSeries.
    ValueError
        If the GeoSeries is empty, contains missing or empty geometries,
        or contains disallowed geometry types.
    """
    if not isinstance(gs, gpd.GeoSeries):
        raise TypeError(
            f"'{name}' must be a geopandas GeoSeries, got {type(gs).__name__}."
        )
    if gs.empty:
        raise ValueError(f"'{name}' must not be empty.")
    if gs.isna().any():
        raise ValueError(f"'{name}' contains missing (None) geometries.")
    if gs.is_empty.any():
        raise ValueError(f"'{name}' contains empty geometries.")
    invalid = set(gs.geom_type) - allowed
    if invalid:
        raise ValueError(
            f"'{name}' must only contain {sorted(allowed)} geometries, "
            f"found {sorted(invalid)}."
        )


def _validate_same_crs(
    a: gpd.GeoSeries, b: gpd.GeoSeries, name_a: str, name_b: str
) -> None:
    """
    Validates that two GeoSeries have the same CRS (or both have none).

    Parameters
    ----------
    a, b : gpd.GeoSeries
        The GeoSeries to compare.
    name_a, name_b : str
        Names of the arguments, used in the error message.

    Raises
    ------
    ValueError
        If the CRSs differ or only one of them is set.
    """
    if a.crs is None and b.crs is None:
        return
    if a.crs is None or b.crs is None or a.crs != b.crs:
        raise ValueError(
            f"'{name_a}' and '{name_b}' must have the same CRS, "
            f"got {a.crs} and {b.crs}."
        )


def _timestep_columns(columns, prefix: str, strict: bool = True) -> list[str]:
    """
    Returns the columns named '<prefix><timestep>', sorted by time step.

    Parameters
    ----------
    columns : iterable
        Column names to search. Non-string names are ignored.
    prefix : str
        Column prefix, e.g. "ts_".
    strict : bool, default True
        If True, a column starting with the prefix but not followed by an
        integer raises a ValueError. If False, such columns are ignored.

    Returns
    -------
    list[str]
        Matching column names sorted by their integer time step.

    Raises
    ------
    ValueError
        If strict is True and a column starts with the prefix but is not
        followed by an integer.
    """
    found = []
    for col in columns:
        if not (isinstance(col, str) and col.startswith(prefix)):
            continue
        suffix = col[len(prefix) :]
        if not suffix.isdecimal():
            if strict:
                raise ValueError(
                    f"Column '{col}' has invalid format. Expected: '{prefix}<timestep>'."
                )
            continue
        found.append((int(suffix), col))
    return [col for _, col in sorted(found)]


def _extract_timesteps(columns: list[str], prefix: str) -> list[int]:
    """Extract and sort timestep numbers from column names."""
    return sorted(int(col[len(prefix) :]) for col in _timestep_columns(columns, prefix))


def _validate_sinks(gdf: gpd.GeoDataFrame) -> None:
    """
    Validates if the provided GeoDataFrame contains the required columns.

    Parameters
    ----------
    gdf : gpd.GeoDataFrame
        The GeoDataFrame to validate.

    Raises
    ------
    ValueError
        If any required columns are missing, invalid or not numeric.
    """
    gdf_columns = set(gdf.columns)

    # Identify ts_ and flh_ columns which are obligatory
    ts_columns = _timestep_columns(gdf.columns, "ts_")
    flh_columns = _timestep_columns(gdf.columns, "flh_")

    # Defining only one of each is sufficient for single time step models
    if not ts_columns and "ts" not in gdf_columns:
        raise ValueError(
            "GeoDataFrame must contain at least one 'ts_' column or a 'ts' column."
        )
    if not flh_columns and "flh" not in gdf_columns:
        raise ValueError(
            "GeoDataFrame must contain at least one 'flh_' column or a 'flh' column."
        )

    if ts_columns or flh_columns:
        ts_steps = _extract_timesteps(ts_columns, "ts_")
        flh_steps = _extract_timesteps(flh_columns, "flh_")

        if ts_steps != flh_steps:
            raise ValueError(
                "The 'ts_' and 'flh_' columns must contain the same sequence of time steps."
            )

        expected_steps = list(range(len(ts_steps)))
        if ts_steps != expected_steps:
            raise ValueError(
                "Time step columns must start at 0 and increase by 1 without gaps."
            )

    value_columns = (ts_columns or ["ts"]) + (flh_columns or ["flh"])
    non_numeric = [
        col for col in value_columns if not pd.api.types.is_numeric_dtype(gdf[col])
    ]
    if non_numeric:
        raise ValueError(f"Columns {non_numeric} must be numeric.")
