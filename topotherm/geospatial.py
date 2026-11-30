"""Module to create nodes and edges of district heating networks from GIS files
or GeoDataFrames."""

import warnings
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import shapely
from pyproj import CRS
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree
from shapely.geometry import LineString, MultiPoint, Point
from shapely.ops import snap, split

from topotherm.utils import create_dir

# Tolerances in CRS units (meters, since a projected CRS is required)
_SNAP_TOL = 1e-6  # snapping split points onto the road network
_NODE_TOL = 1e-5  # endpoints closer than 2 * _NODE_TOL are merged into one node


# ---------------------------------------------------------------------------
# Validation helpers
# ---------------------------------------------------------------------------
def _validate_point(point: Point, name: str) -> None:
    """
    Validates that an object is a non-empty shapely Point.

    Parameters
    ----------
    point : Point
        The object to validate.
    name : str
        Name of the argument, used in the error message.

    Raises
    ------
    TypeError
        If the object is not a shapely Point.
    ValueError
        If the Point is empty.
    """
    if not isinstance(point, Point):
        raise TypeError(
            f"'{name}' must be a shapely Point, got {type(point).__name__}."
        )
    if point.is_empty:
        raise ValueError(f"'{name}' must not be an empty Point.")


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


def _timestep_columns(columns, prefix: str) -> list[str]:
    """
    Returns the columns named '<prefix><timestep>', sorted by time step.

    Parameters
    ----------
    columns : iterable
        Column names to search. Non-string names are ignored.
    prefix : str
        Column prefix, e.g. "ts_".

    Returns
    -------
    list[str]
        Matching column names sorted by their integer time step.

    Raises
    ------
    ValueError
        If a column starts with the prefix but is not followed by an integer.
    """
    found = []
    for col in columns:
        if not (isinstance(col, str) and col.startswith(prefix)):
            continue
        suffix = col[len(prefix):]
        if not suffix.isdecimal():
            raise ValueError(
                f"Column '{col}' has invalid format. Expected: '{prefix}<timestep>'."
            )
        found.append((int(suffix), col))
    return [col for _, col in sorted(found)]


def _extract_timesteps(columns: list[str], prefix: str) -> list[int]:
    """Extract and sort timestep numbers from column names."""
    return sorted(int(col[len(prefix):]) for col in _timestep_columns(columns, prefix))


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


# ---------------------------------------------------------------------------
# Geometry helpers
# ---------------------------------------------------------------------------
def _cluster_points(xy: np.ndarray, distance: float) -> tuple[np.ndarray, np.ndarray]:
    """
    Groups points that are within a distance of each other (transitively).

    Parameters
    ----------
    xy : np.ndarray
        Coordinates of shape (n, 2).
    distance : float
        Points closer than or equal to this distance end up in the same cluster.

    Returns
    -------
    labels : np.ndarray
        Cluster label of each point, shape (n,).
    centers : np.ndarray
        Mean coordinates of each cluster, shape (n_clusters, 2).
    """
    n = len(xy)
    pairs = cKDTree(xy).query_pairs(r=distance, output_type="ndarray")
    graph = coo_matrix(
        (np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(n, n)
    )
    n_clusters, labels = connected_components(graph, directed=False)
    counts = np.bincount(labels, minlength=n_clusters)
    centers = np.column_stack(
        [
            np.bincount(labels, weights=xy[:, k], minlength=n_clusters) / counts
            for k in range(2)
        ]
    )
    return labels, centers


def _nearest_edge_lines(points: gpd.GeoSeries, edges: gpd.GeoSeries) -> np.ndarray:
    """
    Shortest line from each point to its nearest edge.

    Parameters
    ----------
    points : gpd.GeoSeries
        Validated points.
    edges : gpd.GeoSeries
        Validated edges.

    Returns
    -------
    np.ndarray
        Object array of LineStrings in the positional order of points. Each line
        starts at the point and ends at the nearest point on the nearest edge.
    """
    point_geoms = points.to_numpy()
    edge_geoms = edges.to_numpy()
    point_pos, edge_pos = shapely.STRtree(edge_geoms).query_nearest(
        point_geoms, all_matches=False
    )
    if len(point_pos) != len(point_geoms):
        raise RuntimeError("Could not find a nearest edge for every point.")
    lines = np.empty(len(point_geoms), dtype=object)
    lines[point_pos] = shapely.shortest_line(
        point_geoms[point_pos], edge_geoms[edge_pos]
    )
    return lines


def _flatten_array_columns(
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


# ---------------------------------------------------------------------------
# Public geometry functions
# ---------------------------------------------------------------------------
def create_connection_lines(
    points: gpd.GeoSeries, edges: gpd.GeoSeries
) -> gpd.GeoSeries:
    """
    Creates a connection line from each point to its nearest edge

    Parameters
    ----------
    points : gpd.GeoSeries
        Points which should be connected
    edges : gpd.GeoSeries
        Edges (LineString or MultiLineString) to which the points should be connected

    Returns
    -------
    lines : gpd.GeoSeries
        Lines from each point to the nearest point on the nearest edge,
        with the same index as points
    """
    _validate_geoseries(points, {"Point"}, "points")
    _validate_geoseries(edges, {"LineString", "MultiLineString"}, "edges")
    _validate_same_crs(points, edges, "points", "edges")
    return gpd.GeoSeries(
        _nearest_edge_lines(points, edges), index=points.index, crs=points.crs
    )


def project_points_on_nearest_edges(
    points: gpd.GeoSeries, edges: gpd.GeoSeries
) -> gpd.GeoSeries:
    """
    Projects each point onto its nearest edge

    Parameters
    ----------
    points : gpd.GeoSeries
        Points which should be projected
    edges : gpd.GeoSeries
        Edges (LineString or MultiLineString) onto which the points should be projected

    Returns
    -------
    projected : gpd.GeoSeries
        Nearest point on the nearest edge for each point, with the same index as points
    """
    _validate_geoseries(points, {"Point"}, "points")
    _validate_geoseries(edges, {"LineString", "MultiLineString"}, "edges")
    _validate_same_crs(points, edges, "points", "edges")
    lines = _nearest_edge_lines(points, edges)
    return gpd.GeoSeries(
        shapely.get_point(lines, 1), index=points.index, crs=points.crs
    )


def create_connection_line(point: Point, edges: gpd.GeoSeries) -> LineString:
    """
    Creates a connection line from a single point to multiple edges

    Parameters
    ----------
    point : Point
        Single point which should be connected
    edges : gpd.GeoSeries
        Geoseries of edges (LineString or MultiLineString) to which the point
        should be connected

    Returns
    -------
    line : LineString
        A single linestring connecting the point to the nearest edge
    """
    _validate_point(point, "point")
    _validate_geoseries(edges, {"LineString", "MultiLineString"}, "edges")
    return _nearest_edge_lines(gpd.GeoSeries([point], crs=edges.crs), edges)[0]


def project_point_on_nearest_edge(point: Point, edges: gpd.GeoSeries) -> Point:
    """
    Finds the nearest point on a geoseries of edges

    Parameters
    ----------
    point : Point
        Single point which should be projected onto an edge
    edges : gpd.GeoSeries
        Geoseries of edges (LineString or MultiLineString) onto which the point
        should be projected

    Returns
    -------
    nearest_point : Point
        A single nearest point object.
    """
    _validate_point(point, "point")
    _validate_geoseries(edges, {"LineString", "MultiLineString"}, "edges")
    line = _nearest_edge_lines(gpd.GeoSeries([point], crs=edges.crs), edges)[0]
    return shapely.get_point(line, 1)


def create_edge_between_nearest_point(
    points1: gpd.GeoSeries,
    points2: gpd.GeoSeries,
    crs: str | int | CRS = "EPSG:25832",
) -> gpd.GeoSeries:
    """
    Creates an edge for each points1 to the nearest points2

    Parameters
    ----------
    points1 : gpd.GeoSeries
        Series of points which should be connected to the nearest points2
    points2 : gpd.GeoSeries
        Series of points to which should be connected the points1
    crs : str | int | pyproj.CRS, default "EPSG:25832"
        CRS assigned to the output if neither input has a CRS

    Returns
    -------
    lines_gs : gpd.GeoSeries
        Geoseries of lines connecting points1 to points2, with the same index
        as points1
    """
    _validate_geoseries(points1, {"Point"}, "points1")
    _validate_geoseries(points2, {"Point"}, "points2")
    _validate_same_crs(points1, points2, "points1", "points2")

    xy1 = shapely.get_coordinates(points1.to_numpy())
    xy2 = shapely.get_coordinates(points2.to_numpy())

    # Use cKDTree for efficient nearest-neighbor search
    _, nearest = cKDTree(xy2).query(xy1)
    lines = shapely.linestrings(np.stack([xy1, xy2[nearest]], axis=1))

    out_crs = points1.crs if points1.crs is not None else crs
    return gpd.GeoSeries(lines, index=points1.index, crs=out_crs)


# ---------------------------------------------------------------------------
# Network creation
# ---------------------------------------------------------------------------
def connect_sinks_from_gdfs(
    sinks: gpd.GeoDataFrame,
    roads: gpd.GeoDataFrame,
    sources: gpd.GeoDataFrame,
    buffer: float = 2.5,
    crs: str | int | CRS = "EPSG:25832",
) -> tuple[gpd.GeoDataFrame, gpd.GeoDataFrame]:
    """Process geodata of sinks, roads, and sources to create nodes and edges
    for district heating network optimization. Connects sources and sinks to
    the road network by shortest path, merges nearby connection points, and
    splits roads at the connection points.

    Parameters
    ----------
    sinks : gpd.GeoDataFrame
        GeoDataFrame containing heat sink locations (points or polygons, their
        centroid is used). Needs to have columns for time series data
        (e.g., ``ts_0``, ``ts_1``, ...) of heating demand in kW and full load
        hours (e.g., ``flh_0``, ``flh_1``, ...) in h/year. For a single time
        step, ``ts`` and ``flh`` are sufficient.
    roads : gpd.GeoDataFrame
        GeoDataFrame containing the road network (LineString or MultiLineString).
    sources : gpd.GeoDataFrame
        GeoDataFrame containing heat source locations (points).
    buffer : float
        Buffer radius in meters for aggregating connection points: connection
        points closer than 2 * buffer are merged.
    crs : str | int | pyproj.CRS
        Projected coordinate reference system (units in meters) to which all
        geodata is reprojected.

    Returns
    -------
    gdf_nodes : gpd.GeoDataFrame
        Node information. Columns: node_id, type ("internal", "source", "sink"),
        geometry, q_snk and flh_snk (one array per node with one value per time
        step, NaN for non-sinks).
    gdf_edges : gpd.GeoDataFrame
        Edge information. Columns: edge_id, length, geometry, start_node,
        end_node, dn_min, dn_max.

    Raises
    ------
    ValueError
        If the inputs are invalid, have no CRS, crs is not projected or buffer
        is not positive.
    """
    target_crs = CRS.from_user_input(crs)
    if not target_crs.is_projected:
        raise ValueError(
            f"crs must be a projected CRS with units in meters, got '{target_crs.name}'."
        )
    if buffer <= 0:
        raise ValueError(f"buffer must be positive, got {buffer}.")
    _validate_sinks(sinks)

    # Reproject all inputs so that crs, buffer and tolerances are valid
    sinks = sinks.to_crs(target_crs)
    roads = roads.to_crs(target_crs)
    sources = sources.to_crs(target_crs)

    road_lines = roads.geometry.reset_index(drop=True)
    source_points = sources.geometry.reset_index(drop=True)
    sink_points = sinks.centroid.reset_index(drop=True)
    _validate_geoseries(road_lines, {"LineString", "MultiLineString"}, "roads")
    _validate_geoseries(source_points, {"Point"}, "sources")
    _validate_geoseries(sink_points, {"Point"}, "sinks")

    n_src, n_snk = len(source_points), len(sink_points)

    # Sources first, then sinks: same order as in the node table
    src_snk = gpd.GeoSeries(
        np.concatenate([source_points.to_numpy(), sink_points.to_numpy()]),
        crs=target_crs,
    )

    # 1. Connection points: nearest point on the road network for each source/sink
    connection_points = project_points_on_nearest_edges(src_snk, road_lines)

    # 2. Merge connection points closer than 2 * buffer and project the
    #    cluster centers back onto the road network
    _, merged_xy = _cluster_points(
        shapely.get_coordinates(connection_points.to_numpy()), 2 * buffer
    )
    split_points = project_points_on_nearest_edges(
        gpd.GeoSeries(shapely.points(merged_xy), crs=target_crs), road_lines
    )

    # 3. Split roads at the split points (union_all also nodes roads at crossings)
    split_multipoint = MultiPoint(list(split_points))
    snapped_roads = snap(road_lines.union_all(), split_multipoint, tolerance=_SNAP_TOL)
    pieces = shapely.get_parts(split(snapped_roads, split_multipoint))
    pieces = pieces[(shapely.get_type_id(pieces) == 1) & ~shapely.is_empty(pieces)]
    if len(pieces) == 0:
        raise ValueError("The road network contains no usable line segments.")

    # 4. Internal nodes: merge segment endpoints closer than 2 * _NODE_TOL
    start_xy = shapely.get_coordinates(shapely.get_point(pieces, 0))
    end_xy = shapely.get_coordinates(shapely.get_point(pieces, -1))
    labels, cluster_xy = _cluster_points(np.vstack([start_xy, end_xy]), 2 * _NODE_TOL)
    start_lbl, end_lbl = labels[: len(pieces)], labels[len(pieces):]

    # Segments starting and ending at the same node (closed rings, segments
    # shorter than the tolerance) cannot carry flow between nodes
    self_loop = start_lbl == end_lbl
    n_closed = int((shapely.length(pieces[self_loop]) > 2 * _NODE_TOL).sum())
    if n_closed:
        warnings.warn(
            f"{n_closed} closed road segment(s) start and end at the same node "
            "and were dropped."
        )
    pieces = pieces[~self_loop]
    start_lbl, end_lbl = start_lbl[~self_loop], end_lbl[~self_loop]
    if len(pieces) == 0:
        raise ValueError("The road network contains no usable line segments.")

    # Keep only nodes used by remaining segments, re-indexed from 0
    used, inverse = np.unique(np.concatenate([start_lbl, end_lbl]), return_inverse=True)
    inverse = inverse.reshape(-1)
    internal_xy = cluster_xy[used]
    n_internal = len(internal_xy)
    n_road = len(pieces)
    road_start, road_end = inverse[:n_road], inverse[n_road:]

    # Move segment endpoints exactly onto their node
    coords, idx = shapely.get_coordinates(pieces, return_index=True)
    positions = np.arange(n_road)
    coords[np.searchsorted(idx, positions, side="left")] = internal_xy[road_start]
    coords[np.searchsorted(idx, positions, side="right") - 1] = internal_xy[road_end]
    road_geoms = shapely.linestrings(coords, indices=idx)

    node_tree = cKDTree(internal_xy)
    dist, _ = node_tree.query(shapely.get_coordinates(split_points.to_numpy()))
    n_unsplit = int((dist > 2 * _NODE_TOL).sum())
    if n_unsplit:
        warnings.warn(
            f"{n_unsplit} connection point(s) could not be inserted into the road "
            "network; the affected sources/sinks are connected to the nearest "
            "existing node instead."
        )

    # 5. Connection edges: each source/sink to its nearest internal node
    src_snk_xy = shapely.get_coordinates(src_snk.to_numpy())
    _, nearest = node_tree.query(src_snk_xy)
    conn_geoms = shapely.linestrings(np.stack([src_snk_xy, internal_xy[nearest]], axis=1))
    conn_start = n_internal + np.arange(n_src + n_snk)

    # 6. Nodes: internal, then sources, then sinks
    node_ids = np.array(
        [f"node_{i:05d}" for i in range(n_internal + n_src + n_snk)]
    )
    gdf_nodes = gpd.GeoDataFrame(
        {
            "node_id": node_ids,
            "type": ["internal"] * n_internal + ["source"] * n_src + ["sink"] * n_snk,
        },
        geometry=np.concatenate([shapely.points(internal_xy), src_snk.to_numpy()]),
        crs=target_crs,
    )

    # 7. Edges: road segments, then connection lines
    edge_geoms = np.concatenate([road_geoms, conn_geoms])
    gdf_edges = gpd.GeoDataFrame(
        {
            "edge_id": [f"edge_{i:05d}" for i in range(len(edge_geoms))],
            "length": shapely.length(edge_geoms),
        },
        geometry=edge_geoms,
        crs=target_crs,
    )
    gdf_edges["start_node"] = node_ids[np.concatenate([road_start, conn_start])]
    gdf_edges["end_node"] = node_ids[np.concatenate([road_end, nearest])]
    gdf_edges["dn_min"] = np.nan
    gdf_edges["dn_max"] = np.nan

    # 8. Heat demand and full load hours per node (NaN for non-sinks)
    ts_columns = _timestep_columns(sinks.columns, "ts_") or ["ts"]
    flh_columns = _timestep_columns(sinks.columns, "flh_") or ["flh"]
    q_snk = np.round(sinks[ts_columns].to_numpy(dtype=float), 2)
    flh_snk = np.round(sinks[flh_columns].to_numpy(dtype=float), 2)

    n_steps = len(ts_columns)
    n_other = n_internal + n_src
    gdf_nodes["q_snk"] = pd.Series(
        [np.full(n_steps, np.nan) for _ in range(n_other)] + list(q_snk),
        index=gdf_nodes.index,
        dtype=object,
    )
    gdf_nodes["flh_snk"] = pd.Series(
        [np.full(n_steps, np.nan) for _ in range(n_other)] + list(flh_snk),
        index=gdf_nodes.index,
        dtype=object,
    )

    return gdf_nodes, gdf_edges


def from_gisfiles(
    inputpaths: dict[str, str | Path],
    outputpath: str | Path,
    buffer: float = 2.5,
    crs: str | int | CRS = "EPSG:25832",
) -> None:
    """
    Creates nodes and edges of a district heating network from a set of GIS
    files, such as shapefiles or geopackage files. Needs three files as input:
    edges (street layout), heat sources and heat sinks.

    Parameters
    ----------
    inputpaths : dict[str, str | Path]
        Paths to the geodata files for the street layout, heat sinks and heat
        sources. Each file needs to be formatted correctly and have a CRS set.
        Example:
        {"edges": "path/to/edges.shp",
        "sinks": "path/to/sinks.shp",
        "sources": "path/to/sources.gpkg"}
    outputpath : str | Path
        Path to the result folder
    buffer : float
        Radius of the buffer in meters, which is used to aggregate connection points
    crs : str | int | pyproj.CRS
        Projected coordinate reference system to which all files are projected.
        Default is "EPSG:25832" (ETRS89 / UTM zone 32N)

    Returns
    -------
    None
        Saves nodes.gpkg and edges.gpkg to outputpath. The array columns q_snk
        and flh_snk are written as one column per time step
        (q_snk_0, q_snk_1, ..., flh_snk_0, ...).
    """
    required = {"edges", "sinks", "sources"}
    missing = required - inputpaths.keys()
    if missing:
        raise ValueError(
            f"inputpaths keys {list(inputpaths)} are missing {sorted(missing)}; "
            f"required are {sorted(required)}."
        )
    outputpath = Path(outputpath)

    # Loading GIS files
    sinks = gpd.read_file(inputpaths["sinks"])
    edges = gpd.read_file(inputpaths["edges"])
    sources = gpd.read_file(inputpaths["sources"])

    # Processing geodata
    gdf_nodes, gdf_edges = connect_sinks_from_gdfs(
        sinks, edges, sources, buffer=buffer, crs=crs
    )

    # Saving results
    create_dir(outputpath)
    gdf_edges.to_file(outputpath / "edges.gpkg")
    _flatten_array_columns(gdf_nodes, ["q_snk", "flh_snk"]).to_file(
        outputpath / "nodes.gpkg"
    )