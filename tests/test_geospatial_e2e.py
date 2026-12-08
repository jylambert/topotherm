"""End-to-end tests on the example networks (read from GeoPackage).

- sts: 1 time step, 200 point sinks, 1 source, 97 road features
- mts: 4 time steps, 50 building polygons as sinks, 2 sources, 49 road features

Values marked "hand-checked" were computed from GeoJSON exports of these
files, independently of topotherm.
"""

import warnings
from pathlib import Path
from types import SimpleNamespace

import geopandas as gpd
import numpy as np
import pandas as pd
import pytest
import shapely
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

from topotherm import geospatial as geo
from topotherm.create_matrices import create_matrices_from_gdf

CRS = "EPSG:25832"
EPSG = 25832
BUFFER = 2.5
TOL = 1e-6

EXAMPLES = Path(__file__).parent  / "gis_data"

CASES = {
    "sts": {
        "files": {
            "sinks": "district_sts/sinks.gpkg",
            "edges": "district_sts/edges.gpkg",
            "sources": "district_sts/sources.gpkg",
        },
        "n_sinks": 200,
        "n_sources": 1,
        "n_roads": 97,
        "n_steps": 1,
        "sink_geom": "Point",
        # hand-checked: source location and its distance to the nearest road
        "sources": [((561269.605876, 5568524.949649), 78.31)],
        # hand-checked sink rows: (q_snk, flh_snk) rounded to 2 decimals
        "sinks": {
            0: ([14.14], [2391.07]),
            134: ([71.09], [2391.07]),
            199: ([12.13], [2603.48]),
        },
        "flh_src": None,
    },
    "mts": {
        "files": {
            "sinks": "district_mts/sinks.gpkg",
            "edges": "district_mts/edges.gpkg",
            "sources": "district_mts/sources.gpkg",
        },
        "n_sinks": 50,
        "n_sources": 2,
        "n_roads": 49,
        "n_steps": 4,
        "sink_geom": "Polygon",
        "sources": [
            ((756718.717251, 5387970.711990), 66.12),
            ((756706.652777, 5388624.779863), 40.96),
        ],
        "sinks": {
            0: ([3.02, 11.04, 19.96, 27.88], [5039, 2557, 1164, 0]),
            49: ([1.74, 6.37, 11.51, 16.08], [5039, 2557, 1164, 0]),
        },
        # hand-checked: all sources share the same full load hours per step
        "flh_src": [5039.0, 2557.0, 1164.0, 0.0],
    },
}


# ---------------------------------------------------------------------------
# Fixture: run from_gisfiles once per network
# ---------------------------------------------------------------------------
@pytest.fixture(scope="module", params=sorted(CASES))
def case(request, tmp_path_factory):
    spec = CASES[request.param]
    paths = {key: EXAMPLES / rel for key, rel in spec["files"].items()}
    missing = [str(p) for p in paths.values() if not p.exists()]
    if missing:
        pytest.skip(f"example data not found: {missing}")

    out = tmp_path_factory.mktemp(request.param) / "results"
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        geo.from_gisfiles(inputpaths=paths, outputpath=out, buffer=BUFFER, crs=CRS)

    geo_file = Path(geo.__file__).resolve()
    nodes = gpd.read_file(out / "nodes.gpkg")
    edges = gpd.read_file(out / "edges.gpkg")
    return SimpleNamespace(
        name=request.param,
        spec=spec,
        out=out,
        inputs={key: gpd.read_file(p) for key, p in paths.items()},
        nodes=nodes,
        edges=edges,
        mat=create_matrices_from_gdf(nodes, edges),
        warnings=[
            str(w.message) for w in caught if Path(w.filename).resolve() == geo_file
        ],
    )


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
def geoms_of(nodes, ids):
    return nodes.set_index("node_id").geometry.loc[list(ids)].to_numpy()


def connection_edges(nodes, edges):
    external = nodes.loc[nodes["type"] != "internal", "node_id"]
    return edges[edges["start_node"].isin(external)]


def road_lines(case):
    return gpd.GeoSeries(
        case.inputs["edges"].to_crs(CRS).geometry.to_numpy(), crs=CRS
    )


def input_values(sinks):
    ts = timestep_columns(sinks.columns, "ts_") or ["ts"]
    flh = timestep_columns(sinks.columns, "flh_") or ["flh"]
    return (
        np.round(sinks[ts].to_numpy(dtype=float), 2),
        np.round(sinks[flh].to_numpy(dtype=float), 2),
    )


def timestep_columns(columns, prefix):
    """Local stand-in for the private topotherm.validators._timestep_columns."""
    return sorted(
        col
        for col in columns
        if isinstance(col, str)
        and col.startswith(prefix)
        and col[len(prefix) :].isdecimal()
    )


def n_components(nodes, edges):
    idx = pd.Index(nodes["node_id"])
    start = idx.get_indexer(edges["start_node"])
    end = idx.get_indexer(edges["end_node"])
    graph = coo_matrix(
        (np.ones(len(start)), (start, end)), shape=(len(idx), len(idx))
    )
    return connected_components(graph, directed=False)[0]


# ---------------------------------------------------------------------------
# Inputs and outputs
# ---------------------------------------------------------------------------
def test_input_files(case):
    spec, inputs = case.spec, case.inputs
    assert len(inputs["sinks"]) == spec["n_sinks"]
    assert len(inputs["sources"]) == spec["n_sources"]
    assert len(inputs["edges"]) == spec["n_roads"]
    for gdf in inputs.values():
        assert gdf.crs.to_epsg() == EPSG
    assert set(inputs["sinks"].geom_type) == {spec["sink_geom"]}
    assert set(inputs["sources"].geom_type) == {"Point"}
    sink_cols = inputs["sinks"].columns
    assert len(timestep_columns(sink_cols, "ts_")) == spec["n_steps"]
    assert len(timestep_columns(sink_cols, "flh_")) == spec["n_steps"]


def test_no_warnings(case):
    assert not case.warnings, f"topotherm warned on the example data: {case.warnings}"


def test_output_columns(case):
    n_steps = case.spec["n_steps"]
    expected = {f"{n}_{t}" for n in ("q_snk", "flh_snk") for t in range(n_steps)}
    assert expected <= set(case.nodes.columns)
    assert not {"q_snk", "flh_snk"} & set(case.nodes.columns)
    assert case.nodes.crs.to_epsg() == EPSG
    assert case.edges.crs.to_epsg() == EPSG

    non_sinks = case.nodes["type"] != "sink"
    assert case.nodes.loc[non_sinks, sorted(expected)].isna().all().all()
    assert case.edges[["dn_min", "dn_max"]].isna().all().all()


# ---------------------------------------------------------------------------
# Network
# ---------------------------------------------------------------------------
def test_sources_and_sinks_keep_location_and_order(case):
    nodes = case.nodes
    src = nodes.loc[nodes["type"] == "source"].geometry.to_numpy()
    snk = nodes.loc[nodes["type"] == "sink"].geometry.to_numpy()
    assert len(src) == case.spec["n_sources"]
    assert len(snk) == case.spec["n_sinks"]
    expected_src = case.inputs["sources"].to_crs(CRS).geometry.to_numpy()
    expected_snk = case.inputs["sinks"].to_crs(CRS).centroid.to_numpy()
    assert shapely.distance(src, expected_src).max() < TOL
    assert shapely.distance(snk, expected_snk).max() < TOL


def test_one_connection_per_source_and_sink(case):
    nodes, edges = case.nodes, case.edges
    conn = connection_edges(nodes, edges)
    assert len(conn) == case.spec["n_sources"] + case.spec["n_sinks"]
    assert conn["start_node"].is_unique

    internal = set(nodes.loc[nodes["type"] == "internal", "node_id"])
    assert set(conn["end_node"]) <= internal
    road = edges.drop(conn.index)
    assert set(road["start_node"]) | set(road["end_node"]) <= internal


def test_network_is_connected(case):
    assert n_components(case.nodes, case.edges) == 1


def test_edges_match_node_geometry(case):
    nodes, edges = case.nodes, case.edges
    assert nodes["node_id"].is_unique
    assert edges["edge_id"].is_unique
    lines = edges.geometry.to_numpy()
    start, end = shapely.get_point(lines, 0), shapely.get_point(lines, -1)
    assert shapely.distance(start, geoms_of(nodes, edges["start_node"])).max() < TOL
    assert shapely.distance(end, geoms_of(nodes, edges["end_node"])).max() < TOL
    np.testing.assert_allclose(edges["length"], shapely.length(lines), atol=TOL)
    assert (edges["start_node"] != edges["end_node"]).all()


def test_road_length_is_preserved(case):
    road = case.edges.drop(connection_edges(case.nodes, case.edges).index)
    expected = road_lines(case).union_all().length
    assert road["length"].sum() == pytest.approx(expected, abs=1e-2)
    assert (road["length"] > 0).all()


def test_no_duplicate_edges(case):
    edges = case.edges
    keys = pd.Series(
        ["|".join(sorted(p)) for p in zip(edges["start_node"], edges["end_node"])],
        index=edges.index,
    )
    for _, group in edges.groupby(keys):
        geoms = group.geometry.to_numpy()
        for i in range(len(geoms)):
            for j in range(i + 1, len(geoms)):
                assert not geoms[i].equals(geoms[j]), "duplicate edge geometry"


def test_internal_nodes_lie_on_roads(case):
    roads = road_lines(case).union_all()
    internal = case.nodes.loc[case.nodes["type"] == "internal"].geometry.to_numpy()
    assert shapely.distance(internal, roads).max() < 1e-4


def test_connections_are_perpendicular_unless_merged(case):
    """A source/sink whose road connection point has no other connection
    point within 2 * buffer must connect at its distance to the road; no
    connection can be shorter than that distance."""
    nodes, edges = case.nodes, case.edges
    ext = nodes[nodes["type"] != "internal"]
    points = gpd.GeoSeries(ext.geometry.to_numpy(), crs=CRS)
    roads = road_lines(case)

    projected = geo.project_points_on_nearest_edges(points, roads)
    xy = shapely.get_coordinates(projected.to_numpy())
    pairs = cKDTree(xy).query_pairs(2 * BUFFER, output_type="ndarray")
    merged = np.zeros(len(xy), dtype=bool)
    merged[pairs.ravel()] = True

    d_road = shapely.distance(points.to_numpy(), roads.union_all())
    length = (
        connection_edges(nodes, edges)
        .set_index("start_node")
        .loc[ext["node_id"], "length"]
        .to_numpy()
    )
    assert (~merged).any()
    np.testing.assert_allclose(length[~merged], d_road[~merged], atol=1e-4)
    assert (length >= d_road - 1e-4).all()


def test_hand_checked_source_connections(case):
    nodes = case.nodes
    src = nodes[nodes["type"] == "source"]
    conn = connection_edges(nodes, case.edges).set_index("start_node")
    for node_id, geom, (xy, dist) in zip(
        src["node_id"], src.geometry, case.spec["sources"]
    ):
        assert geom.distance(shapely.Point(xy)) < 1e-3
        assert conn.loc[node_id, "length"] == pytest.approx(dist, abs=0.05)


# ---------------------------------------------------------------------------
# Matrices
# ---------------------------------------------------------------------------
def test_incidence_matches_edges(case):
    nodes, edges, mat = case.nodes, case.edges, case.mat
    idx = pd.Index(nodes["node_id"])
    start = idx.get_indexer(edges["start_node"])
    end = idx.get_indexer(edges["end_node"])
    cols = np.arange(len(edges))
    assert mat["a_i"].shape == (len(nodes), len(edges))
    assert (mat["a_i"][start, cols] == 1).all()
    assert (mat["a_i"][end, cols] == -1).all()
    assert np.count_nonzero(mat["a_i"]) == 2 * len(edges)
    np.testing.assert_allclose(mat["l_i"], edges["length"])

    types = nodes["type"].to_numpy()
    src_rows = np.flatnonzero(types == "source")
    snk_rows = np.flatnonzero(types == "sink")
    assert mat["a_src"].shape == (len(nodes), len(src_rows))
    assert mat["a_snk"].shape == (len(nodes), len(snk_rows))
    np.testing.assert_array_equal(mat["a_src"][src_rows, np.arange(len(src_rows))], -1)
    np.testing.assert_array_equal(mat["a_snk"][snk_rows, np.arange(len(snk_rows))], 1)
    assert np.count_nonzero(mat["a_src"]) == len(src_rows)
    assert np.count_nonzero(mat["a_snk"]) == len(snk_rows)


def test_demand_matches_input(case):
    # Only ts_<t>/flh_<t> are used; the extra 'flh' column in mts is ignored.
    q, flh = input_values(case.inputs["sinks"])
    assert case.mat["q_snk"].shape == (case.spec["n_sinks"], case.spec["n_steps"])
    np.testing.assert_allclose(case.mat["q_snk"], q)
    np.testing.assert_allclose(case.mat["flh_snk"], flh)
    for row, (q_row, flh_row) in case.spec["sinks"].items():
        np.testing.assert_allclose(case.mat["q_snk"][row], q_row)
        np.testing.assert_allclose(case.mat["flh_snk"][row], flh_row)


def test_flh_src(case):
    flh_src, n_src = case.mat["flh_src"], case.spec["n_sources"]
    assert flh_src.shape == (n_src, case.spec["n_steps"])
    assert (flh_src == flh_src[0]).all()

    q, flh = input_values(case.inputs["sinks"])
    total = q.sum(axis=0)
    weighted = np.divide(
        (q * flh).sum(axis=0), total, out=np.zeros_like(total), where=total > 0
    )
    np.testing.assert_allclose(flh_src[0], np.round(weighted, 2))

    has_demand = total > 0
    assert (flh_src[0, has_demand] >= flh[:, has_demand].min(axis=0) - 0.01).all()
    assert (flh_src[0, has_demand] <= flh[:, has_demand].max(axis=0) + 0.01).all()

    if case.spec["flh_src"] is not None:
        np.testing.assert_allclose(flh_src, np.tile(case.spec["flh_src"], (n_src, 1)))


# ---------------------------------------------------------------------------
# Determinism and file round trip
# ---------------------------------------------------------------------------
def test_files_match_in_memory_result(case):
    nodes, edges = geo.connect_sinks_from_gdfs(
        case.inputs["sinks"],
        case.inputs["edges"],
        case.inputs["sources"],
        buffer=BUFFER,
        crs=CRS,
    )
    for col in ("node_id", "type"):
        assert list(nodes[col]) == list(case.nodes[col])
    for col in ("edge_id", "start_node", "end_node"):
        assert list(edges[col]) == list(case.edges[col])

    mat = create_matrices_from_gdf(nodes, edges)
    for key in ("a_i", "a_src", "a_snk"):
        np.testing.assert_array_equal(mat[key], case.mat[key])
    for key in ("l_i", "q_snk", "flh_snk", "flh_src"):
        np.testing.assert_allclose(mat[key], case.mat[key])