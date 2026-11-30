from pathlib import Path
import topotherm as tt

# set crs
CRS = "EPSG:25832"

# read raw geodataframes
current_path = Path(__file__).parent.resolve()
gdf_sinks = current_path / "district_mts" / "sinks.gpkg"
gdf_edges = current_path / "district_mts" / "edges.gpkg"
gdf_supply = current_path / "district_mts" / "sources.gpkg"

# store in dict for import function
inputpaths = {"sinks": gdf_sinks, "edges": gdf_edges, "sources": gdf_supply}
outputpaths = current_path / "results" / "mts"

# store in dict for import function
inputpaths = {"sinks": gdf_sinks, "edges": gdf_edges, "sources": gdf_supply}

outputpaths = current_path / "results"

tt.geospatial.from_gisfiles(
    inputpaths=inputpaths, outputpath=outputpaths, buffer=2.5, crs=CRS
)

