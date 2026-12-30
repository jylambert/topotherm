# -*- coding: utf-8 -*-
"""
@author: Jerry Lambert (jerry.lambert@topotherm.com); Amedeo Ceruti
(amedeo.ceruti@topotherm.com)

This file is used to optimize district heating systems with the tool topotherm.
"""

from pathlib import Path

import numpy as np
import geopandas as gpd
from pyomo.contrib.solver.common.factory import SolverFactory
from pyomo.common.errors import ApplicationError

import topotherm as tt

DATAPATH = Path(__file__).parent / "data"
OUTPUTPATH = Path(__file__).parent / "results" / "forced"
CONFIGPATH = Path(__file__).parent / "data" / "single_source.yaml"

MODE = "forced"


def main(filepath, outputpath, mode=MODE):
    """Run the single design period workflow.

    Set MODE = "economic" for economic optimization and adjust
    ``settings.economics.heat_price`` as needed.
    """

    outputpath.mkdir(parents=True, exist_ok=True)
    settings = tt.settings.load(CONFIGPATH)

    gdf_nodes = gpd.read_file(filepath / "nodes.gpkg")
    gdf_edges = gpd.read_file(filepath / "edges.gpkg")
    gdf_nodes = tt.utils.load_array_columns(gdf_nodes, ["q_snk", "flh_snk"])

    gdf_edges["dn_min"] = np.nan
    gdf_edges["dn_max"] = np.nan

    gdf_edges = tt.preprocessing.assign_pipe_parameters(gdf_edges, settings)
    mat = tt.create_matrices.create_matrices_from_gdf(gdf_nodes, gdf_edges)
    model_sets = tt.models.sets.create(mat)

    model = tt.models.single_timestep.create(
        matrices=mat,
        sets=model_sets,
        economics=settings.economics,
        optimization_mode=mode,
    )

    solver = settings.solver.name
    opt = SolverFactory(solver)
    try:
        opt.solve(
            model,
            time_limit=settings.solver.time_limit,
            rel_gap=settings.solver.mip_gap,
            tee=settings.solver.tee,
        )
    except ApplicationError:
        print(
            f"Solver '{solver}' is not available. "
            "Install it with `pip install highspy` (HiGHS) "
            "or `pip install pyscipopt` (SCIP)."
        )
        raise
    model.write(str(outputpath / "model.mps"), format="mps")

    gdf_edges = tt.postprocessing.postprocess_edges(model, gdf_edges)
    gdf_nodes = tt.postprocessing.postprocess_nodes(model, mat, gdf_nodes, gdf_edges)

    tt.postprocessing.save_results(model, gdf_nodes, gdf_edges, outputpath)

    return


if __name__ == "__main__":
    main(
        filepath=DATAPATH,
        outputpath=OUTPUTPATH,
        mode=MODE,
    )
    print(f"Finished {OUTPUTPATH}")
