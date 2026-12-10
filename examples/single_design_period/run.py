# -*- coding: utf-8 -*-
"""
@author: Jerry Lambert (jerry.lambert@topotherm.com); Amedeo Ceruti
(amedeo.ceruti@topotherm.com)

This file is used to optimize district heating systems with the tool topotherm
of the Chair of Energy Systems.
"""

from pathlib import Path

import numpy as np
import geopandas as gpd
import pyomo.environ as pyo
from pyomo.common.errors import ApplicationError

import topotherm as tt

DATAPATH = Path(__file__).parent / "data"
OUTPUTPATH = Path(__file__).parent / "results" / "forced"
CONFIGPATH = Path(__file__).parent / "data" / "single_source.yaml"

MODE = "forced"
SOLVER = "highs"


def main(filepath, outputpath, solver=SOLVER, mode=MODE):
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

    # write regression values into an iterable dictionary
    r_thermal_cap = {"a": gdf_edges["inv_var"].values, "b": gdf_edges["inv_fix"].values}
    r_heat_loss = {"a": gdf_edges["heat_var"].values, "b": gdf_edges["heat_fix"].values}

    # convert values for maximal thermal flow into a numpy array
    p_max_pipe_const = np.round(gdf_edges["power_flow_max"].to_numpy(dtype=float), 2)
    model_sets = tt.models.sets.create(mat)

    model = tt.models.single_timestep.create(
        matrices=mat,
        sets=model_sets,
        p_max_pipe_const=p_max_pipe_const,
        regression_inst=r_thermal_cap,
        regression_losses=r_heat_loss,
        economics=settings.economics,
        optimization_mode=mode,
    )

    opt = pyo.SolverFactory(solver)
    opt.options["mipgap"] = settings.solver.mip_gap
    try:
        opt.solve(model, tee=True)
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
        solver=SOLVER,
        mode=MODE,
    )
    print(f"Finished {OUTPUTPATH}")
