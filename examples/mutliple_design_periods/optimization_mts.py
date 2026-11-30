# -*- coding: utf-8 -*-
"""
@author: Jerry Lambert (jerry.lambert@tum.de); Amedeo Ceruti
(amedeo.ceruti@tum.de)

This file is used to optimize district heating systems with the tool topotherm
of the Chair of Energy Systems.
"""

from pathlib import Path

import numpy as np
import geopandas as gpd
import pyomo.environ as pyo

import topotherm as tt

DATAPATH = Path(__file__).parent / "data"
OUTPUTPATH = Path(__file__).parent / "results" / "mts" / "forced"
CONFIGPATH = Path(__file__).parent / "data" / "multiple_source.yaml"

MODE = "forced"
SOLVER = "scip"
F_SRC = 1.2  # upper limit for each heat source


def main(
        filepath,
        outputpath,
        solver="scip",
        mode="forced"):

    tt.utils.create_dir(outputpath)
    settings = tt.settings.load(CONFIGPATH)

    gdf_nodes = gpd.read_file(filepath / "nodes.gpkg")
    gdf_edges = gpd.read_file(filepath / "edges.gpkg")
    gdf_nodes = tt.utils.load_array_columns(gdf_nodes, ["q_snk", "flh_snk"])

    gdf_edges = tt.preprocessing.assign_pipe_parameters(gdf_edges, settings)
    mat = tt.create_matrices.create_matrices_from_gdf(gdf_nodes, gdf_edges)

    # write regression values into an iterable dictionary
    r_thermal_cap = {'a': gdf_edges['inv_var'].values, 'b': gdf_edges['inv_fix'].values}
    r_heat_loss = {'a': gdf_edges['heat_var'].values, 'b': gdf_edges['heat_fix'].values}

    # convert values for maximal thermal flow into a numpy array
    p_max_pipe_const = np.round(gdf_edges['power_flow_max'].to_numpy(dtype=float), 2)
    model_sets = tt.models.sets.create(mat)

    model = tt.models.multi_timestep.create(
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
    opt.solve(model, tee=True)
    model.write(str(outputpath / "model.mps"), format="mps")

    r = tt.postprocessing.extract_results(model)
    gdf_edges = tt.postprocessing.postprocess_edges(model, mat, r, gdf_edges)
    gdf_nodes = tt.postprocessing. postprocess_nodes(mat, r, gdf_nodes, gdf_edges)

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