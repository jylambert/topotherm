Getting Started
===============

Modeling Workflow
-----------------

topotherm has a generic modeling workflow. First, describe the district as
nodes and edges, either as GeoPackage files or as geopandas.GeoDataFrames.
Then, modify the boundary conditions and settings to the local district ones.
Finally, the model is created, solved and postprocessed.

Examples
---------

Several examples are provided in the `./examples` folder. To run one of the
provided example scripts, run::

    cd examples/single_design_period
    python optimization_sts.py

or for the multiple design period (time steps) version::

    cd examples/multiple_design_periods
    python optimization_mts.py

An example on how to generate the input nodes and edges (GeoPackage files) for
a small district heating network from GIS files is provided at::

    ./examples/generating_inputs/
