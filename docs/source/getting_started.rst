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
    python run.py

or for the multiple design period (time steps) version::

    cd examples/multiple_design_periods
    python run.py

An example on how to generate the input nodes and edges (GeoPackage files) for
a small district heating network from GIS files is provided at::

    ./examples/generating_inputs/from_gisfiles.py

Optimization Modes
------------------

All optimization models of topotherm run in one of three modes, selected with
the ``optimization_mode`` argument of ``tt.models.single_timestep.create`` and
``tt.models.multi_timestep.create``:

**Forced** (``"forced"``) designs a network that must reach every consumer.
The connection of each consumer is fixed, and the model decides the network
topology, pipe directions and pipe capacities under the constraint that the
full heat demand is supplied in every time step. Use it to design the network
of a district where all buildings are connected, e.g. for a municipality with
a mandatory connection.

**Economic** (``"economic"``) lets the model decide which consumers to
connect. The demand of a consumer only enters the balance if its connection
is built, and the objective maximizes the revenue
(``economics.heat_price``) minus network investment and operating costs.
Use it to evaluate which consumers are profitable to connect.

**Sensitivity** (``"sensitivity"``) also leaves connections optional, but
requires a minimum total amount of delivered heat energy: the user provides
``sets["q_snk_tot"]`` (in kWh), and the model supplies at least this quota at
minimum cost. It is intended for sensitivity analyses of connection decisions
under a coverage constraint; resulting economics are sensitivity values and
not regression targets.

Data Layout for Multiple Design Periods
----------------------------------------

The multiple design periods (multi time step) model operates on one demand
value per consumer and time step. In the input files, each sink therefore
carries the columns ``q_snk_0 ... q_snk_{n-1}`` and
``flh_snk_0 ... flh_snk_{n-1}`` (or the array columns ``q_snk`` and
``flh_snk`` when using geopandas.GeoDataFrames), with ``n`` the number of
time steps.

In the YAML settings file, the economics that vary over time gain one entry
per time step: ``economics.source_price`` holds one price list per source,
with one entry per time step. Per-source investment and capacity parameters
(``source_c_inv``, ``source_max_power``, ...) stay as one entry per source.
The full load hours of the sources (``flh_src``) are derived automatically
as the demand-weighted mean of the sinks per time step. See
``examples/multiple_design_periods/data/multiple_source.yaml`` and the
GeoPackage files next to it for a complete example with four design periods.
