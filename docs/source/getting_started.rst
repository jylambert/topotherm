Getting Started
===============

Modeling Workflow
-----------------

topotherm has a generic modeling workflow, with minimal features relying on files.
First, describe the district as
nodes and edges, either as GeoPackage files or as geopandas.GeoDataFrames.
Then, modify the boundary conditions and settings to the local district ones.
Finally, the model is created, solved and postprocessed.

Examples
---------

Examples are provided in the `./examples` folder. To run one of the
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
time steps. This is a rudimentary but simple approach, which will
be changed in the future.

In the YAML settings file, the economics that vary over time gain one entry
per time step: ``economics.source_price`` holds one price list per source,
with one entry per time step. Per-source investment and capacity parameters
(``source_c_inv``, ``source_max_power``, ...) stay as one entry per source.
The full load hours of the sources (``flh_src``) are derived automatically
as the demand-weighted mean of the sinks per time step. See
``examples/multiple_design_periods/data/multiple_source.yaml`` and the
GeoPackage files next to it for a complete example with four design periods.

Input and Output Data Schema
----------------------------

All spatial inputs and outputs use standard GIS formats (GeoPackage ``.gpkg``)
in a projected CRS with meter units (default ``EPSG:25832``, be consistent).

Raw GIS inputs (for ``topotherm.geospatial.from_gisfiles``)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. list-table::
   :header-rows: 1

   * - File / GeoDataFrame
     - Geometry
     - Required columns
     - Units / Notes
   * - ``edges`` (roads)
     - ``LineString`` or ``MultiLineString``
     - ``geometry``
     - Road network centerline in a projected CRS (m)
   * - ``sources``
     - ``Point``
     - ``geometry``
     - Heat source locations
   * - ``sinks``
     - ``Point`` or ``Polygon`` (centroid used)
     - ``ts`` & ``flh`` (STS), or ``ts_0 ... ts_{n-1}`` & ``flh_0 ... flh_{n-1}`` (MTS)
     - ``ts``: thermal power demand in kW; ``flh``: full load hours in h/year

Model inputs (``nodes.gpkg`` and ``edges.gpkg``)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Produced by ``topotherm.geospatial.from_gisfiles`` (or built directly as
``geopandas.GeoDataFrame`` objects via ``connect_sinks_from_gdfs``):

.. list-table::
   :header-rows: 1

   * - Layer
     - Column
     - Type
     - Unit / Description
   * - ``nodes``
     - ``node_id``
     - ``str`` (unique)
     - Node identifier (e.g. ``node_00000``)
   * - ``nodes``
     - ``type``
     - ``str``
     - One of ``"internal"``, ``"source"``, ``"sink"``
   * - ``nodes``
     - ``q_snk_0 ... q_snk_{n-1}`` (or array ``q_snk``)
     - ``float``
     - Sink heat demand per time step in kW (``NaN`` for non-sinks)
   * - ``nodes``
     - ``flh_snk_0 ... flh_snk_{n-1}`` (or array ``flh_snk``)
     - ``float``
     - Sink full load hours per time step in h/year (``NaN`` for non-sinks)
   * - ``edges``
     - ``edge_id``
     - ``str`` (unique)
     - Edge identifier (e.g. ``edge_00000``)
   * - ``edges``
     - ``start_node``, ``end_node``
     - ``str``
     - References to ``nodes.node_id``
   * - ``edges``
     - ``length``
     - ``float``
     - Pipe segment length in m
   * - ``edges``
     - ``dn_min``, ``dn_max``
     - ``int`` or ``NaN``
     - Optional DN bounds per edge; ``NaN`` uses full diameter range from settings

``topotherm.preprocessing.assign_pipe_parameters`` enriches ``edges`` with
regression columns ``inv_var`` (€/(m·kW)), ``inv_fix`` (€/m),
``power_flow_max`` (kW), ``heat_var`` (kW/(m·kW)), and ``heat_fix`` (kW/m).
YAML settings (water, ground, temperatures, piping, solver, economics) are
validated via ``topotherm.settings.load``; see the Units table in
:doc:`methodology`.

Postprocessed outputs (``topotherm.postprocessing.save_results``)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

``save_results`` writes ``results.csv`` (all solved Pyomo variables, parameters
and objective, semicolon-separated) plus four GeoPackages: ``nodes.gpkg``,
``edges.gpkg``, ``built_nodes.gpkg``, and ``built_edges.gpkg``. Array columns
are flattened to ``<col>_0, <col>_1, ...`` for GIS compatibility.

.. list-table::
   :header-rows: 1

   * - Layer
     - Added result columns
     - Unit / Description
   * - ``edges``
     - ``P_inst``
     - Installed thermal capacity in kW (``NaN`` if not built)
   * - ``edges``
     - ``P_loss_<t>``
     - Pipe thermal losses per time step in kW (``NaN`` if not built)
   * - ``edges``
     - ``direction_<t>``
     - Flow direction per time step: ``1`` (``start -> end``), ``-1`` (``end -> start``), ``0`` (unused)
   * - ``edges``
     - ``built``, ``is_built``
     - Raw binary value and boolean built flag
   * - ``edges``
     - ``fixed_cost``, ``variable_cost``, ``total_cost`` (and ``*_ann``)
     - Total pipe CAPEX in € and annualized CAPEX in €/year
   * - ``nodes``
     - ``p_src_inst``, ``p_src_<t>``, ``flh_src_inst_<t>``, ``e_src_inst``
     - Source installed power (kW), dispatch per step (kW), FLH (h/year), total supplied energy (kWh)
   * - ``nodes``
     - ``is_connected``, ``q_snk_built_<t>``, ``flh_snk_built_<t>``, ``e_snk_built``, ``e_snk``
     - Sink connection status, connected demand (kW) & FLH (h/year), total connected/available energy (kWh)
