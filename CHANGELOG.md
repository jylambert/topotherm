# Changelog

Selected changes to topotherm are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added

- New figures in the documentation to explain the different pipe diameters and heights.
- Scripts to regenerate the figures from the documentation
- Alternative Pixi workspace support (`pyproject.toml` and `pixi.lock`) pinned to Python 3.13 across Linux, macOS, and Windows, with `default`, `dev`, and `docs` environments, predefined tasks (`test`, `lint`, `format`, `docs`, examples), and CI lockfile validation.

### Changed

- Moved regression parameters and maximal thermal capacity from function input to create_matrices
- Moved `highspy` from `[project.optional-dependencies].dev` to default package dependencies so the HiGHS solver is available out of the box.

### Fixed
 
- Ground term of the thermal resistance in `hydraulic.thermal_resistance` uses `ln(4h/D)` instead of `ln(8h/D)` (depth `h` to the pipe axis, jacket diameter `D`). Heat losses increase by about 1 to 4 % with the default settings. The error originated from the german planning handbook for district heating version 1.2.


## [0.7.0]

### Added

- `topotherm.geospatial` module for handling GIS input, with dedicated input validation and better error messages in `create_matrices_from_gdf`.
- New single design period example (`examples/single_design_period`) and new multiple design periods example (`examples/multiple_design_periods`) with GeoPackage data. The old parquet-based one-producer examples were removed.
- Input-generation examples reorganized into `examples/generating_inputs/district_sts` and `examples/generating_inputs/district_mts`.
- Tests for the `geospatial` and `create_matrices` modules, updated tests for `hydraulics` and the single time step model, and regression tests plus multi time step and sensitivity coverage for the optimization models.
- Shared pre- and postprocessing pipeline used by both the single time step (STS) and multiple time step (MTS) models.
- Local Docker setup (`Dockerfile` with standalone `runtime` and `dev` targets, `compose.yaml`, and `.dockerignore`).
- This changelog.

### Changed

- STS and MTS now share the same input/output format and pre-/postprocessing pipeline; the MTS model is aligned more closely with STS.
- Models use `quicksum` and expression-based objective terms instead of Python loops.
- Hydraulics module updated to the new pipeline; unused functions removed.
- Documentation updated: getting started (optimization modes, multiple design period data layout, input/output schema), methodology (aligned MTS formulation, sensitivity formulation, units table), testing (`--solver` flag), and changelog pages.
- Additional publications that use topotherm were listed.
- Drop Python 3.10, support 3.11–3.15.
- `assign_pipe_parameters` is vectorized: one regression per distinct `(dn_min, dn_max)` pair instead of per edge, works with any edge index, raises on unknown DN values, and no longer modifies `settings`.
- Time-step column handling is consolidated in `topotherm._validators`; `utils.load_array_columns` and `create_matrices` reuse it.
- Test suite: shared solver fixture and workflow helpers; the MTS tests cover all three optimization modes (`forced`, `economic`, `sensitivity`), single-sink edge cases, and the postprocessing pipeline.

### Fixed

- Thermal losses are now calculated with the ground temperature instead of the ambient air temperature.
- Slicing bug in the heat-loss regression in `hydraulic.py`.
- Fixed and variable costs were swapped in the STS postprocessing.
- `Settings` now uses `default_factory` instead of shared mutable default sub-models, and `models.sets.create` handles 1D single-sink/single-source arrays cleanly.

### Breaking

- The input format has changed: old parquet/incidence-matrix inputs and the old one-producer examples no longer work as before.
- Some hydraulics functions were removed.
- `topotherm.plotting` functions were removed, and will not be supported anymore. This lead to 
dropping the unused dependencies: `networkx`, `matplotlib`, `Pillow`, `pyarrow`.
- Removed unused helpers: `utils.create_dir`, `utils.solver_to_df`, `utils.find_duplicate_cols`, `utils.nom_pipes`, and the single-point geospatial functions `create_connection_line`, `project_point_on_nearest_edge`, `create_edge_between_nearest_point` (use the GeoSeries variants).
- Removed `Piping.set_from_dict`, `Piping.sort_diameters`, `Piping.get_by_dn`, and `Piping.get_diameter_lists`.
- The economic single design period example was merged into `examples/single_design_period/run.py` (`MODE = "economic"`).

[0.7.0]: https://github.com/jylambert/topotherm
