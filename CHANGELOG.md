# Changelog

Selected changes to topotherm are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.7.0] - Unreleased

### Added

- `topotherm.geospatial` module for handling GIS input, with dedicated input validation and better error messages in `create_matrices_from_gdf`.
- New single design period example (`examples/single_design_period`) and new multiple design periods example (`examples/multiple_design_periods`) with GeoPackage data. The old parquet-based one-producer examples were removed.
- Input-generation examples reorganized into `examples/generating_inputs/district_sts` and `examples/generating_inputs/district_mts`.
- Tests for the `geospatial` and `create_matrices` modules, updated tests for `hydraulics` and the single time step model, and regression tests plus multi time step and sensitivity coverage for the optimization models.
- Shared pre- and postprocessing pipeline used by both the single time step (STS) and multiple time step (MTS) models.
- This changelog.

### Changed

- STS and MTS now share the same input/output format and pre-/postprocessing pipeline; the MTS model is aligned more closely with STS.
- Models use `quicksum` and expression-based objective terms instead of Python loops.
- Hydraulics module updated to the new pipeline; unused functions removed.
- Documentation updated: getting started (optimization modes, multiple design period data layout), methodology (MTS assumptions, sensitivity formulation, units table), and changelog pages.
- Additional publications that use topotherm were listed.
- Drop Python 3.10, support 3.14, 3.15.

### Fixed

- Thermal losses are now calculated with the ground temperature instead of the ambient air temperature.
- Slicing bug in the heat-loss regression in `hydraulic.py`.
- Fixed and variable costs were swapped in the STS postprocessing.

### Breaking

- The input format has changed: old parquet/incidence-matrix inputs and the old one-producer examples no longer work as before.
- Some hydraulics functions were removed.
- `topotherm.plotting` functions were removed, and will not be supported anymore.

[0.7.0]: https://github.com/jylambert/topotherm
