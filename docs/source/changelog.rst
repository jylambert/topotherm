.. _changelog:

Changelog
=========

Notable changes between topotherm releases are tracked in the
`CHANGELOG.md <https://github.com/jylambert/topotherm/blob/main/CHANGELOG.md>`_
file in the repository root, following the Keep a Changelog format.

Release 0.7.0 (unreleased) is a major rework of the input and output format:
the single time step (STS) and multiple time step (MTS) models now share one
pre- and postprocessing pipeline, with new GeoPackage-based examples
in ``examples/single_design_period`` and ``examples/multiple_design_periods``.
It also fixes the calculation of thermal losses (ground temperature instead of
ambient air temperature), which produces slightly different results compared to
previous versions.
A slicing bug in the heat-loss regression, and
swapped fixed/variable costs in the STS postprocessing. The new input format
introduces a breaking change, where now old parquet/incidence-matrix inputs
and the old
one-producer examples no longer work. See the changelog file for the
complete list of changes.
