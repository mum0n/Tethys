# =============================================================================
# sources_boundary.R
#
# PLACEHOLDER - not yet ported.
#
# Purpose: open-boundary hydrography extraction and tracer/velocity
# interpolators for regional nesting.
# Ported from: Tethys/src/sources/boundary.jl
# Status: planned (see PORTING.md).
#
# Implementation plan:
#   - Port `fetch_boundary_hydrography` onto the WOA23/Copernicus readers.
#   - Port `build_boundary_tracer_interpolators` and
#     `build_boundary_velocity_interpolators` as time-depth closures.
#   - Port `extract_grid_coordinates` for the boundary axis ordering.
#   - Reuse `R/coordinates.R` axis handling and `R/geometry.R` interpolation.
#
# R packages: ncdf4, terra.
# =============================================================================
