# =============================================================================
# sources_woa23.R
#
# PLACEHOLDER - not yet ported.
#
# Purpose: World Ocean Atlas 2023 hydrography acquisition and interpolator
# construction.
# Ported from: Tethys/src/sources/woa23.jl
# Status: planned (see PORTING.md).
#
# Implementation plan:
#   - Port `fetch_woa23` (per-variable NetCDF downloads, cache layout, and
#     manifest entries) using `httr2` and `ncdf4`.
#   - Port `load_woa23_interpolators` as trilinear `(lon, lat, depth, time)`
#     closures reusing `R/geometry.R` interpolation helpers.
#   - Register the `woa23` provider in `R/zzz.R`.
#
# R packages: httr2, ncdf4.
# =============================================================================
