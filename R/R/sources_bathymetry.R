# =============================================================================
# sources_bathymetry.R
#
# PLACEHOLDER - not yet ported.
#
# Purpose: bathymetry acquisition and the named global/regional bathymetry
# source registry.
# Ported from: Tethys/src/sources/bathymetry.jl
# Status: planned (see PORTING.md).
#
# Implementation plan:
#   - Port `BATHYMETRY_SOURCES`, `preferred_bathymetry_source`,
#     `bathymetry_dataset`, and `bathymetry_arrays`.
#   - Port `load_bathymetry`, `save_bathymetry`, and `load_bathymetry_grid`
#     mapping the NetCDF/Zarr reads onto `ncdf4` and the storage layer.
#   - Reuse `smooth_bathymetry` and `get_bathymetry_interpolator` from
#     `R/bathymetry.R`.
#
# R packages: terra, ncdf4, httr2.
# =============================================================================
