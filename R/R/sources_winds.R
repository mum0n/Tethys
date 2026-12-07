# =============================================================================
# sources_winds.R
#
# PLACEHOLDER - not yet ported.
#
# Purpose: surface-wind acquisition (Open-Meteo), wind-stress conversion, and
# bulk surface-flux construction.
# Ported from: Tethys/src/sources/winds.jl
# Status: planned (see PORTING.md).
#
# Implementation plan:
#   - Port `fetch_open_meteo_winds` using `httr2`, caching to a local Zarr/NetCDF
#     store.
#   - Port `wind_speed_to_kinematic_stress`, `wind_speed_from_stress`, and
#     `build_bulk_surface_flux` with the same drag-coefficient formulation.
#   - Port `load_wind_stress` onto the storage layer.
#   - Register the `open_meteo` provider in `R/zzz.R`.
#
# R packages: httr2, terra.
# =============================================================================
