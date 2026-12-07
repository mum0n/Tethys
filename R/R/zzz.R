# =============================================================================
# zzz.R
#
# PLACEHOLDER - package load hooks and default registrations.
#
# Purpose: register the storage backends and source providers when the package
# loads, mirroring `Tethys.__init__`.
# Ported from: Tethys/src/Tethys.jl
# Status: planned (see PORTING.md).
#
# Implementation plan:
#   - `.onLoad` registers the Arrow, GeoParquet, and NetCDF backends in
#     `.backend_registry` (and Zarr once `R/storage_zarr.R` is implemented).
#   - Register source providers for erddap, copernicus, open_meteo, woa23,
#     tides, and natural_earth once the corresponding sources are ported.
#   - Re-export the consolidated public API assembled from every `R/*.R` file.
# =============================================================================
