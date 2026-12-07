# =============================================================================
# sources_fetch.R
#
# PLACEHOLDER - not yet ported.
#
# Purpose: shared HTTP download helpers plus the TPXO9 tidal-atlas and
# Copernicus Marine physics acquisition drivers.
# Ported from: Tethys/src/sources/Fetch/{Download,tides,copernicus}.jl
# Status: planned (see PORTING.md).
#
# Implementation plan:
#   - Port the download helper (resumable GET, cache directory, checksum) using
#     `httr2` or `curl`.
#   - Port the TPXO9 tidal velocity/constituent reader onto `terra` or `ncdf4`.
#   - Port the Copernicus Marine subset request (dataset id, variables, bounding
#     box, time range) and local NetCDF ingestion.
#   - Register both drivers through `register_source_provider` in `R/zzz.R`.
#
# R packages: httr2, terra, ncdf4.
# =============================================================================
