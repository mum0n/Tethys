# =============================================================================
# sources_coastline.R
#
# PLACEHOLDER - not yet ported.
#
# Purpose: coastline retrieval and the bundled Scotian Shelf coastline data.
# Ported from: Tethys/src/sources/{coastline,bundled_coastline}.jl
# Status: planned (see PORTING.md).
#
# Implementation plan:
#   - Port the Natural Earth coastline download and GeoParquet ingestion using
#     `sf`.
#   - Port `SCOTIAN_SHELF_COASTLINE` as a package data object (`inst/extdata/`).
#   - Reuse `load_coastline_polygons` and `is_point_on_land` from
#     `R/geometry.R` for masking.
#
# R packages: sf, httr2.
# =============================================================================
