# =============================================================================
# partitioning_geometry.R
#
# PLACEHOLDER - not yet ported.
#
# Purpose: polygon and centroid extraction, hull expansion, and spatial-domain
# grid construction from tessellation output.
# Ported from: Tethys/src/partitioning/geometry.jl
# Status: planned (see PORTING.md).
#
# Implementation plan:
#   - Port `poly_xy`, `centroids_xy`, `extract_polygons`, and `extract_centroids`
#     over the areal-unit representation.
#   - Port `expand_hull`, `build_spatial_domain_grid`, `reconstruct_spatial_surface`,
#     and `polygons_intersect`.
#   - Use `sf` for polygon operations and `Matrix` for the sparse adjacency
#     products.
#   - Verify round trips (`extract_polygons` then `reconstruct_spatial_surface`).
#
# R packages: sf, Matrix, geometry.
# =============================================================================
