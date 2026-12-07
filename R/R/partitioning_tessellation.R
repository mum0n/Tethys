# =============================================================================
# partitioning_tessellation.R
#
# PLACEHOLDER - not yet ported.
#
# Purpose: Centroidal Voronoi Tessellation (CVT) and K-means based spatial
# partitioning over point sets and areal units.
# Ported from: Tethys/src/partitioning/tessellation.jl
# Status: planned (see PORTING.md).
#
# Implementation plan:
#   - Port Lloyd's relaxation for CVT using `sf` Voronoi polygons (or
#     `deldir`/`geometry` as a fallback).
#   - Port the K-means partitioning path using `stats::kmeans` with the same
#     initialization and iteration limits as the Julia code.
#   - Preserve the returned tessellation contract (centroids, polygons, unit
#     ids, adjacency) so `R/partitioning_geometry.R` can consume it unchanged.
#   - Test convergence and determinism under a fixed seed.
#
# R packages: sf, deldir, stats.
# =============================================================================
