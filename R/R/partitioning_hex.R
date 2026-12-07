# =============================================================================
# partitioning_hex.R
#
# PLACEHOLDER - not yet ported.
#
# Purpose: hexagonal mesh construction and point-to-unit mapping for marine
# spatial domains.
# Ported from: Tethys/src/partitioning/hexmesh.jl
# Status: planned (see PORTING.md).
#
# Implementation plan:
#   - Port `build_hex_mesh` (hexagonal honeycomb tessellation over a bounding
#     box at a given cell size) using `sf` polygons or explicit vertex maths.
#   - Port `map_point_to_units` and `lonlat_to_xy_km` / `xy_km_to_lonlat` with the
#     same local tangent projection used by the Julia mesh.
#   - Return the mesh contract used elsewhere: centroids, polygons, adjacency,
#     and unit ids.
#   - Validate against a small analytic hex lattice.
#
# R packages: sf, Matrix.
# =============================================================================
