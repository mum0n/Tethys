# =============================================================================
# partitioning_spatial_units.R
#
# PLACEHOLDER - not yet ported.
#
# Purpose: assignment of spatial areal units (Voronoi/CVT/K-means) and the
# construction of areal-unit objects consumed by connectivity and BYM2 terms.
# Ported from: Tethys/src/partitioning/spatial_units.jl
# Status: planned (see PORTING.md).
#
# Implementation plan:
#   - Port `assign_spatial_units` and `assign_spatial_units_inferred` using the
#     `sf`/`spdep` ecosystem for the geometry and neighbour structures.
#   - Build the areal-unit object (centroids, s_x/s_y, W, unit ids) expected by
#     `assign_spatiotemporal_units` and `calculate_metrics`.
#   - Preserve the strict coordinate-column resolution from
#     `R/partitioning.R` (`_detect_xy_columns`).
#   - Add tests against the Julia unit assignments on a small synthetic grid.
#
# R packages: sf, spdep, Matrix.
# =============================================================================
