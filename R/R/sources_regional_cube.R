# =============================================================================
# sources_regional_cube.R
#
# PLACEHOLDER - not yet ported.
#
# Purpose: regional environmental cube configuration and multi-source
# assimilation into a unified lon/lat/depth/time store.
# Ported from: Tethys/src/sources/regional_cube.jl
# Status: planned (see PORTING.md).
#
# Implementation plan:
#   - Port `RegionalCubeConfig`, `load_cube_config`, and `standard_ocean_depths`.
#   - Port `assimilate_regional_cube`, merging bathymetry, hydrography, and
#     boundary fields onto the cube axes.
#   - Reuse the interpolation helpers in `R/geometry.R` for grid alignment.
#   - Write the assembled cube through the hierarchical storage layer.
#
# R packages: ncdf4, terra.
# =============================================================================
