# =============================================================================
# sources_regrid.R
#
# PLACEHOLDER - not yet ported.
#
# Purpose: shared regridding helpers used by the acquisition drivers.
# Ported from: Tethys/src/sources/regrid_utils.jl
# Status: planned (see PORTING.md).
#
# Implementation plan:
#   - Port the axis/weight construction shared by the source readers.
#   - Delegate the interpolation to `R/geometry.R` (`regrid_2d_field`,
#     `regrid_3d_field`) rather than duplicating it.
#   - Reuse `R/coordinates.R` for axis normalization.
# =============================================================================
