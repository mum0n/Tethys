# =============================================================================
# api_nested.R
#
# PLACEHOLDER - not yet ported.
#
# Purpose: nested and ragged container algebra for dataset trees and
# variable-length collections.
# Ported from: Tethys/src/api/nested.jl
# Status: planned (see PORTING.md).
#
# Implementation plan:
#   - Represent nested containers as recursive named lists carrying class
#     attributes, mirroring the Julia `TethysDataset` tree.
#   - Port traversal, flattening, and depth-first mapping helpers.
#   - Implement backend-aware read/write of ragged arrays, preserving dimension
#     and CRS metadata at every level.
#   - Reuse the `TethysArray` and `TethysDataset` constructors in `R/types.R`.
# =============================================================================
