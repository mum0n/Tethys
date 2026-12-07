# =============================================================================
# storage_zarr.R
#
# PLACEHOLDER - not yet ported.
#
# Purpose: Zarr v2 storage driver for chunked, compressed n-dimensional arrays,
# including coordinate inference, dimension records, and template creation.
# Ported from: Tethys/src/storage/zarr_backend.jl
# Status: planned (see PORTING.md).
#
# Implementation plan:
#   - Adopt an R Zarr implementation (for example `pizzarr`) for group/array I/O.
#   - Provide codec support for Blosc/Zstd chunks, or restrict to uncompressed and
#     zlib stores with an explicit error for unsupported codecs.
#   - Port `_zarr_dims_to_tuple`, `_declared_dimensions`, and `_dimension_record`
#     so stores remain self-describing.
#   - Implement `backend_open`, `backend_create`, `backend_write`, and
#     `create_zarr_template`, preserving the Julia `overwrite` semantics.
#
# R packages: pizzarr, jsonlite.
# =============================================================================
