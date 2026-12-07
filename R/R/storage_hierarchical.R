# =============================================================================
# storage_hierarchical.R
#
# PLACEHOLDER - not yet ported.
#
# Purpose: hierarchical analytical storage (medallion lakehouse), `TethysStorage`
# groups and variables, and store path resolution shared by `api/storage.jl`,
# `sources/storage.jl`, and `sources/lakehouse.jl`.
# Ported from: Tethys/src/api/storage.jl, sources/storage.jl, sources/lakehouse.jl
# Status: planned (see PORTING.md).
#
# Implementation plan:
#   - Map the group/variable hierarchy onto directories plus NetCDF or Arrow files.
#   - Port `open_tethys_storage`, `close_tethys_storage`, `create_storage_group`,
#     `has_storage_group`, `write_storage_variable!`, `read_storage_variable`,
#     `list_storage_variables`, and `list_storage_groups`.
#   - Port `lakehouse_dir`, `project_lakehouse_path`, `storage_config`,
#     `store_root`, `store_path`, and `storage_file_path` with the same
#     project-local root validation (paths escaping the root are rejected).
#   - Reuse the backend registry in `R/storage.R` for read/write dispatch.
#
# R packages: ncdf4, arrow.
# =============================================================================
