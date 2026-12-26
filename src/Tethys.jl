"""
    Tethys.jl

Consolidated geospatial foundation layer unifying:
- Backend-agnostic n-dimensional array containers and dataset algebra
- Standardized configuration management and command-line execution dispatch
- Geodetic projections, transformations, and vector rotations via `CoordRefSystems.jl`
- Cloud-native storage drivers (Zarr, NetCDF/NCZarr, GeoParquet) and lakehouse registries
- Spatial and spatiotemporal domain decomposition, tessellations, and graph topologies
- Consolidated submodules for bathymetry (`TethysBathy`), environmental data
  acquisition (`TethysClimateData`), and visualization (`TethysPlots`)

# Design Principles
- **Streamlined Architecture**: Cohesive single-package deployment removing inter-package
  version pinning locks and redundant metadata translations.
- **Consistent Verb-Object Semantics**: Standard operations (`load_dataset`, `save_dataset`,
  `slice_dataset`, `sample_dataset`, `regrid_dataset`, `build_projection`, `project_forward`,
  `project_inverse`, `load_config`, `parse_cli_args`, `assign_spatial_units`).
- **Explicit Failure & Strict Checking**: Missing coordinate metadata or unsupported schemes
  raise informative exceptions rather than silent fallbacks or invented coordinates.
"""
module Tethys

using Reexport
using Base: @kwdef

# Standard libraries
using Base64
using CodecZlib
using Dates
using LinearAlgebra
using Random
using SHA
using SparseArrays
using Statistics
using TOML
using UUIDs

# External geospatial and scientific dependencies
using Arrow
using CFTime
using Clustering
using CoordRefSystems
using DataFrames
using Downloads
using GeoInterface
using GeoParquet
using HTTP
using Interpolations
import Interpolations: interpolate, extrapolate, Gridded, Linear, Flat
using JSON
using LibGEOS
using NCDatasets
using NearestNeighbors
using StaticArrays
using StatsBase
using Unitful
using Zarr
using ZipFile

# ==============================================================================
# Core Subsystems
# ==============================================================================

include("core/types.jl")
@reexport using .Types

include("core/backends.jl")
@reexport using .Backends

include("core/config.jl")
@reexport using .Config

include("core/cli.jl")
@reexport using .CLI

include("core/coordinates.jl")
@reexport using .Coordinates

include("core/crs.jl")
@reexport using .CRS

include("core/operations.jl")
@reexport using .Operations

# Computational geometry and land/bathymetry classification
include("core/opengrid.jl")
include("core/landmask.jl")
include("core/bathy.jl")

# ==============================================================================
# Storage Drivers & Backend Registry
# ==============================================================================

include("storage/StorageRegistry.jl")
@reexport using .StorageRegistry

include("storage/common.jl")
include("storage/zarr_backend.jl")
include("storage/ncdatasets_backend.jl")
include("storage/geoparquet_backend.jl")
include("storage/arrow_backend.jl")

# Backend capability fallback


# ==============================================================================
# High-Level Functional API
# ==============================================================================

include("api/utils.jl")
include("api/load.jl")
include("api/save.jl")
include("api/slice.jl")
include("api/select.jl")
include("api/values.jl")
include("api/join.jl")
include("api/index.jl")
include("api/regrid.jl")
include("api/aggregate.jl")
include("api/storage.jl")
include("api/nested.jl")
include("api/run_state.jl")

# ==============================================================================
# Spatial and Spatiotemporal Partitioning
# ==============================================================================

include("partitioning/partitioning.jl")
@reexport using .Partitioning


# Backend & Source Registration
# ==============================================================================

function _register_default_backends()
    register_backend(:zarr, ZarrBackend())
    register_backend(:nczarr, ZarrBackend())
    register_backend(:ncdatasets, NCDatasetsBackend())
    register_backend(:geoparquet, GeoParquetBackend())
    register_backend(:arrow, ArrowBackend())
end

function __init__()
    _register_default_backends()

end
# Re-export public API symbols
export
    # Core types
    DimensionType, DIM_SPATIAL, DIM_TEMPORAL, DIM_PARAMETRIC, DIM_GENERIC,
    Dimension, CoordinateSystem, TethysArray, TethysDataset, TethysBackend, BackendCapabilities,
    is_cartesian,

    # Configuration & CLI
    load_config, save_config, get_config_value, resolve_config_path, validate_config,
    parse_cli_args, print_cli_help,

    # Coordinate Reference Systems & Projections
    AbstractProjection, GeographicProjection, CoordRefSystemsGeographicProjection,
    CoordRefSystemsProjection, UTMProjection,
    LambertProjection, MercatorProjection, RotatedFrame, ReprojectionGrid,
    is_planar, resolve_crs, build_projection, project_forward, project_inverse,
    grid_convergence_angle, geographic_to_rotated,
    rotated_to_geographic, rotate_vector, unrotate_vector, rotate_vector_to_grid, rotate_vector_to_geo,
    reproject_to_geographic,
    utm_to_lonlat, lonlat_to_utm, extract_wkt, is_wgs84_wkt,
    CoordinateTransformer, build_coordinate_transformer, transform_point, transform_polygon,
    projection_from_crs, transform_coordinates, transform_vector_dataset, projection_signature,

    # Coordinates & operations
    axis, require_coord, to_positive_down, dim_permutation, normalize_depth,
    standardize_dimension_name, is_regular_grid, grid_spacing, find_coord_indices, slice_indices,
    bounding_box, variables_like, is_cached,

    # Computational geometry
    regrid_2d_field, regrid_3d_field, buffer_distance_to_degrees, expand_domain_with_buffer,
    point_in_polygon, is_point_on_land, is_marine_water, load_coastline_polygons,
    smooth_bathymetry, get_bathymetry_interpolator, extract_marine_cells, sample_marine_cells,

    # Primary dataset API
    load_dataset, save_dataset, slice_dataset,
    sample_dataset, sample_profile, sample_timeseries,
    regrid_dataset, regrid_dataset_regular,
    join_datasets, merge_datasets, aggregate_dataset, index_dataset,
    dataset_stats, variable_stats, dataset_summary,
    create_zarr_template,

    # Backend management
    register_backend, get_backend, list_backends, infer_backend, strip_scheme, ArrowBackend,
    register_source_provider!, unregister_source_provider!, list_source_providers,
    write_data, read_data,

    # Hierarchical analytical storage & Lakehouse
    TethysStorage, open_tethys_storage, close_tethys_storage, create_storage_group, has_storage_group,
    write_storage_variable!, read_storage_variable, list_storage_variables, list_storage_groups,
    lakehouse_dir, project_lakehouse_path,



    # Spatial partitioning and graph topology
    STANDARD_SPATIAL_COORDINATE_PAIRS, STANDARD_TEMPORAL_CANDIDATES,
    assign_spatial_units, assign_spatial_units_inferred, assign_time_units,
    assign_spatiotemporal_units, discretize_data, spatial_block_cv,
    expand_hull, build_hex_mesh, map_point_to_units,
    lonlat_to_xy_km, xy_km_to_lonlat,
    spatial_weights_matrix, spatial_knn_graph, spatial_radius_graph, scaling_factor_bym2,
    compute_network_transfer_matrix,
    poly_xy, centroids_xy, extract_polygons, extract_centroids,
    build_spatial_domain_grid, reconstruct_spatial_surface, extract_graph_edges_and_degrees,
    polygons_intersect,

    # Run state tracking and purging
    RunStateTarget, run_state_targets, confirm_run_state_purge, apply_run_state_purge, purge_run_state

# ==============================================================================
# Consolidated submodules (formerly the separate packages TethysClimateData,
# TethysPlots and TethysBathy). They are included in dependency order and their
# public APIs are re-exported, so `using Tethys` provides what `using` each of
# the former packages did.
# ==============================================================================

include("climatedata/TethysClimateData.jl")
include("plots/TethysPlots.jl")
include("bathy/TethysBathy.jl")

@reexport using .TethysClimateData
@reexport using .TethysPlots
@reexport using .TethysBathy

end # module Tethys
