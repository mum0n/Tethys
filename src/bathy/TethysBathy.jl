"""
    TethysBathy.jl

Bathymetry and coastline data repository for the Tethys ecosystem.

TethysBathy consolidates the sea-floor and shoreline data that the Tethys*
projects previously acquired, stored, and processed independently. It owns one
local repository in the shared lakehouse, ingests disparate sources (global
relief models, hydrographic soundings, multibeam surveys, trackline files, and
shoreline databases), standardizes them to a common variable and orientation
convention, harmonizes them onto a common grid and vertical datum, and
assimilates them into quality-controlled products. Plotting is provided by
TethysPlots.

# Design Principles
- **One repository**: every bathymetry and coastline artefact lives under a
  single lakehouse root (`lakehouse/TethysBathy`) with a catalog recording
  provenance, checksums, tier, and lineage.
- **Explicit failure**: unknown sources, datums without offsets, checksum
  mismatches, and non-overlapping regions raise informative errors instead of
  falling back to another product.
- **Tethys first**: storage, regridding, geometry, masking, and smoothing are
  Tethys functions; this package adds only bathymetry-specific orchestration.
"""
module TethysBathy

using Base: @kwdef
using Dates
using DataFrames
using GeoInterface
using JSON
using LinearAlgebra
using Random
using SHA
using SpecialFunctions
using Statistics
using FFTW
using TOML

using ..Tethys
using ..TethysClimateData
using ..TethysPlots

# ==============================================================================
# Core records and helpers
# ==============================================================================

include("core/types.jl")
include("core/regions.jl")
include("core/datasets.jl")
include("core/config.jl")

# ==============================================================================
# Repository and lakehouse
# ==============================================================================

include("storage/lakehouse.jl")
include("storage/repository.jl")
include("storage/migration.jl")

# ==============================================================================
# Source registry and acquisition
# ==============================================================================

include("sources/manifest.jl")
include("sources/drivers.jl")

# ==============================================================================
# Coastline
# ==============================================================================

include("coastline/coastline.jl")
include("coastline/operations.jl")

# ==============================================================================
# Assimilation
# ==============================================================================

include("assimilation/harmonize.jl")
include("assimilation/merge.jl")
include("assimilation/quality.jl")
include("assimilation/pipeline.jl")

# ==============================================================================
# Consumer resolution
# ==============================================================================

include("resolve.jl")

# ==============================================================================
# Derived terrain fields
# ==============================================================================

include("derived/terrain.jl")

# ==============================================================================
# Plotting
# ==============================================================================

include("plotting.jl")

# ==============================================================================
# Public API
# ==============================================================================

export
    # Records
    BathySource, BathyProduct, BathyProductMeta, AssimilationConfig, BathyRegion,
    BATHY_KINDS, LAKEHOUSE_TIERS, TIER_ALIASES,
    product_data, product_key, product_tier, product_region, product_source,

    # Regions
    normalize_region, region_contains, region_intersects, region_intersection,
    region_union, region_center, region_area_deg2, region_contains_region,
    region_axes, region_from_dataset, region_overlaps_dataset,

    # Canonical datasets
    elevation_dataset, dataset_elevation, dataset_resolution,
    is_coastline_dataset, dataset_variables,

    # Configuration
    BLEND_METHODS, REGRID_METHODS, resolve_tier, validate_assimilation_config,
    assimilation_config, save_assimilation_config, load_assimilation_config,

    # Lakehouse location
    bathy_storage_config_path, bathy_storage_config, bathy_store_root,
    bathy_store_path, ensure_bathy_store_dir, bathy_storage_option,

    # Repository
    BathyRepository, repository_root, repository_catalog, save_repository!,
    product_extension, product_path, store_product!, product_entry,
    has_product, load_product, remove_product!, list_products,
    repository_table, repository_summary, describe_repository,

    # Consolidation
    LEGACY_PRODUCT_PATTERN, discover_legacy_products, migrate_legacy_product!,
    migrate_legacy_products!, consolidate_duplicates!, merge_repository!,

    # Source registry
    BATHY_SOURCES, SOURCE_ALIASES, bathy_source, register_bathy_source!,
    unregister_bathy_source!, bathy_source_keys, sources_for_kind,
    source_priority, describe_bathy_sources,

    # Acquisition
    read_trackline_table, grid_trackline_points, bin_point_field,
    point_coordinates, point_table_columns, seed_soundings!,
    acquire_source, ingest_source!,

    # Coastline
    coastline_ring, is_closed_ring, close_ring, close_rings, ring_bounds,
    rings_bounds, coastline_table, coastline_dataset, coastline_rings,
    coastline_region,

    # Coastline operations
    filter_rings_by_region, simplify_ring, simplify_rings, ring_signature,
    merge_rings, land_mask, land_fraction, haversine_km, nearest_coast_point,
    distance_to_coast, coastline_length_km, EARTH_RADIUS_KM,

    # Harmonization
    target_axes, target_dataset, datum_offset, datum_conflicts,
    harmonize_elevation, standard_key, standardize_product!,

    # Merging
    BathyLayer, merge_layers, coverage_fraction,

    # Quality control
    despike_bathymetry, enforce_depth_limits, fill_missing_elevation, qa_bathymetry,

    # Assimilation
    resolve_assimilation_sources, assimilate_bathymetry, assimilate_region,
    assimilate_coastline, coastline_bundle,

    # Consumer resolution
    tier_rank, resolve_bathymetry, resolve_bathymetry_field, resolve_coastline,
    bundled_coastline, high_resolution_coverage, source_covers, source_overlap,
    is_high_resolution_source, NATIVE_NWA_RESOLUTION_DEG,

    # Terrain derivatives
    TERRAIN_VARIABLES, SPATIAL_RANGE_VARIABLES, QUERYABLE_TERRAIN_VARIABLES,
    LOCAL_VARIABILITY_VARIABLES, TERRAIN_UNITS,
    grid_metric_spacing, elevation_gradient, elevation_laplacian,
    local_roughness, local_relief, local_spatial_range, terrain_derivatives,
    add_terrain!, ensure_terrain!, request_terrain,

    # Plotting (methods on TethysPlots generics)
    plot_bathymetry, plot_coastline, makie_bathymetry, makie_coastline,
    plot_repository

end # module TethysBathy
