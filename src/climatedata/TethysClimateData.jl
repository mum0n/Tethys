"""
    TethysClimateData.jl

Data assimilation and access layer for the Tethys ecosystem.

TethysClimateData owns the acquisition drivers, provenance manifest, lakehouse
layout, catalog, and regional environmental cube that were previously part of
Tethys.jl. It is the single data-provisioning entry point for every Tethys*
project: bathymetry, coastline, winds, hydrography, tides, and Copernicus
physics are resolved here, recorded in the manifest, and stored in the shared
lakehouse.

# Design Principles
- **One access point**: every project requests environmental products from
  this package rather than downloading them independently.
- **Provenance first**: every product is declared in `DATA_SOURCES` with a
  licence, URL and cache path. A recorded SHA-256 (`DataSource.sha256`) is
  verified on download; none is recorded yet.
- **Explicit failure**: an unknown source or an unavailable product raises
  with the information needed to fix the request; a fallback that remains is
  labelled rather than passed off as measured data.
"""
module TethysClimateData

using Reexport

using Base64
using CodecZlib
using DataFrames
using Dates
using Downloads
using GeoInterface
using GeoParquet
using HTTP
using Interpolations
import Interpolations: interpolate, extrapolate, Gridded, Linear, Flat
using JSON
using LinearAlgebra
using NCDatasets
using Random
using SHA
using Statistics
using TOML
using UUIDs
using ZipFile

using ..Tethys

# ==============================================================================
# Acquisition drivers, provenance, and catalogues
# ==============================================================================

include("sources/Fetch/Download.jl")
include("sources/storage.jl")
include("sources/coastline.jl")
include("sources/bathymetry.jl")
include("sources/biodata.jl")
include("sources/cioos_erddap.jl")
include("sources/bundled_coastline.jl")
include("sources/winds.jl")
include("sources/woa23.jl")
include("sources/boundary.jl")
include("sources/regrid_utils.jl")
include("sources/Fetch/tides.jl")
include("sources/Fetch/copernicus.jl")
@reexport using .Copernicus

include("sources/manifest.jl")
@reexport using .Manifest

include("sources/regional_cube.jl")

include("sources/catalog.jl")
@reexport using .CatalogModule

include("sources/lakehouse.jl")
@reexport using .LakehouseModule

# ==============================================================================
# Source registration
# ==============================================================================

function __init__()
    register_source_provider!(:erddap, (uri; cache_dir = nothing, bounds = nothing, kwargs...) -> begin
        lon_range = bounds !== nothing ? bounds[1] : (-71.0, -53.0)
        lat_range = bounds !== nothing ? bounds[2] : (40.0, 48.5)
        out_path = cache_dir !== nothing ?
            joinpath(cache_dir, "bathymetry.zarr") :
            joinpath("inputs", "bathymetry.zarr")
        fetch_erddap_bathymetry(;
            lon_range = lon_range,
            lat_range = lat_range,
            output_path = out_path,
            kwargs...
        )
    end)

    register_source_provider!(:copernicus, (uri; cache_dir = nothing, bounds = nothing, kwargs...) -> begin
        fetch_copernicus_physics_subset(; kwargs...)
    end)

    register_source_provider!(:open_meteo, (uri; cache_dir = nothing, bounds = nothing, kwargs...) -> begin
        lon_range = bounds !== nothing ? bounds[1] : (-71.0, -53.0)
        lat_range = bounds !== nothing ? bounds[2] : (40.0, 48.5)
        out_path = cache_dir !== nothing ?
            joinpath(cache_dir, "surface_winds.zarr") :
            joinpath("inputs", "surface_winds.zarr")
        fetch_open_meteo_winds(;
            lon_range = lon_range,
            lat_range = lat_range,
            output_path = out_path,
            kwargs...
        )
    end)

    register_source_provider!(:woa23, (uri; cache_dir = nothing, bounds = nothing, kwargs...) -> begin
        lon_range = bounds !== nothing ? bounds[1] : (-71.0, -53.0)
        lat_range = bounds !== nothing ? bounds[2] : (40.0, 48.5)
        out_dir = cache_dir !== nothing ? cache_dir : store_path("woa23")
        fetch_woa23(;
            lon_range = lon_range,
            lat_range = lat_range,
            output_dir = out_dir,
            kwargs...
        )
    end)

    register_source_provider!(:tides, (uri; cache_dir = nothing, bounds = nothing, kwargs...) -> begin
        out_dir = cache_dir !== nothing ? cache_dir : "inputs"
        fetch_input(:tides, out_dir; kwargs...)
    end)

    register_source_provider!(:natural_earth, (uri; cache_dir = nothing, bounds = nothing, kwargs...) -> begin
        lon_range = bounds !== nothing ? bounds[1] : (-71.0, -53.0)
        lat_range = bounds !== nothing ? bounds[2] : (40.0, 48.5)
        out_path = cache_dir !== nothing ?
            joinpath(cache_dir, "coastline.parquet") :
            joinpath("inputs", "coastline.parquet")
        fetch_natural_earth_coastline(;
            lon_range = lon_range,
            lat_range = lat_range,
            output_path = out_path,
            kwargs...
        )
    end)
end

# ==============================================================================
# Public API
# ==============================================================================

export
    # Assimilation storage
    storage_config, store_root, store_path, storage_file_path, storage_option,
    ensure_store_dir,

    # Catalogs and provenance
    TethysDataCatalog, DatasetEntry, load_catalog!, save_catalog, register_dataset!,
    publish_dataset!, fetch_catalog_dataset, dataset_location, unregister_dataset!,
    update_dataset!, find_datasets, get_dataset,
    DATA_SOURCES, DataSource, data_source, describe_data_sources, fetch_input,
    data_provenance, available_data, data_summary, buildable_sources,
    compute_lakehouse_checksum,

    # Bathymetry and coastline products
    load_bathymetry, save_bathymetry,
    bathymetry, bathymetry_dataset, bathymetry_field, bathymetry_arrays,
    load_bathymetry_grid, BATHYMETRY_SOURCES, preferred_bathymetry_source,
    SCOTIAN_SHELF_COASTLINE, load_coastline,

    # Atmospheric and hydrographic products
    load_wind_stress, build_bulk_surface_flux,
    wind_speed_to_kinematic_stress, wind_speed_from_stress,
    load_woa23_interpolators, fetch_woa23,
    fetch_boundary_hydrography, build_boundary_tracer_interpolators,
    build_boundary_velocity_interpolators,
    extract_grid_coordinates,
    RegionalCubeConfig, load_cube_config, standard_ocean_depths,
    assimilate_regional_cube,

    # CIOOS Atlantic ERDDAP CTD & mooring observations
    CIOOS_ERDDAP_BASE_URL, CIOOS_DATASETS, OBSERVATION_SOURCE_PRIORITY,
    seawater_freezing_point, pressure_to_depth_m,
    cioos_tabledap_url, cioos_raw_dir,
    fetch_cioos_erddap_year, fetch_cioos_erddap,
    clean_cioos_observations, despike_mooring_series,
    aggregate_mooring_observations, thin_profile_observations,
    extract_bottom_from_profiles, deduplicate_observations,
    apply_source_bias_correction!,
    load_cleaned_legacy_bottom_temperature, build_tethysflow_observation_store

end # module TethysClimateData
