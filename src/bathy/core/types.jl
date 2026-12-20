"""
    types.jl

Core record types for the TethysBathy local bathymetry repository: source
declarations, product metadata, product bundles, and assimilation settings.
"""

# ==============================================================================
# Domain vocabulary
# ==============================================================================

"""
    BATHY_KINDS

The kinds of data a bathymetry source can provide: gridded relief
(`:gridded`), hydrographic soundings (`:soundings`), multibeam swaths
(`:multibeam`), trackline profiles (`:trackline`), scattered points
(`:points`), and shoreline geometry (`:coastline`).
"""
const BATHY_KINDS = (:gridded, :soundings, :multibeam, :trackline, :points, :coastline)

"""
    LAKEHOUSE_TIERS

The canonical tier names of the shared Tethys lakehouse: `:raw` (unaltered
download), `:processed` (standardized and quality controlled), and `:derived`
(model-ready or assimilated products). These are the values stored in
`DatasetEntry.tier`.
"""
const LAKEHOUSE_TIERS = (:raw, :processed, :derived)

"""
    TIER_ALIASES

Accepted spellings of each lakehouse tier, following the medallion convention:
`bronze`/`raw`, `silver`/`standardized`/`processed`, and
`gold`/`assimilated`/`derived` all resolve to a canonical `LAKEHOUSE_TIERS`
value.
"""
const TIER_ALIASES = Dict{Symbol, Symbol}(
    :bronze => :raw,
    :raw => :raw,
    :silver => :processed,
    :standardized => :processed,
    :standardised => :processed,
    :processed => :processed,
    :gold => :derived,
    :assimilated => :derived,
    :derived => :derived,
)

"""
    BathyRegion

An axis-aligned geographic window as `(lon_min, lon_max, lat_min, lat_max)` in
degrees East and North. The ordering matches `DatasetEntry.spatial_bounds` so a
region can be stored in and queried from the shared catalog without conversion.
"""
const BathyRegion = NTuple{4, Float64}

# ==============================================================================
# Source declarations
# ==============================================================================

"""
    BathySource

Declaration of one bathymetric or coastline data provider in the TethysBathy
source registry.

# Fields
- `key::Symbol`: registry key such as `:etopo`, `:gebco`, `:chs`,
  `:natural_earth`.
- `title::String`: human-readable product name.
- `kind::Symbol`: one of `BATHY_KINDS`, describing what the source yields.
- `provider::String`: institution or project that publishes the data.
- `urls::Vector{String}`: canonical access locations, most preferred first.
- `license::String`: licence or terms of use.
- `resolution_arcsec::Union{Nothing, Float64}`: nominal grid spacing in
  arc-seconds, or `nothing` for irregular soundings and vector shorelines.
- `vertical_datum::String`: reference surface of the elevation values, for
  example `"MSL"`, `"Chart Datum"`, or `"unknown"`. Sources on different
  datums are not interchangeable without an explicit correction.
- `priority::Int`: preference when several sources cover the same cell;
  larger values win.
- `keyless::Bool`: whether the source can be fetched without credentials.
- `notes::String`: operational caveats worth surfacing in `describe_bathy_sources`.
"""
@kwdef struct BathySource
    key::Symbol
    title::String
    kind::Symbol
    provider::String = ""
    urls::Vector{String} = String[]
    license::String = ""
    resolution_arcsec::Union{Nothing, Float64} = nothing
    vertical_datum::String = "unknown"
    priority::Int = 0
    keyless::Bool = true
    notes::String = ""
end

# ==============================================================================
# Product records
# ==============================================================================

"""
    BathyProductMeta

Catalog metadata for one stored product.

# Fields
- `key::Symbol`: unique product key inside the repository.
- `source::Symbol`: originating `BathySource` key.
- `kind::Symbol`: payload kind, one of `BATHY_KINDS`.
- `tier::Symbol`: canonical lakehouse tier, one of `LAKEHOUSE_TIERS`.
- `variables::Vector{String}`: variable names carried by the payload.
- `region::BathyRegion`: geographic window `(lon_min, lon_max, lat_min,
  lat_max)`.
- `resolution_deg::Union{Nothing, Float64}`: nominal spacing in degrees.
- `vertical_datum::String`: reference surface of the elevation values.
- `location::String`: absolute path of the stored artefact.
- `checksum::String`: SHA-256 digest of the artefact.
- `derived_from::Vector{Symbol}`: upstream product keys.
- `provider::String`, `license::String`: attribution carried from the source.
- `created::DateTime`: registration time.
- `attrs::Dict{String, Any}`: free-form provenance and processing record.
"""
@kwdef struct BathyProductMeta
    key::Symbol
    source::Symbol
    kind::Symbol
    tier::Symbol
    variables::Vector{String} = String[]
    region::BathyRegion = (0.0, 0.0, 0.0, 0.0)
    resolution_deg::Union{Nothing, Float64} = nothing
    vertical_datum::String = "unknown"
    location::String = ""
    checksum::String = ""
    derived_from::Vector{Symbol} = Symbol[]
    provider::String = ""
    license::String = ""
    created::DateTime = Dates.now()
    attrs::Dict{String, Any} = Dict{String, Any}()
end

"""
    BathyProduct{D}

A metadata record paired with its in-memory payload. `D` is a
`TethysDataset` for every product: gridded fields carry `:lon`/`:lat` axes,
while coastline tables carry a `:points` axis with a `geometry` column.

Product fields are reached through the metadata; use `product_data`,
`product_key`, `product_tier`, and `product_region` rather than indexing the
bundle.
"""
struct BathyProduct{D}
    meta::BathyProductMeta
    data::D
end

product_data(p::BathyProduct) = p.data
product_key(p::BathyProduct) = p.meta.key
product_tier(p::BathyProduct) = p.meta.tier
product_region(p::BathyProduct) = p.meta.region
product_source(p::BathyProduct) = p.meta.source

# ==============================================================================
# Assimilation settings
# ==============================================================================

"""
    AssimilationConfig

Settings for one bathymetry or coastline assimilation run.

# Fields
- `region::BathyRegion`: target window `(lon_min, lon_max, lat_min, lat_max)`.
- `resolution_deg::Float64`: target grid spacing in degrees.
- `sources::Vector{Symbol}`: source keys in the order they are considered.
  An empty vector selects every registered source that covers the region.
- `varname::String`: elevation variable name in the assembled product.
- `blend::Symbol`: overlap rule, one of `:priority`, `:weighted`, `:mean`,
  `:maximum_depth`, `:minimum_depth`.
- `priority::Dict{Symbol, Int}`: per-run priority overrides.
- `weights::Dict{Symbol, Float64}`: per-run weights for `:weighted`.
- `datum_offsets::Dict{String, Float64}`: elevation offsets in metres added to a
  source's values, keyed by vertical datum name (for example
  `Dict("Chart Datum" => 2.5)`). Merging sources on different datums without an
  offset is reported by the pipeline rather than silently accepted.
- `min_depth::Float64`, `max_depth::Float64`: admissible water-depth bounds in
  metres, used by quality control.
- `smooth_passes::Int`, `smooth_alpha::Float64`: optional topographic
  relaxation passed to `Tethys.smooth_bathymetry`.
- `key::Symbol`: repository key of the assembled product.
- `tier::Symbol`: canonical tier the assembled product is registered at.
- `force::Bool`: re-ingest sources even when a cached product exists.
- `despike_threshold::Float64`: neighbour-median deviation above which a cell
  is treated as a spike, in metres. Zero disables the test.
- `fill_missing::Bool`: fill cells with no source coverage from neighbours.
- `method::Symbol`: regridding method, `:bilinear` or `:nearest`.
- `terrain_variables::Vector{Symbol}`: terrain fields computed and stored with
  the assimilated elevation (`TERRAIN_VARIABLES`); empty disables them.
- `terrain_window::Int`: odd moving-window size for the local variability
  fields.
"""
@kwdef mutable struct AssimilationConfig
    region::BathyRegion = (-66.0, -58.0, 42.0, 47.0)
    resolution_deg::Float64 = 1.0 / 60.0
    sources::Vector{Symbol} = Symbol[]
    varname::String = "elevation"
    blend::Symbol = :priority
    priority::Dict{Symbol, Int} = Dict{Symbol, Int}()
    weights::Dict{Symbol, Float64} = Dict{Symbol, Float64}()
    datum_offsets::Dict{String, Float64} = Dict{String, Float64}()
    min_depth::Float64 = 0.0
    max_depth::Float64 = 12_000.0
    smooth_passes::Int = 0
    smooth_alpha::Float64 = 0.5
    key::Symbol = :assimilated_bathymetry
    tier::Symbol = :derived
    force::Bool = false
    despike_threshold::Float64 = 0.0
    fill_missing::Bool = true
    method::Symbol = :bilinear
    terrain_variables::Vector{Symbol} = [:depth, :slope, :curvature,
                                         :roughness, :relief]
    terrain_window::Int = 3
end
