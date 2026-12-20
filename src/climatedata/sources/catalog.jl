"""
    catalog.jl

    Dataset catalog for Tethys - a centralized registry for tracking and managing
    geospatial datasets across multiple sources and backends.

    Provides database-like functionality for discovering, accessing, and managing
    oceanographic and geographic datasets with metadata, location tracking,
    versioning, and querying capabilities.
"""
module CatalogModule
using ..Tethys.Types
using ..Tethys.StorageRegistry

using Dates
using UUIDs
using SHA
using TOML
using Interpolations
using DataFrames
using Downloads
using HTTP

# ============================================================================
# Catalog Entry Types
# ============================================================================

"""
    DatasetEntry

    A single entry in the dataset catalog representing a discoverable dataset.
    
    This is the core metadata record that tracks what datasets are available,
    where they are located, and how to access them.

    `tier` uses the medallion vocabulary shared with the manifest: `:raw`,
    `:discretized`, or `:modelled`. Registration and updates reject other values;
    loading an older catalog preserves whatever it stored.
"""
@kwdef mutable struct DatasetEntry
    # Core identification
    uuid::UUID = UUIDs.uuid4()                    # Unique identifier for this entry
    name::String = ""                             # Human-readable name
    key::Symbol = Symbol("")                      # Short key for easy reference
    
    # Dataset characteristics
    variables::Vector{String} = String[]          # List of available variables
    dimensions::Dict{String, Dimension} = Dict{String, Dimension}()  # Dimension info
    temporal_coverage::Tuple{DateTime, DateTime} = (DateTime(1970,1,1), DateTime(1970,1,1))  # Time range
    spatial_bounds::Tuple{Float64, Float64, Float64, Float64} = (0.0, 0.0, 0.0, 0.0)  # (min_lon, max_lon, min_lat, max_lat)
    vertical_range::Tuple{Float64, Float64} = (0.0, 0.0)  # (min_depth, max_depth) in meters (positive down)
    
    # Source and access information
    source::String = ""                           # Original source (URL, DOI, etc.)
    location::String = ""                         # Local or remote location where dataset is stored/cached
    access_method::Symbol = :file                 # :file, :http, :opendap, :s3, etc.
    format::Symbol = :unknown                     # :zarr, :netcdf, :geoparquet, :csv, etc.
    
    # Metadata and provenance
    attributes::Dict{String, Any} = Dict{String, Any}()  # Global attributes from source
    credits::String = ""                          # Attribution/citation requirements
    license::String = ""                          # License information
    notes::String = ""                            # Additional notes
    
    # Lakehouse tiering & lineage
    tier::Symbol = :raw                           # :raw | :discretized | :modelled, or TethysBathy's :processed | :derived
    producer::String = ""                         # Source project/org (e.g. "NOAA", "TethysFlow.jl")
    derived_from::Vector{Symbol} = Symbol[]       # Upstream dataset keys in catalog used to build this
    checksum::String = ""                         # SHA-256 digest of stored artifact
    
    # Catalog management
    registered::DateTime = Dates.now()            # When this entry was added to catalog
    updated::DateTime = Dates.now()               # When this entry was last updated
    version::String = "1.0"                       # Version of this catalog entry
    active::Bool = true                           # Whether this entry is currently active
    priority::Int = 0                             # Priority for selection (higher = preferred)
    
    # Usage tracking
    access_count::Int = 0                         # Number of times this dataset has been accessed
    last_accessed::DateTime = Dates.now()         # When it was last accessed
    total_download_size::UInt64 = 0               # Total bytes downloaded for this dataset
end

const _KNOWN_TIERS = (:raw, :discretized, :modelled, :processed, :derived)

function _check_tier(tier::Symbol)
    tier in _KNOWN_TIERS || throw(ArgumentError(
        "Unknown dataset tier $(repr(tier)). Known tiers: " *
        join(string.(_KNOWN_TIERS), ", ") * "."))
    return tier
end

"""
    CatalogStats

    Statistics about the catalog itself.
"""
@kwdef struct CatalogStats
    total_entries::Int = 0
    active_entries::Int = 0
    total_size_estimate::UInt64 = 0
    last_updated::DateTime = Dates.now()
    unique_formats::Set{Symbol} = Set{Symbol}()
    unique_access_methods::Set{Symbol} = Set{Symbol}()
end

# ============================================================================
# Catalog Storage and Management
# ============================================================================

"""
    TethysDataCatalog

    Main catalog structure that holds all dataset entries and provides
    querying and management capabilities.
"""
mutable struct TethysDataCatalog
    # Storage
    entries::Dict{UUID, DatasetEntry}
    key_index::Dict{Symbol, UUID}
    name_index::Dict{String, Vector{UUID}}
    
    # Configuration
    catalog_file::String                     # Path to persistent catalog storage
    auto_save::Bool                          # Whether to automatically save to disk
    readonly::Bool                           # Whether catalog is read-only
    
    # Statistics (cached)
    stats::CatalogStats
    stats_dirty::Bool                        # Whether stats need recalculation
    
    # Metadata
    description::String                      # Description of this catalog
    version::String                          # Catalog schema version
    created::DateTime                        # When catalog was created
    updated::DateTime                        # When catalog was last modified

    function TethysDataCatalog(
        catalog_file::String = "";
        entries = Dict{UUID, DatasetEntry}(),
        key_index = Dict{Symbol, UUID}(),
        name_index = Dict{String, Vector{UUID}}(),
        auto_save::Bool = true,
        readonly::Bool = false,
        stats::CatalogStats = CatalogStats(),
        stats_dirty::Bool = true,
        description::String = "",
        version::String = "1.0",
        created::DateTime = Dates.now(),
        updated::DateTime = Dates.now()
    )
        cat = new(
            entries, key_index, name_index,
            catalog_file, auto_save, readonly,
            stats, stats_dirty,
            description, version, created, updated
        )
        if !isempty(catalog_file) && isfile(catalog_file)
            load_catalog!(cat, catalog_file)
        end
        return cat
    end
end




const _TOML_REGISTRY_SCHEMA_VERSION = 1

"""
    _toml_value(v) -> value | nothing

Coerce one catalog value into a representation supported by TOML.
Returns `nothing` when the key should be omitted.
"""
function _toml_value(v)
    (v === nothing || v isa Missing) && return nothing
    v isa Symbol && return String(v)
    v isa UUID && return string(v)
    v isa Union{Date, Dates.TimeType} && return string(v)
    v isa Bool && return v
    v isa Integer && return v
    if v isa AbstractFloat
        isfinite(v) && return v
        return string(v)
    end
    v isa AbstractString && return v
    if v isa AbstractDict
        out = Dict{String, Any}()
        for (k, val) in v
            clean = _toml_value(val)
            clean === nothing || (out[String(k)] = clean)
        end
        return out
    end
    if v isa AbstractVector || v isa Tuple
        vals = Any[_toml_value(x) for x in v]
        vals = Any[x === nothing ? "" : x for x in vals]
        kinds = Set(typeof.(vals))
        if length(kinds) <= 1
            return Any[vals...]
        end
        if all(x -> x isa Integer || x isa AbstractFloat, vals)
            return Any[Float64(x) for x in vals]
        end
        return String[string(x) for x in vals]
    end
    v isa AbstractSet && return sort!(String[string(x) for x in v])
    return string(v)
end

function _toml_entry_order(entries)
    return sort!(
        collect(entries);
        by = e -> (isempty(String(e.key)), String(e.key), e.name, string(e.uuid))
    )
end

"""
    _usage_log_path(catalog::TethysDataCatalog) -> String

Path for append-only usage events beside the registry file: `<stem>.usage.jsonl`.
"""
function _usage_log_path(catalog::TethysDataCatalog)
    file = catalog.catalog_file
    isempty(file) && return ""
    dir = dirname(abspath(file))
    stem = first(splitext(basename(file)))
    return joinpath(dir, stem * ".usage.jsonl")
end

function _append_usage_event(
    catalog::TethysDataCatalog,
    uuid::UUID,
    event::Symbol;
    bytes::Union{Nothing, Int} = nothing
)
    path = _usage_log_path(catalog)
    isempty(path) && return false
    mkpath(dirname(path))
    entry = get(catalog.entries, uuid, nothing)
    key = entry === nothing ? "" : String(entry.key)
    ts = Dates.format(Dates.now(), dateformat"yyyy-mm-ddTHH:MM:SS")
    open(path, "a") do io
        println(io, ts, "	", uuid, "	", event, "	", key,
                "	", bytes === nothing ? "" : string(bytes))
    end
    return true
end

"""
    load_catalog!(catalog::TethysDataCatalog, file::String) -> TethysDataCatalog

Load catalog entries from a TOML catalog file, replacing the catalog's existing
entries and indices rather than merging into them.

# Inputs
- `catalog`: Target `TethysDataCatalog` to populate.
- `file`: Path to the TOML catalog file.

# Outputs
- The updated `TethysDataCatalog`.
"""
function load_catalog!(catalog::TethysDataCatalog, file::String)
    if !isfile(file)
        throw(ArgumentError("Catalog file does not exist: $file"))
    end

    data = try
        TOML.parsefile(file)
    catch e
        throw(ErrorException("Failed to parse catalog TOML $file: $e"))
    end

    head = get(data, "catalog", Dict{String, Any}())
    catalog.description = String(get(head, "description", ""))
    catalog.version = String(get(head, "version", "1.0"))
    if haskey(head, "created")
        catalog.created = Dates.DateTime(string(head["created"]))
    end
    if haskey(head, "updated")
        catalog.updated = Dates.DateTime(string(head["updated"]))
    end
    catalog.readonly = Bool(get(head, "readonly", false))
    catalog.auto_save = Bool(get(head, "auto_save", true))

    # A load replaces the catalog's contents; it does not merge into them. Without this
    # reset a second load duplicated every name-index UUID and left stale key mappings.
    empty!(catalog.entries)
    empty!(catalog.key_index)
    empty!(catalog.name_index)

    rows = get(data, "dataset", [])
    for row in rows
        entry = _deserialize_entry(row)
        catalog.entries[entry.uuid] = entry
        if entry.key !== Symbol("")
            catalog.key_index[entry.key] = entry.uuid
        end
        if !isempty(entry.name)
            if !haskey(catalog.name_index, entry.name)
                catalog.name_index[entry.name] = UUID[]
            end
            push!(catalog.name_index[entry.name], entry.uuid)
        end
    end

    _update_stats!(catalog)
    catalog.updated = Dates.now()
    return catalog
end

"""
    save_catalog(catalog::TethysDataCatalog, file::String = "") -> Nothing

Save catalog entries to a TOML catalog file atomically.

# Inputs
- `catalog`: `TethysDataCatalog` to serialize.
- `file`: Destination file path. If empty, uses `catalog.catalog_file`.
"""
function save_catalog(catalog::TethysDataCatalog, file::String = "")
    target_file = isempty(file) ? catalog.catalog_file : file

    if isempty(target_file)
        throw(ArgumentError("No catalog file specified for saving"))
    end

    if catalog.readonly
        throw(ArgumentError("Catalog is read-only and cannot be saved"))
    end

    # Stamp before serializing: the header written below is the file's record of when
    # it was saved, so setting it afterwards left the persisted timestamp one save stale.
    catalog.updated = Dates.now()

    entry_tables = Vector{Dict{String, Any}}()
    for e in _toml_entry_order(values(catalog.entries))
        t = _toml_value(_serialize_entry(e))
        dims = Dict{String, Any}()
        for (name, dim) in pairs(e.dimensions)
            ser = _toml_value(_serialize_dimension(dim))
            ser isa AbstractDict && (dims[String(name)] = ser)
        end
        t["dimensions"] = dims
        push!(entry_tables, t)
    end

    data = Dict{String, Any}(
        "catalog" => Dict{String, Any}(
            "schema_version" => _TOML_REGISTRY_SCHEMA_VERSION,
            "description" => catalog.description,
            "version" => catalog.version,
            "created" => string(catalog.created),
            "updated" => string(catalog.updated),
            "readonly" => catalog.readonly,
            "auto_save" => catalog.auto_save,
        ),
        "dataset" => entry_tables
    )

    mkpath(dirname(abspath(target_file)))
    dir = dirname(abspath(target_file))
    tmp, tmpio = mktemp(dir)
    try
        open(io -> TOML.print(io, data; sorted = true), tmp, "w")
        close(tmpio)
        mv(tmp, target_file; force = true)
    catch e
        isfile(tmp) && rm(tmp; force = true)
        rethrow(e)
    end

    return nothing
end
    
# ============================================================================
# Entry Serialization/Deserialization
# ============================================================================

function _serialize_entry(entry::DatasetEntry)::Dict{String, Any}
    return Dict{String, Any}(
        "uuid" => string(entry.uuid),
        "name" => entry.name,
        "key" => string(entry.key),
        "variables" => entry.variables,
        "dimensions" => Dict{String, Any}([string(k) => _serialize_dimension(v) for (k, v) in entry.dimensions]),
        "temporal_coverage" => [string(entry.temporal_coverage[1]), string(entry.temporal_coverage[2])],
        "spatial_bounds" => collect(entry.spatial_bounds),
        "vertical_range" => collect(entry.vertical_range),
        "source" => entry.source,
        "location" => entry.location,
        "access_method" => string(entry.access_method),
        "format" => string(entry.format),
        "attributes" => entry.attributes,
        "credits" => entry.credits,
        "license" => entry.license,
        "notes" => entry.notes,
        "tier" => string(entry.tier),
        "producer" => entry.producer,
        "derived_from" => [string(s) for s in entry.derived_from],
        "checksum" => entry.checksum,
        "registered" => string(entry.registered),
        "updated" => string(entry.updated),
        "version" => entry.version,
        "active" => entry.active,
        "priority" => entry.priority,
        "access_count" => entry.access_count,
        "last_accessed" => string(entry.last_accessed),
        "total_download_size" => entry.total_download_size
    )
end

function _deserialize_entry(data::AbstractDict)::DatasetEntry
    # Handle dimensions specially
    dimensions_dict = Dict{String, Dimension}()
    if haskey(data, "dimensions") || haskey(data, :dimensions)
        dims_obj = get(data, "dimensions", get(data, :dimensions, nothing))
        if dims_obj !== nothing
            for (k, v) in pairs(dims_obj)
                dimensions_dict[string(k)] = _deserialize_dimension(v)
            end
        end
    end
    
    derived_from_raw = get(data, "derived_from", get(data, :derived_from, Any[]))
    derived_from_syms = Symbol[Symbol(s) for s in derived_from_raw]
    
    raw_uuid = get(data, "uuid", get(data, :uuid, ""))
    uuid_val = isempty(string(raw_uuid)) ? UUIDs.uuid4() : UUIDs.UUID(string(raw_uuid))

    raw_temporal = get(data, "temporal_coverage", get(data, :temporal_coverage, ["1970-01-01T00:00:00", "1970-01-01T00:00:00"]))
    raw_spatial = get(data, "spatial_bounds", get(data, :spatial_bounds, [0.0, 0.0, 0.0, 0.0]))
    raw_vertical = get(data, "vertical_range", get(data, :vertical_range, [0.0, 0.0]))

    return DatasetEntry(
        uuid = uuid_val,
        name = string(get(data, "name", get(data, :name, ""))),
        key = Symbol(get(data, "key", get(data, :key, ""))),
        variables = String[string(v) for v in get(data, "variables", get(data, :variables, String[]))],
        dimensions = dimensions_dict,
        temporal_coverage = (
            Dates.DateTime(string(raw_temporal[1])),
            Dates.DateTime(string(raw_temporal[2]))
        ),
        spatial_bounds = (
            Float64(raw_spatial[1]),
            Float64(raw_spatial[2]),
            Float64(raw_spatial[3]),
            Float64(raw_spatial[4])
        ),
        vertical_range = (
            Float64(raw_vertical[1]),
            Float64(raw_vertical[2])
        ),
        source = string(get(data, "source", get(data, :source, ""))),
        location = string(get(data, "location", get(data, :location, ""))),
        access_method = Symbol(get(data, "access_method", get(data, :access_method, "file"))),
        format = Symbol(get(data, "format", get(data, :format, "unknown"))),
        attributes = Dict{String, Any}(string(k) => v for (k, v) in pairs(get(data, "attributes", get(data, :attributes, Dict{String, Any}())))),
        credits = string(get(data, "credits", get(data, :credits, ""))),
        license = string(get(data, "license", get(data, :license, ""))),
        notes = string(get(data, "notes", get(data, :notes, ""))),
        tier = Symbol(get(data, "tier", get(data, :tier, "raw"))),
        producer = string(get(data, "producer", get(data, :producer, ""))),
        derived_from = derived_from_syms,
        checksum = string(get(data, "checksum", get(data, :checksum, ""))),
        registered = Dates.DateTime(string(get(data, "registered", get(data, :registered, string(Dates.now()))))),
        updated = Dates.DateTime(string(get(data, "updated", get(data, :updated, string(Dates.now()))))),
        version = string(get(data, "version", get(data, :version, "1.0"))),
        active = Bool(get(data, "active", get(data, :active, true))),
        priority = Int(get(data, "priority", get(data, :priority, 0))),
        access_count = Int(get(data, "access_count", get(data, :access_count, 0))),
        last_accessed = Dates.DateTime(string(get(data, "last_accessed", get(data, :last_accessed, string(Dates.now()))))),
        total_download_size = UInt64(get(data, "total_download_size", get(data, :total_download_size, 0)))
    )
end

function _serialize_dimension(dim::Dimension)::Dict{String, Any}
    return Dict{String, Any}(
        "name" => string(dim.name),
        "size" => dim.size,
        "coords" => dim.coords !== nothing ? collect(dim.coords) : nothing,
        "units" => dim.units,
        "standard_name" => dim.standard_name,
        "dim_type" => string(dim.dim_type),
        "calendar" => dim.calendar,
        "is_unlimited" => dim.is_unlimited
    )
end

function _deserialize_dimension(data::AbstractDict)::Dimension
    # `string(dim)` here matches what `_serialize_dimension` wrote (e.g. "DIM_SPATIAL");
    # @enum has no String constructor, unlike what the old code assumed.
    dim_type = get(_DIM_TYPE_BY_NAME, string(get(data, "dim_type", "DIM_GENERIC")), DIM_GENERIC)
    return Dimension(
        name = Symbol(get(data, "name", "")),
        size = get(data, "size", nothing),
        coords = let c = get(data, "coords", nothing); c !== nothing ? collect(c) : nothing end,
        units = get(data, "units", ""),
        standard_name = get(data, "standard_name", nothing),
        dim_type = dim_type,
        calendar = get(data, "calendar", nothing),
        is_unlimited = get(data, "is_unlimited", false)
    )
end

const _DIM_TYPE_BY_NAME = Dict{String, DimensionType}(
    string(DIM_SPATIAL)    => DIM_SPATIAL,
    string(DIM_TEMPORAL)   => DIM_TEMPORAL,
    string(DIM_PARAMETRIC) => DIM_PARAMETRIC,
    string(DIM_GENERIC)    => DIM_GENERIC,
)

# ============================================================================
# Catalog Statistics
# ============================================================================

"""
    _update_stats!(catalog::TethysDataCatalog)

    Recalculate cached statistics for the catalog.
"""
function _update_stats!(catalog::TethysDataCatalog)
    active_count = 0
    total_size = UInt64(0)
    formats = Set{Symbol}()
    methods = Set{Symbol}()
    
    for entry in values(catalog.entries)
        if entry.active
            active_count += 1
        end
        # Rough size estimate (could be improved)
        total_size += entry.total_download_size
        push!(formats, entry.format)
        push!(methods, entry.access_method)
    end
    
    catalog.stats = CatalogStats(
        total_entries = length(catalog.entries),
        active_entries = active_count,
        total_size_estimate = total_size,
        last_updated = Dates.now(),
        unique_formats = formats,
        unique_access_methods = methods
    )
    
    catalog.stats_dirty = false
    return nothing
end

"""
    get_stats(catalog::TethysDataCatalog) -> CatalogStats

    Get current catalog statistics (recalculates if dirty).
"""
function get_stats(catalog::TethysDataCatalog)
    if catalog.stats_dirty
        _update_stats!(catalog)
    end
    return catalog.stats
end

# ============================================================================
# Catalog Modification Functions
# ============================================================================

"""
    register_dataset!(catalog::TethysDataCatalog, entry::DatasetEntry) -> UUID

    Register a new dataset entry in the catalog.
    Returns the UUID of the registered entry.
"""
function register_dataset!(catalog::TethysDataCatalog, entry::DatasetEntry)::UUID
    if catalog.readonly
        throw(ArgumentError("Catalog is read-only and cannot be modified"))
    end

    _check_tier(entry.tier)

    # Check for conflicts with key index
    if entry.key !== Symbol("") && haskey(catalog.key_index, entry.key)
        existing_uuid = catalog.key_index[entry.key]
        if haskey(catalog.entries, existing_uuid)
            existing_entry = catalog.entries[existing_uuid]
            throw(ArgumentError(
                "Dataset key '$(entry.key)' already exists for entry '$(existing_entry.name)' " *
                "(UUID: $(existing_entry.uuid)). Use a different key or unregister first."))
        end
    end
    
    # Store the entry
    catalog.entries[entry.uuid] = entry
    
    # Update basic indices
    if entry.key !== Symbol("")
        catalog.key_index[entry.key] = entry.uuid
    end
    if !isempty(entry.name)
        if !haskey(catalog.name_index, entry.name)
            catalog.name_index[entry.name] = UUID[]
        end
        push!(catalog.name_index[entry.name], entry.uuid)
    end
    
    # Update timestamps
    entry.registered = Dates.now()
    entry.updated = Dates.now()
    catalog.updated = Dates.now()
    catalog.stats_dirty = true
    
    # Auto-save if enabled
    if catalog.auto_save && !isempty(catalog.catalog_file)
        save_catalog(catalog)
    end
    
    return entry.uuid
end
function unregister_dataset!(catalog::TethysDataCatalog, uuid::UUID)::Bool
    if catalog.readonly
        throw(ArgumentError("Catalog is read-only and cannot be modified"))
    end
    
    if !haskey(catalog.entries, uuid)
        return false
    end
    
    entry = catalog.entries[uuid]
    
    # Remove from basic indices
    if entry.key !== Symbol("") && haskey(catalog.key_index, entry.key) && catalog.key_index[entry.key] == uuid
        delete!(catalog.key_index, entry.key)
    end
    if !isempty(entry.name) && haskey(catalog.name_index, entry.name)
        idxs = catalog.name_index[entry.name]
        filter!(x -> x != uuid, idxs)
        if isempty(idxs)
            delete!(catalog.name_index, entry.name)
        end
    end
    
    # Remove entry
    delete!(catalog.entries, uuid)

    # Lineage is a reference to a key, so removing the entry must remove the references
    # too -- otherwise a later entry reusing the key inherits someone else's ancestry.
    if entry.key !== Symbol("")
        for other in values(catalog.entries)
            filter!(k -> k != entry.key, other.derived_from)
        end
    end

    # Update timestamps
    catalog.updated = Dates.now()
    catalog.stats_dirty = true
    
    # Auto-save if enabled
    if catalog.auto_save && !isempty(catalog.catalog_file)
        save_catalog(catalog)
    end
    
    return true
end
function update_dataset!(catalog::TethysDataCatalog, uuid::UUID, updates::Pair...)::DatasetEntry
    if catalog.readonly
        throw(ArgumentError("Catalog is read-only and cannot be modified"))
    end
    
    if !haskey(catalog.entries, uuid)
        throw(ArgumentError("Dataset entry not found: $uuid"))
    end
    
    entry = catalog.entries[uuid]
    # Snapshot the values the indices are keyed on *before* applying the updates: index
    # removal has to name what was there, not what is about to be. Snapshotting after the
    # fact left a stale key behind and made a rename raise KeyError on the old name.
    old_key = entry.key
    old_name = entry.name
    updates_dict = Dict{Symbol, Any}(updates)

    # A rename must not steal another entry's key: `register_dataset!` forbids duplicate
    # keys, and the index update below would otherwise overwrite the other entry's mapping.
    if haskey(updates_dict, :key)
        new_key = Symbol(updates_dict[:key])
        if new_key !== old_key && new_key !== Symbol("")
            existing_uuid = get(catalog.key_index, new_key, nothing)
            if existing_uuid !== nothing && existing_uuid != entry.uuid &&
               haskey(catalog.entries, existing_uuid)
                existing_entry = catalog.entries[existing_uuid]
                throw(ArgumentError(
                    "Dataset key '$(new_key)' already exists for entry " *
                    "'$(existing_entry.name)' (UUID: $(existing_entry.uuid)). " *
                    "Use a different key or unregister first."))
            end
        end
    end
    haskey(updates_dict, :tier) && _check_tier(Symbol(updates_dict[:tier]))

    # Apply updates
    for (key, value) in updates_dict
        if hasfield(DatasetEntry, key)
            setfield!(entry, key, value)
        else
            @warn "Ignoring unknown field: $key"
        end
    end
    
    # Update timestamp
    entry.updated = Dates.now()
    catalog.updated = Dates.now()
    catalog.stats_dirty = true
    
    # Handle index updates if key, name, temporal_coverage, spatial_bounds, or variables changed
    if haskey(updates_dict, :key) || haskey(updates_dict, :name) ||
       haskey(updates_dict, :temporal_coverage) || haskey(updates_dict, :spatial_bounds) ||
       haskey(updates_dict, :variables)
       
        # Apply updates has already been done above
       
        # Remove old values from basic indices
        if old_key !== Symbol("")
            delete!(catalog.key_index, old_key)
        end
        if !isempty(old_name)
            idxs = get(catalog.name_index, old_name, UUID[])
            filter!(x -> x != entry.uuid, idxs)
            if isempty(idxs)
                delete!(catalog.name_index, old_name)
            end
        end
       
        # Add new values to basic indices
        if entry.key !== Symbol("")
            catalog.key_index[entry.key] = entry.uuid
        end
        if !isempty(entry.name)
            if !haskey(catalog.name_index, entry.name)
                catalog.name_index[entry.name] = UUID[]
            end
            push!(catalog.name_index[entry.name], entry.uuid)
        end
    end
    
    # Auto-save if enabled
    if catalog.auto_save && !isempty(catalog.catalog_file)
        save_catalog(catalog)
    end
    
    return entry
end

function get_dataset(catalog::TethysDataCatalog, uuid::UUID)::DatasetEntry
    if !haskey(catalog.entries, uuid)
        throw(ArgumentError("Dataset entry not found: $uuid"))
    end
    return catalog.entries[uuid]
end

"""
    get_dataset_by_key(catalog::TethysDataCatalog, key::Symbol) -> DatasetEntry

    Get a dataset entry by its key.
    Throws ArgumentError if not found or multiple matches.
"""
function get_dataset_by_key(catalog::TethysDataCatalog, key::Symbol)::DatasetEntry
    if !haskey(catalog.key_index, key)
        throw(ArgumentError("No dataset found with key: :$key"))
    end
    
    uuid = catalog.key_index[key]
    if !haskey(catalog.entries, uuid)
        throw(ArgumentError("Inconsistent catalog: key index points to non-existent entry"))
    end
    
    return catalog.entries[uuid]
end

"""
    get_datasets_by_name(catalog::TethysDataCatalog, name::String)::Vector{DatasetEntry}

    Get all dataset entries matching a name (exact match).
    Returns empty vector if none found.
"""
function get_datasets_by_name(catalog::TethysDataCatalog, name::String)::Vector{DatasetEntry}
    if !haskey(catalog.name_index, name)
        return DatasetEntry[]
    end
    
    uuids = catalog.name_index[name]
    entries = DatasetEntry[]
    for uuid in uuids
        if haskey(catalog.entries, uuid)
            push!(entries, catalog.entries[uuid])
        end
    end
    return entries
end

"""
    _lon_segments(lo::Real, hi::Real) -> Vector{Tuple{Float64, Float64}}

Split a longitude interval into one or two monotonic segments in `[-180, 180]`.
`hi < lo` is read as an interval crossing the antimeridian eastward, and a span of
360 degrees or more is the whole circle.
"""
function _lon_segments(lo::Real, hi::Real)
    width = Float64(hi) - Float64(lo)
    width < 0 && (width += 360.0)
    width >= 360.0 && return [(-180.0, 180.0)]
    start = mod(Float64(lo) + 180.0, 360.0) - 180.0
    stop = start + width
    stop <= 180.0 && return [(start, stop)]
    return [(start, 180.0), (-180.0, stop - 360.0)]
end

"""
    _lon_intervals_overlap(a_lo, a_hi, b_lo, b_hi) -> Bool

Whether two longitude intervals overlap after both are normalized to `[-180, 180]`,
so 0..360 entries match -180..180 requests.
"""
function _lon_intervals_overlap(a_lo, a_hi, b_lo, b_hi)
    for (a1, a2) in _lon_segments(a_lo, a_hi), (b1, b2) in _lon_segments(b_lo, b_hi)
        a1 <= b2 && b1 <= a2 && return true
    end
    return false
end

"""
    find_datasets(catalog::TethysDataCatalog; 
                  name::Union{Nothing, String} = nothing,
                  key::Union{Nothing, Symbol} = nothing,
                  variables::Union{Nothing, Vector{String}} = nothing,
                  tier::Union{Nothing, Symbol} = nothing,
                  producer::Union{Nothing, String} = nothing,
                  derived_from::Union{Nothing, Symbol} = nothing,
                  temporal_range::Union{Nothing, Tuple{DateTime, DateTime}} = nothing,
                  spatial_bounds::Union{Nothing, Tuple{Float64, Float64, Float64, Float64}} = nothing,
                  vertical_range::Union{Nothing, Tuple{Float64, Float64}} = nothing,
                  format::Union{Nothing, Symbol} = nothing,
                  access_method::Union{Nothing, Symbol} = nothing,
                  active_only::Bool = true,
                  limit::Union{Nothing, Int} = nothing)::Vector{DatasetEntry}

    Find datasets matching various criteria.
    Returns vector of matching entries, sorted by priority (descending) then name.

    `spatial_bounds` is `(min_lon, max_lon, min_lat, max_lat)`. Longitudes are
    normalized before the overlap test, so 0..360 entries match -180..180 requests;
    an interval with `max_lon < min_lon` is read as crossing the antimeridian, and a
    span of 360 degrees or more as the whole circle. Bounds are otherwise treated as
    plain axis-aligned boxes: no geodesic, polar, or polygon handling is attempted.
"""
function find_datasets(catalog::TethysDataCatalog; 
                       name::Union{Nothing, String} = nothing,
                       key::Union{Nothing, Symbol} = nothing,
                       variables::Union{Nothing, Vector{String}} = nothing,
                       tier::Union{Nothing, Symbol} = nothing,
                       producer::Union{Nothing, String} = nothing,
                       derived_from::Union{Nothing, Symbol} = nothing,
                       temporal_range::Union{Nothing, Tuple{DateTime, DateTime}} = nothing,
                       spatial_bounds::Union{Nothing, Tuple{Float64, Float64, Float64, Float64}} = nothing,
                       vertical_range::Union{Nothing, Tuple{Float64, Float64}} = nothing,
                       format::Union{Nothing, Symbol} = nothing,
                       access_method::Union{Nothing, Symbol} = nothing,
                       active_only::Bool = true,
                       limit::Union{Nothing, Int} = nothing)::Vector{DatasetEntry}
    
    matches = DatasetEntry[]
    
    for entry in values(catalog.entries)
        # Skip inactive entries if requested
        if active_only && !entry.active
            continue
        end
        
        # Check name
        if !(name === nothing) && entry.name != name
            continue
        end
        
        # Check key
        if !(key === nothing) && entry.key != key
            continue
        end

        # Check lakehouse tier
        if !(tier === nothing) && entry.tier != tier
            continue
        end

        # Check producer
        if !(producer === nothing) && entry.producer != producer
            continue
        end

        # Check upstream lineage (derived_from)
        if !(derived_from === nothing) && !(derived_from in entry.derived_from)
            continue
        end
        
        # Check variables (if specified, all must be present)
        if !(variables === nothing)
            missing_vars = setdiff(variables, entry.variables)
            if !isempty(missing_vars)
                continue
            end
        end
        
        # Check temporal range (overlap required)
        if !(temporal_range === nothing)
            req_start, req_end = temporal_range
            entry_start, entry_end = entry.temporal_coverage
            if entry_end < req_start || req_end < entry_start
                continue  # No overlap
            end
        end
        
        # Check spatial bounds (overlap required)
        if !(spatial_bounds === nothing)
            req_min_lon, req_max_lon, req_min_lat, req_max_lat = spatial_bounds
            entry_min_lon, entry_max_lon, entry_min_lat, entry_max_lat = entry.spatial_bounds
            if entry_max_lat < req_min_lat || req_max_lat < entry_min_lat ||
               !_lon_intervals_overlap(entry_min_lon, entry_max_lon,
                                       req_min_lon, req_max_lon)
                continue  # No overlap
            end
        end
        
        # Check vertical range (overlap required)
        if !(vertical_range === nothing)
            req_min_depth, req_max_depth = vertical_range
            entry_min_depth, entry_max_depth = entry.vertical_range
            if entry_max_depth < req_min_depth || req_max_depth < entry_min_depth
                continue  # No overlap
            end
        end
        
        # Check format
        if !(format === nothing) && entry.format != format
            continue
        end
        
        # Check access method
        if !(access_method === nothing) && entry.access_method != access_method
            continue
        end
        
        # All checks passed - add to matches
        push!(matches, entry)
    end
    
    # Sort by priority (descending), then by name
    sort!(matches, by = x -> (-x.priority, lowercase(x.name)))
    
    # Apply limit if specified
    if !(limit === nothing)
        if length(matches) > limit
            resize!(matches, limit)
        end
    end
    
    return matches
end

"""
    get_best_dataset(catalog::TethysDataCatalog; kwargs...) -> DatasetEntry

    Get the single best matching dataset based on criteria.
    Throws ArgumentError if none found or multiple equally good matches.
    Returns the highest priority match.
"""
function get_best_dataset(catalog::TethysDataCatalog; kwargs...)::DatasetEntry
    matches = find_datasets(catalog; kwargs...)
    
    if isempty(matches)
        throw(ArgumentError("No datasets found matching criteria"))
    end
    
    # If there's a clear winner (highest priority), return it
    if length(matches) == 1 || matches[1].priority > matches[2].priority
        return matches[1]
    else
        # Multiple entries with same highest priority
        names = join([entry.name for entry in matches if entry.priority == matches[1].priority], ", ")
        throw(ArgumentError(
            "Multiple datasets found with equal highest priority: $names. " *
            "Please refine your search criteria or specify a key/name directly."))
    end
end

# ============================================================================
# Dataset Access and Usage Tracking
# ============================================================================

"""
    access_dataset!(catalog::TethysDataCatalog, uuid::UUID) -> DatasetEntry

    Record that a dataset has been accessed, updating usage statistics.
    Returns the dataset entry.
"""
function access_dataset!(catalog::TethysDataCatalog, uuid::UUID)::DatasetEntry
    if catalog.readonly
        throw(ArgumentError("Catalog is read-only and cannot be modified"))
    end
    if !haskey(catalog.entries, uuid)
        throw(ArgumentError("Dataset entry not found: $uuid"))
    end
    
    entry = catalog.entries[uuid]
    entry.access_count += 1
    entry.last_accessed = Dates.now()
    catalog.updated = Dates.now()
    catalog.stats_dirty = true
    
    # Auto-save if enabled
    if catalog.auto_save && !isempty(catalog.catalog_file)
            _append_usage_event(catalog, uuid, :access)
    end
    
    return entry
end

"""
    record_download!(catalog::TethysDataCatalog, uuid::UUID, bytes_downloaded::UInt64) -> DatasetEntry

    Record that data was downloaded for a dataset, updating storage statistics.
    Returns the dataset entry.
"""
function record_download!(catalog::TethysDataCatalog, uuid::UUID, bytes_downloaded::UInt64)::DatasetEntry
    if catalog.readonly
        throw(ArgumentError("Catalog is read-only and cannot be modified"))
    end
    if !haskey(catalog.entries, uuid)
        throw(ArgumentError("Dataset entry not found: $uuid"))
    end
    
    entry = catalog.entries[uuid]
    entry.total_download_size += bytes_downloaded
    catalog.updated = Dates.now()
    catalog.stats_dirty = true
    
    # Auto-save if enabled
    if catalog.auto_save && !isempty(catalog.catalog_file)
        _append_usage_event(catalog, uuid, :download; bytes = Int(bytes_downloaded))
    end
    
    return entry
end

# ============================================================================
# Catalog Import/Export Utilities
# ============================================================================

"""
    export_catalog_to_csv(catalog::TethysDataCatalog, file::String)

Export catalog entries to a CSV file for external analysis.
Uses `writedlm` (no CSV.jl dependency).
"""
function export_catalog_to_csv(catalog::TethysDataCatalog, file::String)
    open(file, "w") do io
        # Write header
        header = [
            "uuid", "name", "key", "variables", "temporal_start", "temporal_end",
            "min_lon", "max_lon", "min_lat", "max_lat", "min_depth", "max_depth",
            "source", "location", "access_method", "format", "credits", "license",
            "registered", "updated", "version", "active", "priority", 
            "access_count", "last_accessed", "total_download_size"
        ]
        writedlm(io, [header], ',')

        # Write data rows
        for entry in values(catalog.entries)
            row = [
                string(entry.uuid),
                entry.name,
                string(entry.key),
                join(entry.variables, "|"),  # Pipe-separated list of variables
                string(entry.temporal_coverage[1]),
                string(entry.temporal_coverage[2]),
                entry.spatial_bounds[1], entry.spatial_bounds[2],  # min_lon, max_lon
                entry.spatial_bounds[3], entry.spatial_bounds[4],  # min_lat, max_lat
                entry.vertical_range[1], entry.vertical_range[2],  # min_depth, max_depth
                entry.source,
                entry.location,
                string(entry.access_method),
                string(entry.format),
                entry.credits,
                entry.license,
                string(entry.registered),
                string(entry.updated),
                entry.version,
                entry.active ? "true" : "false",
                entry.priority,
                entry.access_count,
                string(entry.last_accessed),
                entry.total_download_size
            ]
            writedlm(io, [row], ',')
        end
    end

    return nothing
end

# ============================================================================
# Lakehouse Publishing and Fetching
# ============================================================================

"""
    publish_dataset!(catalog::TethysDataCatalog, entry::DatasetEntry; save_now::Bool = true) -> UUID
    publish_dataset!(catalog::TethysDataCatalog, location::String; kwargs...) -> UUID

Publish and index a dataset into the Tethys lakehouse repository.
"""
function publish_dataset!(catalog::TethysDataCatalog, entry::DatasetEntry; save_now::Bool = true)::UUID
    uuid = register_dataset!(catalog, entry)
    if save_now && !catalog.auto_save && !isempty(catalog.catalog_file)
        save_catalog(catalog)
    end
    return uuid
end

function publish_dataset!(
    catalog::TethysDataCatalog,
    location::String;
    key::Symbol,
    name::String,
    tier::Symbol = :raw,
    producer::String = "",
    derived_from::Vector{Symbol} = Symbol[],
    format::Symbol = :zarr,
    variables::Vector{String} = String[],
    spatial_bounds::Tuple{Float64, Float64, Float64, Float64} = (0.0, 0.0, 0.0, 0.0),
    temporal_coverage::Tuple{DateTime, DateTime} = (DateTime(1970, 1, 1), DateTime(1970, 1, 1)),
    notes::String = "",
    compute_hash::Bool = false,
    save_now::Bool = true
)::UUID
    entry = DatasetEntry(
        key = key,
        name = name,
        tier = tier,
        producer = producer,
        derived_from = derived_from,
        format = format,
        location = location,
        variables = variables,
        spatial_bounds = spatial_bounds,
        temporal_coverage = temporal_coverage,
        notes = notes,
        checksum = ""
    )
    if compute_hash
        # Hash what a reader will actually open: `dataset_location` resolves a relative
        # `location` against `lakehouse_dir()`, so hashing the raw field would miss it.
        resolved = dataset_location(entry)
        entry.checksum = ispath(resolved) ?
            parentmodule(@__MODULE__).LakehouseModule.compute_lakehouse_checksum(resolved) : ""
    end
    return publish_dataset!(catalog, entry; save_now = save_now)
end

"""
    fetch_catalog_dataset(catalog::TethysDataCatalog, key::Symbol) -> DatasetEntry

Fetch a registered dataset entry by key, recording the access count.
"""
function fetch_catalog_dataset(catalog::TethysDataCatalog, key::Symbol)::DatasetEntry
    entry = get_dataset_by_key(catalog, key)
    access_dataset!(catalog, entry.uuid)
    return entry
end

"""
    dataset_location(entry::DatasetEntry) -> String

Resolve the filesystem path for a dataset entry.
If `entry.location` is already an absolute path, it is returned normalized.
If `entry.location` is a relative path, it is resolved against `lakehouse_dir()`.
Returns an empty string if `entry.location` is empty.
"""
function dataset_location(entry::DatasetEntry)::String
    loc = entry.location
    if isempty(loc)
        return ""
    end
    if isabspath(loc)
        return normpath(loc)
    end
    return normpath(joinpath(parentmodule(@__MODULE__).lakehouse_dir(), loc))
end

# ============================================================================
# Convenience Functions and Default Catalog
# ============================================================================

"""
    default_catalog_path() -> String

Path of the single shared catalog: `projects/lakehouse/catalog.toml`.
"""
function default_catalog_path()
    return joinpath(parentmodule(@__MODULE__).lakehouse_dir(), "catalog.toml")
end

"""
    GlobalCatalog

    A lazy-initialized global catalog instance for convenient access.
    The catalog is created on first access from `default_catalog_path()`
    (`<lakehouse>/catalog.toml`), so merely loading this package does not bind to a
    catalog file or trigger any I/O.
"""
const GlobalCatalog = Ref{Union{Nothing, TethysDataCatalog}}(nothing)

"""
    get_global_catalog() -> TethysDataCatalog

Get the global catalog instance, initializing it lazily on first access.
"""
function get_global_catalog()
    if GlobalCatalog[] === nothing
        GlobalCatalog[] = TethysDataCatalog(default_catalog_path())
    end
    return GlobalCatalog[]
end

"""
    init_global_catalog!(catalog_file::String=""; kwargs...)

Initialize the global catalog with optional file and parameters.
"""
function init_global_catalog!(catalog_file::String=""; kwargs...)
    GlobalCatalog[] = TethysDataCatalog(isempty(catalog_file) ? default_catalog_path() : catalog_file; kwargs...)
    return GlobalCatalog[]
end

# ============================================================================
# Export Public Interface
# ============================================================================

export TethysDataCatalog,
       DatasetEntry,
       CatalogStats,
       
       # Construction and persistence
       default_catalog_path,
       load_catalog!,
       save_catalog,
              
       # Catalog modification & lakehouse publishing
       register_dataset!,
       unregister_dataset!,
       update_dataset!,
       publish_dataset!,
       fetch_catalog_dataset,
       dataset_location,
       
       # Query and discovery
       get_dataset,
       get_dataset_by_key,
       get_datasets_by_name,
       find_datasets,
       get_best_dataset,
       
       # Usage tracking
       access_dataset!,
       record_download!,
       
       # Statistics
       get_stats,
       
       # Import/export
       export_catalog_to_csv,
       
       # Global catalog
       get_global_catalog,
       init_global_catalog!


end # module CatalogModule

