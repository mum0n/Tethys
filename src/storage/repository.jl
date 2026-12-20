"""
    repository.jl

The TethysBathy local repository: a `TethysDataCatalog` over the shared
lakehouse plus the read/write verbs that move bathymetry and coastline products
between memory and disk.
"""

# ==============================================================================
# Repository object
# ==============================================================================

"""
    BathyRepository

Handle to the local TethysBathy data repository.

# Fields
- `root::String`: repository root directory; defaults to `bathy_store_root()`.
- `catalog::TethysDataCatalog`: the product registry persisted at
  `<root>/catalog.toml`.

Construct with `BathyRepository()` to use the configured lakehouse location,
or `BathyRepository(root = mktempdir())` for an isolated repository. When
`create = true` the root directory and a writable catalog are initialized on
construction.
"""
struct BathyRepository
    root::String
    catalog::TethysDataCatalog
end

function BathyRepository(; root::AbstractString = bathy_store_root(), create::Bool = true)
    # Absolute, so catalog locations written from this root do not later resolve
    # against a different base (the shared lakehouse) when they are read back.
    root_path = abspath(normpath(String(root)))
    create && mkpath(root_path)
    catalog_file = joinpath(root_path, "catalog.toml")
    catalog = TethysDataCatalog(
        catalog_file;
        auto_save = create,
        readonly = !create,
        description = "TethysBathy bathymetry and coastline repository",
    )
    return BathyRepository(root_path, catalog)
end

repository_root(repo::BathyRepository) = repo.root
repository_catalog(repo::BathyRepository) = repo.catalog

"""
    save_repository!(repo) -> Nothing

Persist the catalog to `<root>/catalog.toml`.
"""
function save_repository!(repo::BathyRepository)
    save_catalog(repo.catalog)
    return nothing
end

# ==============================================================================
# Paths and artefacts
# ==============================================================================

"""
    product_extension(kind) -> String

Storage extension for a product kind: coastline tables are stored as
GeoParquet (`.parquet`), all gridded and point products as Zarr (`.zarr`).
"""
product_extension(kind::Symbol) =
    kind === :coastline ? ".parquet" : ".zarr"

"""
    product_path(repo, key; tier = :derived, kind = :gridded) -> String

Canonical artefact path for a product: `<root>/<tier>/<key><extension>`.
"""
function product_path(repo::BathyRepository, key::Symbol;
                      tier = :derived, kind::Symbol = :gridded)::String
    canonical = resolve_tier(tier)
    return joinpath(repo.root, string(canonical), string(key) * product_extension(kind))
end

"""
    _path_bytes(path) -> Int

Total size in bytes of a file or of every file below a directory.
"""
function _path_bytes(path::AbstractString)::Int
    isfile(path) && return filesize(path)
    isdir(path) || return 0
    total = 0
    for (root, _, files) in walkdir(path)
        for file in files
            total += filesize(joinpath(root, file))
        end
    end
    return total
end

# ==============================================================================
# Catalog entries
# ==============================================================================

"""
    _entry_payload(meta::BathyProductMeta) -> Dict{String, Any}

The product metadata fields that `DatasetEntry` does not model directly,
stored in `DatasetEntry.attributes`.
"""
function _entry_payload(meta::BathyProductMeta)
    # Free-form product attributes come first so the fixed schema fields below
    # cannot be shadowed by a driver's custom key.
    payload = Dict{String, Any}(String(k) => v for (k, v) in meta.attrs)
    payload["resolution_deg"] = meta.resolution_deg
    payload["vertical_datum"] = meta.vertical_datum
    payload["source"] = string(meta.source)
    payload["kind"] = string(meta.kind)
    payload["checksum_algorithm"] = "sha256"
    payload["product_created"] = string(meta.created)
    return payload
end

"""
    _entry_from_meta(meta::BathyProductMeta; priority = 0) -> DatasetEntry

Build a catalog entry from product metadata. Spatial bounds are stored in
`(lon_min, lon_max, lat_min, lat_max)` order, matching `BathyRegion`.
"""
function _entry_from_meta(meta::BathyProductMeta; priority::Int = 0)
    format = meta.kind === :coastline ? :geoparquet : :zarr
    return DatasetEntry(
        name = string(meta.key),
        key = meta.key,
        variables = meta.variables,
        spatial_bounds = meta.region,
        source = meta.provider,
        location = meta.location,
        access_method = :file,
        format = format,
        attributes = _entry_payload(meta),
        credits = meta.provider,
        license = meta.license,
        notes = get(meta.attrs, "notes", ""),
        tier = meta.tier,
        producer = "TethysBathy.jl",
        derived_from = meta.derived_from,
        checksum = meta.checksum,
        priority = priority,
    )
end

"""
    _upsert_entry!(repo, entry) -> UUID

Register `entry`, or update the existing entry with the same key in place.
Returns the entry UUID.
"""
function _upsert_entry!(repo::BathyRepository, entry::DatasetEntry)
    existing_uuid = get(repo.catalog.key_index, entry.key, nothing)
    if existing_uuid === nothing
        return register_dataset!(repo.catalog, entry)
    end
    existing = get_dataset(repo.catalog, existing_uuid)
    existing.location = entry.location
    existing.variables = entry.variables
    existing.spatial_bounds = entry.spatial_bounds
    existing.source = entry.source
    existing.format = entry.format
    existing.attributes = entry.attributes
    existing.credits = entry.credits
    existing.license = entry.license
    existing.notes = entry.notes
    existing.tier = entry.tier
    existing.producer = entry.producer
    existing.derived_from = entry.derived_from
    existing.checksum = entry.checksum
    existing.priority = entry.priority
    update_dataset!(repo.catalog, existing_uuid,
                    :location => existing.location,
                    :variables => existing.variables,
                    :spatial_bounds => existing.spatial_bounds,
                    :tier => existing.tier,
                    :checksum => existing.checksum,
                    :priority => existing.priority)
    return existing_uuid
end

"""
    _meta_from_entry(entry::DatasetEntry) -> BathyProductMeta

Reconstruct product metadata from a catalog entry.
"""
function _meta_from_entry(entry::DatasetEntry)
    attrs = entry.attributes
    return BathyProductMeta(
        key = entry.key,
        source = Symbol(get(attrs, "source", string(entry.key))),
        kind = Symbol(get(attrs, "kind", entry.format === :geoparquet ? "coastline" : "gridded")),
        tier = resolve_tier(entry.tier),
        variables = entry.variables,
        region = entry.spatial_bounds,
        resolution_deg = let r = get(attrs, "resolution_deg", nothing)
            r === nothing ? nothing : Float64(r)
        end,
        vertical_datum = String(get(attrs, "vertical_datum", "unknown")),
        location = entry.location,
        checksum = entry.checksum,
        derived_from = entry.derived_from,
        provider = entry.source,
        license = entry.license,
        created = let c = get(attrs, "product_created", nothing)
            c === nothing ? entry.registered : DateTime(String(c))
        end,
        attrs = copy(attrs),
    )
end

# ==============================================================================
# Storing and loading
# ==============================================================================

"""
    _ensure_product_region(meta, data) -> BathyProductMeta

Fill a degenerate region from the payload's own coordinates.
"""
function _ensure_product_region(meta::BathyProductMeta, data)
    r = meta.region
    if r[1] == r[2] || r[3] == r[4]
        all(iszero, r) || throw(ArgumentError(
            "Product $(meta.key) has a degenerate region $(r); supply a " *
            "positive-area window or leave it fully zero to derive it."))
    else
        return meta
    end
    region = if data isa TethysDataset
        if is_coastline_dataset(data)
            coastline_region(data)
        elseif haskey(data.dims, :lon) && haskey(data.dims, :lat)
            region_from_dataset(data)
        else
            # Non-geographic products (for example an HSI series over areal
            # units) have no lon/lat window to derive.
            meta.region
        end
    else
        coastline_region(data)
    end
    return _replace_meta(meta; region = region)
end

"""
    _replace_meta(meta; kwargs...) -> BathyProductMeta

Return a copy of `meta` with the named fields replaced.
"""
function _replace_meta(meta::BathyProductMeta; kwargs...)
    base = NamedTuple(f => getfield(meta, f) for f in fieldnames(BathyProductMeta))
    return BathyProductMeta(; base..., kwargs...)
end

"""
    _materialize_dataset(ds::TethysDataset) -> TethysDataset

Read every variable and coordinate into memory. Used before a store is
replaced: a payload loaded lazily from the destination would otherwise be
read after its chunks were deleted.
"""
function _materialize_dataset(ds::TethysDataset)
    variables = Dict{String, TethysArray}()
    for (name, var) in ds.variables
        variables[name] = TethysArray(Array(var.data), var.dims, var.crs, var.attrs)
    end
    coordinates = Dict{Symbol, TethysArray}()
    for (name, var) in ds.coords
        coordinates[name] = TethysArray(Array(var.data), var.dims, var.crs, var.attrs)
    end
    return TethysDataset(variables, coordinates, ds.dims, ds.crs, ds.attrs,
                         nothing, ds.source)
end

"""
    store_product!(repo, product; overwrite = false, priority = 0) -> BathyProduct

Persist a product's payload and register it in the repository catalog.

The artefact path follows the product tier and kind. When the destination
already exists and `overwrite` is false, the call raises rather than silently
replacing a stored product; pass `overwrite = true` to replace it. The returned
product carries the resolved location and SHA-256 digest.
"""
function store_product!(
    repo::BathyRepository,
    product::BathyProduct;
    overwrite::Bool = false,
    priority::Int = 0
)
    product.data isa TethysDataset || throw(ArgumentError(
        "Unsupported product payload type $(typeof(product.data)) for product " *
        "$(product.meta.key). Expected a TethysDataset; coastline tables are stored " *
        "as a TethysDataset with a :points axis."))
    meta = _ensure_product_region(product.meta, product.data)
    meta = _replace_meta(meta; tier = resolve_tier(meta.tier))
    # The artefact path follows THIS repository's tier and kind. A product loaded
    # from another repository carries that repository's location, and writing
    # through it would store into (or delete from) the wrong store.
    path = product_path(repo, meta.key; tier = meta.tier, kind = meta.kind)
    if !isempty(meta.location) && abspath(meta.location) != abspath(path)
        throw(ArgumentError(
            "Product $(meta.key) carries location $(meta.location), which is not the " *
            "repository path $(path). A product from another repository must be stored " *
            "under this one."))
    end
    mkpath(dirname(path))

    if ispath(path)
        overwrite || throw(ArgumentError(
            "Product $(meta.key) already exists at $(path). Pass overwrite = true " *
            "to replace it, or use a different key."))
        # A payload loaded from this store is lazy: materialize it before the
        # chunks it points at are deleted.
        product = BathyProduct(product.meta, _materialize_dataset(product.data))
        rm(path; force = true, recursive = true)
    end

    backend = meta.kind === :coastline ? :geoparquet : :zarr
    save_dataset(path, product.data; backend = backend, overwrite = true)

    checksum = compute_lakehouse_checksum(path)
    stored_meta = _replace_meta(meta; location = path, checksum = checksum)
    entry = _entry_from_meta(stored_meta; priority = priority)
    _upsert_entry!(repo, entry)
    save_repository!(repo)
    return BathyProduct(stored_meta, product.data)
end

"""
    product_entry(repo, key) -> DatasetEntry

Catalog entry for `key`, raising when the key is absent.
"""
product_entry(repo::BathyRepository, key::Symbol) = fetch_catalog_dataset(repo.catalog, key)

"""
    has_product(repo, key) -> Bool

Whether the repository registers `key`.
"""
has_product(repo::BathyRepository, key::Symbol) =
    haskey(repo.catalog.key_index, key)

"""
    load_product(repo, key; verify = true) -> BathyProduct

Read the payload registered under `key` and return it with its metadata.

When the storage configuration enables checksum verification (or `verify` is
true and the entry records a digest), the artefact's SHA-256 is recomputed and
compared before the payload is trusted; a mismatch raises rather than returning
a silently corrupted product.
"""
function load_product(repo::BathyRepository, key::Symbol;
                      verify::Bool = bathy_storage_option("verify_checksum", true))
    entry = product_entry(repo, key)
    location = dataset_location(entry)
    isempty(location) && throw(ArgumentError(
        "Catalog entry $(key) has no recorded location."))
    ispath(location) || throw(ArgumentError(
        "Catalog entry $(key) points to $(location), which does not exist. " *
        "The store may have been moved; update the catalog or re-ingest the source."))

    if verify
        # A missing digest cannot be verified, and trusting it silently is the
        # failure this option exists to prevent. The caller must opt out explicitly.
        isempty(entry.checksum) && throw(ArgumentError(
            "Product $(key) at $(location) has no recorded checksum; pass " *
            "verify = false to trust it explicitly."))
        recorded = entry.checksum
        actual = compute_lakehouse_checksum(location)
        actual == recorded || throw(ArgumentError(
            "Checksum mismatch for product $(key) at $(location): catalog records " *
            "$(recorded), artefact digest is $(actual). The stored data changed " *
            "outside the repository; re-ingest the source or re-register the product."))
    end

    payload = entry.format === :geoparquet ?
        read_data(location; backend = :geoparquet) : read_data(location)
    return BathyProduct(_meta_from_entry(entry), payload)
end

"""
    remove_product!(repo, key; delete_files = false) -> Bool

Unregister `key`, optionally deleting its stored artefact. Returns whether an
entry was removed.
"""
function remove_product!(repo::BathyRepository, key::Symbol; delete_files::Bool = false)
    uuid = get(repo.catalog.key_index, key, nothing)
    uuid === nothing && return false
    entry = get_dataset(repo.catalog, uuid)
    # Same resolution load_product uses; the raw field may be relative.
    location = dataset_location(entry)
    removed = unregister_dataset!(repo.catalog, uuid)
    if removed && delete_files && !isempty(location) && ispath(location)
        rm(location; force = true, recursive = true)
    end
    save_repository!(repo)
    return removed
end

# ==============================================================================
# Querying
# ==============================================================================

"""
    list_products(repo; key = nothing, tier = nothing, region = nothing,
                  kind = nothing, source = nothing) -> Vector{DatasetEntry}

Registered products matching the filters, sorted by priority (descending) and
then name. `region` keeps entries whose spatial bounds overlap it.
"""
function list_products(
    repo::BathyRepository;
    key::Union{Nothing, Symbol} = nothing,
    tier = nothing,
    region::Union{Nothing, BathyRegion} = nothing,
    kind::Union{Nothing, Symbol} = nothing,
    source::Union{Nothing, Symbol} = nothing,
)
    entries = find_datasets(
        repo.catalog;
        key = key,
        tier = tier === nothing ? nothing : resolve_tier(tier),
        # find_datasets assumes ordered bounds; a caller's reversed window would
        # otherwise match the wrong entries.
        spatial_bounds = region === nothing ? nothing : normalize_region(region),
    )
    kind === nothing || filter!(e -> get(e.attributes, "kind", "") == string(kind), entries)
    source === nothing || filter!(e -> get(e.attributes, "source", "") == string(source), entries)
    return entries
end

"""
    repository_table(repo) -> DataFrame

One row per registered product with key, source, kind, tier, bounds, format,
checksum, and artefact size in bytes.
"""
function repository_table(repo::BathyRepository)
    rows = NamedTuple[]
    for entry in sort!(collect(values(repo.catalog.entries)); by = e -> string(e.key))
        push!(rows, (
            key = string(entry.key),
            source = String(get(entry.attributes, "source", "")),
            kind = String(get(entry.attributes, "kind", "")),
            tier = string(entry.tier),
            lon_min = entry.spatial_bounds[1],
            lon_max = entry.spatial_bounds[2],
            lat_min = entry.spatial_bounds[3],
            lat_max = entry.spatial_bounds[4],
            format = string(entry.format),
            bytes = _path_bytes(dataset_location(entry)),
            checksum = entry.checksum,
            priority = entry.priority,
            active = entry.active,
            location = dataset_location(entry),
        ))
    end
    return DataFrame(rows)
end

"""
    repository_summary(repo) -> NamedTuple

Counts of registered products by tier and kind, the total artefact size, and
the repository root.
"""
function repository_summary(repo::BathyRepository)
    entries = collect(values(repo.catalog.entries))
    by_tier = Dict(string(t) => count(e -> e.tier === t, entries) for t in LAKEHOUSE_TIERS)
    by_kind = Dict{String, Int}()
    for entry in entries
        kind = String(get(entry.attributes, "kind", "unknown"))
        by_kind[kind] = get(by_kind, kind, 0) + 1
    end
    total_bytes = sum(_path_bytes(dataset_location(e)) for e in entries; init = 0)
    return (
        root = repo.root,
        n_products = length(entries),
        n_active = count(e -> e.active, entries),
        by_tier = by_tier,
        by_kind = by_kind,
        total_bytes = total_bytes,
    )
end

"""
    describe_repository(repo; io = stdout) -> Nothing

Print the registered products and the storage summary in a human-readable form.
"""
function describe_repository(repo::BathyRepository; io::IO = stdout)
    summary = repository_summary(repo)
    println(io, "TethysBathy repository at ", summary.root)
    println(io, "  products : ", summary.n_products, " (", summary.n_active, " active)")
    println(io, "  tiers    : ", summary.by_tier)
    println(io, "  kinds    : ", summary.by_kind)
    println(io, "  size     : ", round(summary.total_bytes / 1e6; digits = 2), " MB")
    table = repository_table(repo)
    nrow(table) == 0 && return nothing
    for row in eachrow(table)
        println(io, "  - ", rpad(row.key, 28), rpad(row.source, 16),
                rpad(row.tier, 12), rpad(row.kind, 12), row.bytes, " B")
    end
    return nothing
end
