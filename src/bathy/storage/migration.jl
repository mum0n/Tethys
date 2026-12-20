"""
    migration.jl

Consolidation of bathymetry and coastline artefacts that accumulated across
the Tethys* projects and the shared lakehouse into the single TethysBathy
repository, plus duplicate detection once they are registered.
"""

# ==============================================================================
# Discovery
# ==============================================================================

"""
    LEGACY_PRODUCT_PATTERN

Case-insensitive name pattern marking a file or store as bathymetry,
coastline, or shoreline data during discovery.
"""
const LEGACY_PRODUCT_PATTERN = Regex(
    "(?i)(bath|bathy|elev|topo|relief|depth|sound|multibeam|mbes|coast|shore|" *
    "landmask|gebco|etopo|chs)")

"""
    _classify_legacy_name(name) -> Symbol

Best-effort kind of a discovered artefact from its name: `:coastline`,
`:bathymetry`, or `:unknown`.
"""
function _classify_legacy_name(name::AbstractString)
    lowered = lowercase(name)
    if occursin(r"coast|shore|landmask|land_mask|polygon", lowered)
        return :coastline
    elseif occursin(r"bath|bathy|elev|topo|relief|depth|sound|multibeam|mbes|gebco|etopo|chs",
                    lowered)
        return :bathymetry
    end
    return :unknown
end

"""
    _is_product_artifact(path) -> Bool

Whether a filesystem entry is a storable product: a Zarr/NCZarr directory, or
a NetCDF, GeoParquet, or Arrow file.
"""
function _is_product_artifact(path::AbstractString)
    if isdir(path)
        return endswith(lowercase(path), ".zarr") || endswith(lowercase(path), ".nczarr")
    end
    return lowercase(splitext(path)[2]) in (".nc", ".parquet", ".arrow", ".feather")
end

"""
    discover_legacy_products(roots; max_depth = 6,
                             pattern = LEGACY_PRODUCT_PATTERN) -> Vector{NamedTuple}

Scan directories for bathymetry or coastline artefacts left behind by other
Tethys* projects.

Each result is `(path, name, kind, format, bytes)` with `kind` from
`_classify_legacy_name`. Zarr stores are not descended into. Hidden
directories, `catalog.toml`, and Julia package sources are skipped. An
inaccessible root is reported and skipped rather than aborting the scan.
"""
function discover_legacy_products(
    roots;
    max_depth::Int = 6,
    pattern::Regex = LEGACY_PRODUCT_PATTERN,
)
    found = NamedTuple[]
    # A bare String would be iterated as characters.
    roots isa AbstractString && (roots = (roots,))
    for root in roots
        root_str = String(root)
        if !isdir(root_str)
            @warn "discover_legacy_products: $(root_str) is not a directory; skipped."
            continue
        end
        _scan_products!(found, root_str, root_str, 0, max_depth, pattern)
    end
    unique!(found)
    return found
end

function _scan_products!(found, dir, root, depth, max_depth, pattern)
    depth > max_depth && return
    entries = try
        readdir(dir)
    catch
        return
    end
    for name in entries
        startswith(name, ".") && continue
        name in ("src", "test", "docs", "ext") && continue
        path = joinpath(dir, name)
        if isdir(path)
            if _is_product_artifact(path)
                occursin(pattern, name) && push!(found, _legacy_record(path))
            else
                _scan_products!(found, path, root, depth + 1, max_depth, pattern)
            end
        elseif isfile(path) && _is_product_artifact(path) && occursin(pattern, name)
            push!(found, _legacy_record(path))
        end
    end
    return nothing
end

function _legacy_record(path)
    name = basename(path)
    format = isdir(path) ? :zarr : Symbol(lstrip(splitext(name)[2], '.'))
    return (
        path = path,
        name = name,
        kind = _classify_legacy_name(name),
        format = format,
        bytes = _path_bytes(path),
    )
end

# ==============================================================================
# Migration
# ==============================================================================

"""
    _legacy_key(path) -> Symbol

Repository key for a migrated artefact: `legacy_` followed by a sanitized
file stem.
"""
function _legacy_key(path)
    stem = first(splitext(basename(path)))
    clean = strip(replace(lowercase(stem), r"[^a-z0-9]+" => "_"), '_')
    return Symbol("legacy_", isempty(clean) ? "product" : clean)
end

"""
    migrate_legacy_product!(repo, path; key = nothing, source = :legacy,
                            tier = :raw, priority = 0, dry_run = false,
                            verbose = true) -> BathyProduct

Copy one legacy artefact into the repository and register it.

The payload is read through Tethys' backend inference, so Zarr, NetCDF,
GeoParquet, and Arrow artefacts are accepted. Key, kind, and tier default from
the path: the name is classified by `_classify_legacy_name`, and the artefact
is registered at the raw tier so the original bytes remain the provenance
record. `vertical_datum`, `provider`, `license` and `attrs` default to
conservative legacy values and are passed through when an existing repository
entry is consolidated, so its metadata is not discarded. `dry_run` returns the
loaded product without storing or registering it.
"""
function migrate_legacy_product!(
    repo::BathyRepository,
    path::AbstractString;
    key::Union{Nothing, Symbol} = nothing,
    source::Symbol = :legacy,
    tier = :raw,
    priority::Int = 0,
    vertical_datum::AbstractString = "unknown",
    provider::AbstractString = "legacy migration",
    license::AbstractString = "unknown",
    attrs = Dict{String, Any}(),
    dry_run::Bool = false,
    verbose::Bool = true,
)
    ispath(path) || throw(ArgumentError("Legacy artefact does not exist: $(path)"))
    ds = load_dataset(path)
    kind = is_coastline_dataset(ds) ? :coastline :
           _classify_legacy_name(basename(path)) === :coastline ? :coastline : :gridded
    product_key = key === nothing ? _legacy_key(path) : Symbol(key)
    region = kind === :coastline ? coastline_region(ds) : region_from_dataset(ds)
    resolution = kind === :coastline ? nothing : dataset_resolution(ds)
    meta = BathyProductMeta(
        key = product_key, source = source, kind = kind,
        tier = resolve_tier(tier), variables = dataset_variables(ds),
        region = region, resolution_deg = resolution,
        vertical_datum = String(vertical_datum),
        provider = String(provider),
        license = String(license),
        attrs = merge(
            Dict{String, Any}(
                "migrated_from" => abspath(path),
                "notes" => "Consolidated from a legacy Tethys* artefact.",
            ),
            Dict{String, Any}(String(k) => v for (k, v) in attrs),
        ),
    )
    if dry_run || has_product(repo, product_key)
        if has_product(repo, product_key) && !dry_run
            @warn "TethysBathy: $(product_key) already registered; keeping the " *
                  "existing entry. The artefact at $(path) was not migrated."
            return load_product(repo, product_key)
        end
        return BathyProduct(meta, ds)
    end
    product = store_product!(repo, BathyProduct(meta, ds);
                             overwrite = false, priority = priority)
    verbose && println("TethysBathy: migrated $(path) -> $(product.meta.location)")
    return product
end

"""
    migrate_legacy_products!(repo, roots; dry_run = false, kwargs...) -> Vector{BathyProduct}

Discover legacy artefacts under `roots` and migrate each one.
"""
function migrate_legacy_products!(repo::BathyRepository, roots; dry_run::Bool = false,
                                  kwargs...)
    discovered = discover_legacy_products(roots)
    return [migrate_legacy_product!(repo, record.path; dry_run = dry_run, kwargs...)
            for record in discovered]
end

# ==============================================================================
# Duplicate consolidation
# ==============================================================================

"""
    consolidate_duplicates!(repo; delete_files = false, dry_run = false) -> NamedTuple

Collapse catalog entries that point at byte-identical artefacts.

Entries with the same non-empty SHA-256 are grouped; the group keeps the entry
with the highest `(priority, tier rank, updated)` and every other entry is
deactivated, optionally with its files deleted. Returns
`(n_scanned, n_duplicates, n_removed, reclaimed_bytes, kept)`.
"""
function consolidate_duplicates!(repo::BathyRepository;
                                 delete_files::Bool = false, dry_run::Bool = false)
    entries = collect(values(repo.catalog.entries))
    groups = Dict{String, Vector{DatasetEntry}}()
    for entry in entries
        entry.active || continue
        isempty(entry.checksum) && continue
        push!(get!(groups, entry.checksum, DatasetEntry[]), entry)
    end

    n_duplicates = 0
    n_removed = 0
    reclaimed = 0
    reclaimable = 0
    kept = Symbol[]
    for (checksum, group) in groups
        length(group) < 2 && continue
        # Prefer a winner whose artefact actually exists: deactivating the only
        # readable copy because a stale entry outranks it loses the data.
        sort!(group; by = e -> (!ispath(dataset_location(e)), -e.priority,
                                -tier_rank(e.tier), -Dates.value(e.updated)))
        winner = first(group)
        push!(kept, winner.key)
        for loser in group[2:end]
            n_duplicates += 1
            loser_loc = dataset_location(loser)
            bytes = _path_bytes(loser_loc)
            reclaimable += bytes
            dry_run && continue
            shared = any(e -> e.uuid != loser.uuid && e.active &&
                              normpath(dataset_location(e)) == normpath(loser_loc),
                         entries)
            if delete_files && !isempty(loser_loc) && ispath(loser_loc)
                if shared
                    @warn "Not deleting $(loser_loc): another active catalog entry uses it."
                else
                    rm(loser_loc; force = true, recursive = true)
                    reclaimed += bytes
                end
            end
            update_dataset!(repo.catalog, loser.uuid, :active => false)
            n_removed += 1
        end
    end
    dry_run || save_repository!(repo)
    return (
        n_scanned = length(entries),
        n_duplicates = n_duplicates,
        n_removed = n_removed,
        reclaimed_bytes = reclaimed,
        reclaimable_bytes = reclaimable,
        kept = kept,
    )
end

"""
    merge_repository!(destination, source; delete_files = false, dry_run = false) -> NamedTuple

Copy every active product of `source` into `destination`, skipping keys that
already exist, then optionally delete the source artefacts. Returns
`(n_copied, n_skipped, bytes)`.
"""
function merge_repository!(destination::BathyRepository, source::BathyRepository;
                           delete_files::Bool = false, dry_run::Bool = false)
    n_copied = 0
    n_skipped = 0
    bytes = 0
    for entry in values(source.catalog.entries)
        entry.active || continue
        if has_product(destination, entry.key)
            n_skipped += 1
            continue
        end
        location = dataset_location(entry)
        if !ispath(location)
            @warn "merge_repository!: $(entry.key) points to $(location), which does not " *
                  "exist; skipped."
            n_skipped += 1
            continue
        end
        source_key = Symbol(get(entry.attributes, "source", string(entry.key)))
        dry_run || migrate_legacy_product!(
            destination, location; key = entry.key, source = source_key,
            tier = entry.tier, priority = entry.priority,
            vertical_datum = String(get(entry.attributes, "vertical_datum", "unknown")),
            provider = entry.source, license = entry.license,
            attrs = entry.attributes, verbose = false,
        )
        n_copied += 1
        bytes += _path_bytes(location)
        if !dry_run && delete_files
            rm(location; force = true, recursive = true)
        end
    end
    return (n_copied = n_copied, n_skipped = n_skipped, bytes = bytes)
end
