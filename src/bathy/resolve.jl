"""
    resolve.jl

Consumer-facing resolution: the entry points sister projects call when they
need bathymetry or a coastline. A request is answered from the repository when
a stored product covers it, and otherwise acquired through the registered
source drivers (which delegate to Tethys) and stored for the next request.

Resolution is coverage-aware. Inside a regional high-resolution survey the
regional product is preferred; outside it, ETOPO 2022 global relief is used
with an explicit message, and a regional source that fails to acquire falls
back to ETOPO only with a warning that names both.
"""

# ==============================================================================
# Repository search
# ==============================================================================

"""
    tier_rank(tier) -> Int

Ordering weight of a lakehouse tier: derived (3) over processed (2) over raw
(1). Used when several stored products could answer the same request.
"""
tier_rank(tier::Symbol) = tier === :derived ? 3 : tier === :processed ? 2 :
                          tier === :raw ? 1 : 0

"""
    _entry_resolution(entry) -> Float64

Nominal resolution in degrees recorded for a catalog entry, or `Inf` when the
entry does not declare one (an unknown resolution never wins a comparison).
"""
function _entry_resolution(entry)
    value = get(entry.attributes, "resolution_deg", nothing)
    return value === nothing ? Inf : Float64(value)
end

"""
    _entry_from_source(entry, source) -> Bool

Whether a catalog entry is `source` itself or a derived product that lists it
in its lineage.
"""
function _entry_from_source(entry, source)
    entry_source = String(get(entry.attributes, "source", ""))
    lineage = String[string(s) for s in entry.derived_from]
    return entry_source == string(source) || string(source) in lineage
end

"""
    _best_covering_entry(repo, region; kind = :gridded,
                         resolution_deg = nothing, source = nothing) -> Union{DatasetEntry, Nothing}

Best stored product whose bounds contain `region`, ordered by tier (derived
first), priority, and then finest declared resolution. A product whose
declared resolution is coarser than `resolution_deg` is skipped, and when
`source` is given only products from that source -- or derived products listing
it in their lineage -- are eligible. Returns `nothing` when nothing covers the
request.
"""
function _best_covering_entry(
    repo::BathyRepository,
    region::BathyRegion;
    kind::Symbol = :gridded,
    resolution_deg::Union{Nothing, Float64} = nothing,
    source = nothing,
)
    candidates = DatasetEntry[]
    for entry in list_products(repo; region = region, kind = kind)
        entry.active || continue
        region_contains_region(entry.spatial_bounds, region) || continue
        source !== nothing && !_entry_from_source(entry, source) && continue
        if resolution_deg !== nothing
            res = _entry_resolution(entry)
            # No hidden slack: a product coarser than the request is skipped.
            res <= Float64(resolution_deg) * (1.0 + 1e-9) || continue
        end
        push!(candidates, entry)
    end
    isempty(candidates) && return nothing
    sort!(candidates; by = e -> (-tier_rank(e.tier), -e.priority, _entry_resolution(e)))
    return first(candidates)
end

# ==============================================================================
# Coverage policy
# ==============================================================================

"""
    NATIVE_NWA_RESOLUTION_DEG

Native spacing of the CHS 15-arc-second soundings, in degrees (1/240).
Requests for the NW Atlantic product are gridded at this resolution.
"""
const NATIVE_NWA_RESOLUTION_DEG = 15.0 / 3600.0

"""
    COVERAGE_ALIASES

Sources that share another source's declared coverage.
"""
const COVERAGE_ALIASES = Dict{Symbol, Symbol}(:chs => :nwa)

"""
    GLOBAL_RELIEF_SOURCES

Sources that are seamless global models rather than regional or measured
surveys. Used to warn when an assimilated product contains nothing else.
"""
const GLOBAL_RELIEF_SOURCES = (:etopo, :gebco)

"""
    high_resolution_coverage(region) -> Union{Symbol, Nothing}

The regional high-resolution source whose declared coverage contains
`region`, or `nothing` when only global relief is available. Coverage is read
from `TethysClimateData.BATHYMETRY_COVERAGE`, the same table
`TethysClimateData.preferred_bathymetry_source` uses, so the two cannot disagree.
"""
function high_resolution_coverage(region::BathyRegion)
    region = normalize_region(region)
    for key in sort!(collect(keys(TethysClimateData.BATHYMETRY_COVERAGE)); by = string)
        cov = TethysClimateData.BATHYMETRY_COVERAGE[key]
        inside = region[1] >= cov.lon_range[1] && region[2] <= cov.lon_range[2] &&
                 region[3] >= cov.lat_range[1] && region[4] <= cov.lat_range[2]
        inside && return key
    end
    return nothing
end

"""
    source_covers(source, region) -> Bool

Whether `source` declares soundings over `region`. Sources with no declared
coverage (global relief models) are treated as covering everywhere.
"""
function source_covers(source, region::BathyRegion)
    key = _source_key(source)
    coverage_key = get(COVERAGE_ALIASES, key, key)
    haskey(TethysClimateData.BATHYMETRY_COVERAGE, coverage_key) || return true
    return high_resolution_coverage(region) == coverage_key
end

"""
    is_high_resolution_source(source) -> Bool

Whether a source is a regional survey with declared finite coverage.
"""
is_high_resolution_source(source) =
    haskey(TethysClimateData.BATHYMETRY_COVERAGE, get(COVERAGE_ALIASES, _source_key(source),
                                           _source_key(source)))

"""
    _acquisition_kwargs(source, kwargs) -> NamedTuple

Keyword arguments for acquiring `source`: the NW Atlantic soundings are kept
at their native 15-arc-second spacing unless the caller overrides it.
"""
function _acquisition_kwargs(source, kwargs)
    key = _source_key(source)
    if key in (:nwa, :chs) && !haskey(kwargs, :resolution_deg)
        return (; kwargs..., resolution_deg = NATIVE_NWA_RESOLUTION_DEG)
    end
    return kwargs
end

# ==============================================================================
# Bathymetry
# ==============================================================================

"""
    _acquire_standardized!(repo, source, region; force = false,
                           verbose = true, kwargs...) -> BathyProduct

Ingest a source at the raw tier and return its standardized product.
"""
function _acquire_standardized!(
    repo::BathyRepository,
    source::Symbol,
    region::BathyRegion;
    force::Bool = false,
    verbose::Bool = true,
    required_region::BathyRegion = region,
    kwargs...,
)
    ingest_source!(
        repo, source;
        region = region,
        force = force,
        verbose = verbose,
        _acquisition_kwargs(source, kwargs)...,
    )
    product = standardize_product!(
        repo, source; region = region, force = force, verbose = verbose)
    # A stored product is keyed by source, not by region. Reusing one that covers
    # a different window would answer this request with the wrong data.
    region_contains_region(product.meta.region, required_region) || throw(ArgumentError(
        "Stored product $(product.meta.key) covers $(product.meta.region), not the " *
        "requested $(required_region). Remove it with remove_product! or use a " *
        "repository keyed for this region."))
    return product
end

"""
    resolve_bathymetry(; region, source = nothing, repo = BathyRepository(),
                       resolution_deg = nothing, paths = Dict{Symbol, String}(),
                       force = false, verbose = true, kwargs...) -> TethysDataset

Bathymetry for a region, repository first.

When the repository already holds a gridded product covering `region` -- and,
if `resolution_deg` is given, at least as fine as requested -- the best such
product is loaded and sliced to the region. Otherwise the source is resolved
with `TethysClimateData.preferred_bathymetry_source`, ingested and standardized into the
repository, and the fresh product is sliced and returned. `source` may name a
provider (`:etopo`, `"scotian_shelf"`, ...) or be `nothing` for coverage-based
selection; `paths` maps local-archive sources to files.

Coverage is explicit. Outside every regional survey, a message states that
ETOPO 2022 global relief is being used. If a regional source is requested
outside its soundings, or fails to acquire, the fallback to ETOPO is announced
with a warning rather than performed silently. The returned dataset keeps
`:lon`/`:lat` coordinates and the product's `elevation` variable, so callers
can read it with `TethysClimateData.bathymetry_arrays`.
"""
function resolve_bathymetry(
    ;
    region::BathyRegion,
    source = nothing,
    repo::BathyRepository = BathyRepository(),
    resolution_deg::Union{Nothing, Real} = nothing,
    paths = Dict{Symbol, String}(),
    force::Bool = false,
    verbose::Bool = true,
    kwargs...,
)
    region_n = normalize_region(region)
    requested = source === nothing ? nothing : _source_key(source)
    regional = high_resolution_coverage(region_n)

    if requested !== nothing && !source_covers(requested, region_n)
        @warn "TethysBathy: $(requested) has no soundings covering $(region_n); " *
              "falling back to ETOPO 2022 global relief."
        requested = :etopo
    elseif requested === nothing && regional === nothing
        @warn "TethysBathy: no regional high-resolution bathymetry covers " *
              "$(region_n); using ETOPO 2022 global relief."
    end

    if !force
        entry = _best_covering_entry(
            repo, region_n;
            kind = :gridded,
            resolution_deg = resolution_deg === nothing ? nothing : Float64(resolution_deg),
            source = requested,
        )
        if entry !== nothing
            use_entry = true
            if requested === nothing && regional !== nothing &&
               !_entry_from_source(entry, regional)
                # A global product is stored but a regional survey covers the
                # request: try to upgrade, and keep the stored product only if
                # the regional source cannot be acquired.
                try
                    product = _acquire_standardized!(
                        repo, regional, region_n; force = false, verbose = verbose)
                    return _slice_to_region(product.data, region_n)
                catch err
                    @warn "TethysBathy: high-resolution source $(regional) could not " *
                          "be acquired for $(region_n); using stored product " *
                          "$(entry.key) instead." exception = err
                    use_entry = true
                end
            end
            if use_entry
                product = load_product(repo, entry.key)
                product.data.attrs["resolved_from"] = string(entry.key)
                if !haskey(product.data.attrs, "source")
                    product.data.attrs["source"] =
                        String(get(entry.attributes, "source", string(entry.key)))
                end
                product.data.attrs["high_resolution_available"] = regional !== nothing
                verbose && println("TethysBathy: resolved bathymetry $(entry.key) from " *
                                   "the repository ($(entry.tier))")
                return _slice_to_region(product.data, region_n)
            end
        end
    end

    resolved = requested === nothing ?
        preferred_bathymetry_source(
            ; source = nothing, lon_range = (region_n[1], region_n[2]),
            lat_range = (region_n[3], region_n[4])) :
        requested

    # A cached global :etopo product keyed by source may cover a smaller window
    # from an earlier run. Expand to the union of both windows and re-acquire so
    # callers requesting a wider domain succeed without shrinking the cache for
    # existing consumers.
    function _acquire_etopo_covering!(r::BathyRepository, reg::BathyRegion;
                                      force_flag::Bool, verbose_flag::Bool)
        t_reg = reg
        eff_force = force_flag
        if !force_flag
            std_key = standard_key(:etopo)
            existing_key = has_product(r, std_key) ? std_key :
                           (has_product(r, :etopo) ? :etopo : nothing)
            if existing_key !== nothing
                existing_bounds = product_entry(r, existing_key).spatial_bounds
                if !region_contains_region(existing_bounds, reg)
                    t_reg = region_union(existing_bounds, reg)
                    eff_force = true
                    verbose_flag && @info(
                        "TethysBathy: expanding cached :etopo from " *
                        "$(existing_bounds) to $(t_reg) to cover $(reg)."
                    )
                end
            end
        end
        # Pad the ERDDAP fetch window slightly so 15-arc-second pixel-center
        # snapping (~0.0021 deg) never returns a box narrower than `reg`.
        pad = 0.01
        fetch_reg = (
            max(-180.0, t_reg[1] - pad),
            min(180.0, t_reg[2] + pad),
            max(-90.0, t_reg[3] - pad),
            min(90.0, t_reg[4] + pad),
        )
        return _acquire_standardized!(
            r, :etopo, fetch_reg; force = eff_force, verbose = verbose_flag,
            required_region = t_reg)
    end

    product = try
        if resolved === :etopo
            _acquire_etopo_covering!(repo, region_n;
                                     force_flag = force, verbose_flag = verbose)
        else
            _acquire_standardized!(
                repo, resolved, region_n;
                force = force, verbose = verbose,
                path = get(paths, resolved, nothing),
                kwargs...,
            )
        end
    catch err
        if resolved !== :etopo
            @warn "TethysBathy: $(resolved) could not be acquired for $(region_n); " *
                  "falling back to ETOPO 2022 global relief." exception = err
            product = _acquire_etopo_covering!(repo, region_n;
                                               force_flag = false,
                                               verbose_flag = verbose)
        else
            rethrow(err)
        end
    end
    return _slice_to_region(product.data, region_n)
end

"""
    resolve_bathymetry_field(; kwargs...) -> NamedTuple

`resolve_bathymetry` in the array form Tethys consumers use:
`(elevation, lon, lat, source, dataset)`, with `(lon, lat)` ordering
guaranteed by `TethysClimateData.bathymetry_arrays`.
"""
function resolve_bathymetry_field(; region::BathyRegion, source = nothing,
                                  repo::BathyRepository = BathyRepository(),
                                  varname::AbstractString = "elevation",
                                  kwargs...)
    ds = resolve_bathymetry(; region = region, source = source, repo = repo,
                            kwargs...)
    arrays = bathymetry_arrays(ds; varname = varname)
    resolved = get(ds.attrs, "source",
                   get(ds.attrs, "resolved_from",
                       source === nothing ? "repository" : string(source)))
    return (elevation = arrays.elevation, lon = arrays.lon, lat = arrays.lat,
            source = Symbol(resolved), dataset = ds)
end

"""
    _slice_to_region(ds, region) -> TethysDataset

Slice a dataset to a geographic window when its axes extend beyond it; return
it unchanged when the window already contains the whole product.
"""
function _slice_to_region(ds::TethysDataset, region::BathyRegion)
    product_region = region_from_dataset(ds)
    region_contains_region(region, product_region) && return ds
    # Check containment against the full product before slicing, because
    # `slice_dataset` snaps bounds inward to pixel centres inside `region`.
    tol = 1e-9
    covers = product_region[1] <= region[1] + tol &&
             product_region[2] >= region[2] - tol &&
             product_region[3] <= region[3] + tol &&
             product_region[4] >= region[4] - tol
    covers || throw(ArgumentError(
        "The bathymetry product spans $(product_region), which does not cover the " *
        "requested $(region); acquire or assimilate a product for this region."))
    return slice_dataset(ds; lon = (region[1], region[2]),
                         lat = (region[3], region[4]))
end

# ==============================================================================
# Coastline
# ==============================================================================

"""
    resolve_coastline(; region = nothing, repo = BathyRepository(),
                      sources = [:natural_earth], resolution = "10m",
                      fallback = nothing, force = false,
                      verbose = true) -> Vector{NamedTuple}

Coastline rings for a region, repository first.

A stored coastline product is loaded when one exists (the one with the
highest tier and priority, filtered to `region` when given). Otherwise the
coastline is assimilated from `sources` -- which requires `region` -- stored,
and returned.

`fallback` decides what happens when acquisition fails: `nothing` rethrows,
`:bundled` returns `TethysClimateData.SCOTIAN_SHELF_COASTLINE`, and a ring collection is
returned as is. A fallback is an explicit caller decision, never an implicit
substitution.
"""
function resolve_coastline(
    ;
    region::Union{Nothing, BathyRegion} = nothing,
    repo::BathyRepository = BathyRepository(),
    sources::AbstractVector = [:natural_earth],
    resolution::AbstractString = "10m",
    fallback = nothing,
    force::Bool = false,
    verbose::Bool = true,
)
    region_n = region === nothing ? nothing : normalize_region(region)

    if !force
        entries = list_products(repo; kind = :coastline)
        filter!(e -> e.active, entries)
        if region_n !== nothing
            # Containment, not intersection: a product that only overlaps the
            # request would return an incomplete coastline after ring filtering,
            # with no indication that part of the region has no shoreline.
            filter!(e -> region_contains_region(e.spatial_bounds, region_n), entries)
        end
        if !isempty(sources)
            # A stored product from a source the caller did not ask for is not an
            # answer to this request.
            filter!(e -> any(s -> _entry_from_source(e, s), sources), entries)
        end
        if !isempty(entries)
            sort!(entries; by = e -> (-tier_rank(e.tier), -e.priority))
            product = load_product(repo, first(entries).key)
            rings = coastline_rings(product.data)
            verbose && println("TethysBathy: resolved coastline $(first(entries).key) " *
                               "from the repository ($(first(entries).tier))")
            return region_n === nothing ? rings : filter_rings_by_region(rings, region_n)
        end
    end

    if region_n === nothing
        # The explicit fallback is honoured here too, not only in the catch below.
        fallback === :bundled && return SCOTIAN_SHELF_COASTLINE
        fallback isa AbstractVector && return fallback
        throw(ArgumentError(
            "No stored coastline covers this request; pass region = (...) so one " *
            "can be acquired and stored."))
    end
    try
        product = assimilate_coastline(
            repo; region = region_n, sources = sources,
            resolution = resolution, force = force, verbose = verbose)
        return filter_rings_by_region(coastline_rings(product.data), region_n)
    catch err
        fallback === nothing && rethrow(err)
        if fallback === :bundled
            verbose && println("TethysBathy: coastline acquisition failed; using " *
                               "the bundled offline rings")
            return filter_rings_by_region(SCOTIAN_SHELF_COASTLINE, region_n)
        elseif fallback isa AbstractVector
            return fallback
        end
        rethrow(err)
    end
end

"""
    bundled_coastline(region = nothing) -> Vector{NamedTuple}

The offline Scotian Shelf rings shipped with Tethys, optionally filtered to a
window. This is the explicit last-resort fallback, not a default.
"""
bundled_coastline(region = nothing) =
    region === nothing ? SCOTIAN_SHELF_COASTLINE :
    filter_rings_by_region(SCOTIAN_SHELF_COASTLINE, normalize_region(region))
