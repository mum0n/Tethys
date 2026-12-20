"""
    pipeline.jl

End-to-end assimilation: resolve sources, ingest and standardize them,
harmonize onto one grid and datum, merge, run quality control, and register the
resulting product in the repository.
"""

# ==============================================================================
# Source resolution
# ==============================================================================

"""
    resolve_assimilation_sources(config; paths = Dict{Symbol, String}()) -> Vector{Symbol}

The source keys an assimilation run will use.

An explicit `config.sources` is honoured verbatim (after alias normalization).
Otherwise the Tethys-backed sources (`:etopo` and the NW Atlantic soundings
behind `:nwa`) are selected, together with any local source for which a
`paths` entry was supplied. Keys are ordered by descending priority so earlier
layers win ties. Sources that would duplicate the same underlying product --
`:chs` alongside `:nwa` -- are only included when requested explicitly.
"""
function resolve_assimilation_sources(
    config::AssimilationConfig;
    paths = Dict{Symbol, String}(),
)
    if !isempty(config.sources)
        return [_source_key(s) for s in config.sources]
    end
    keys = Symbol[:etopo, :nwa]
    for key in bathy_source_keys()
        BATHY_SOURCES[key].kind === :coastline && continue
        key in keys && continue
        # :chs is the same underlying product as :nwa; adding both would
        # double-count identical soundings.
        key === :chs && :nwa in keys && continue
        haskey(paths, key) && push!(keys, key)
    end
    sort!(keys; by = k -> (-source_priority(k; overrides = config.priority), string(k)))
    return keys
end

# ==============================================================================
# Bathymetry
# ==============================================================================

"""
    assimilate_bathymetry(repo; config, paths = Dict{Symbol, String}(),
                          verbose = true) -> BathyProduct

Assimilate every resolved source into one bathymetric product.

Steps:

1. Validate the configuration.
2. Resolve source keys (see `resolve_assimilation_sources`).
3. Ingest and standardize each source, reusing stored products unless
   `config.force`.
4. Regrid each source onto the target grid and apply its vertical datum
   offset. A source that does not overlap the region is an error.
5. Reject a merge across datums that have no configured offset.
6. Blend the layers with `config.blend`.
7. Despike, bound, and fill the merged field with `qa_bathymetry`.
8. Optionally smooth with `Tethys.smooth_bathymetry`.
9. Store the product at `config.tier` under `config.key` and return it.

The stored dataset carries the source list, per-source contribution counts,
datum offsets, blend method, quality-control report, and creation time in its
attributes.
"""
function assimilate_bathymetry(
    repo::BathyRepository;
    config::AssimilationConfig,
    paths = Dict{Symbol, String}(),
    verbose::Bool = true,
)
    validate_assimilation_config(config)
    region = normalize_region(config.region)
    source_keys = resolve_assimilation_sources(config; paths = paths)
    isempty(source_keys) && throw(ArgumentError(
        "No sources resolved for assimilation. Register a source or name one in " *
        "config.sources."))

    layers = BathyLayer[]
    datums = String[]
    skipped = Symbol[]
    requested = Set(_source_key(s) for s in config.sources)
    for key in source_keys
        src = bathy_source(key)
        src.kind === :coastline && continue
        standardized = try
            standardize_product!(
                repo, key;
                force = config.force,
                varname = config.varname,
                region = region,
                path = get(paths, key, nothing),
                verbose = verbose,
            )
        catch err
            # A local source with no archive is unavailable, not fatal: the
            # default source set includes such keys only when a path exists,
            # but an explicitly requested source must still fail loudly.
            key in requested && rethrow(err)
            push!(skipped, key)
            # Warn regardless of `verbose`: a skipped source silently changes the
            # product, and a corrupt archive must not look like an unavailable one.
            @warn "TethysBathy: skipping $(key): $(sprint(showerror, err))"
            continue
        end
        # Prefer the datum recorded on the standardized product: the registry's
        # static value can be stale for a product seeded with an explicit datum.
        layer_datum = let d = get(standardized.data.attrs, "vertical_datum", nothing)
            isnothing(d) ? src.vertical_datum : String(d)
        end
        harmonized = harmonize_elevation(
            standardized.data, config; datum = layer_datum)
        if harmonized.coverage == 0.0
            if key in requested
                throw(ArgumentError(
                    "Source $(key) covers none of the target region $(region). " *
                    "Remove it from config.sources or widen the region."))
            end
            push!(skipped, key)
            @warn "TethysBathy: source $(key) covers none of $(region); skipping it."
            continue
        end
        priority = source_priority(key; overrides = config.priority)
        weight = get(config.weights, key, 1.0)
        push!(layers, BathyLayer(key, harmonized.elevation, priority, weight,
                                 layer_datum))
        push!(datums, layer_datum)
        verbose && println("TethysBathy: harmonized $(key) " *
                           "($(round(100 * harmonized.coverage; digits = 1))% coverage, " *
                           "datum $(src.vertical_datum), offset $(harmonized.offset) m)")
    end
    isempty(layers) && throw(ArgumentError(
        "No source produced a layer for region $(region). Skipped: $(skipped). " *
        "Provide a local archive or widen the region."))

    conflicts = datum_conflicts(datums, config)
    isempty(conflicts) || throw(ArgumentError(
        "Sources are on datums $(sort!(unique(datums))) but no offset is " *
        "configured for $(conflicts). Set config.datum_offsets, or assimilate one " *
        "datum at a time -- mixing reference surfaces silently would bias every " *
        "depth in the product."))

    merged = merge_layers(layers; blend = config.blend)
    regional = any(layer -> !(layer.key in GLOBAL_RELIEF_SOURCES), layers)
    regional || @warn "TethysBathy: no regional or measured source covers " *
                       "$(region); the assimilated product relies on global " *
                       "relief models only."
    qa = qa_bathymetry(
        merged.elevation;
        min_depth = config.min_depth,
        max_depth = config.max_depth,
        despike_threshold = config.despike_threshold,
        fill_missing = config.fill_missing,
    )

    elevation = qa.elevation
    # A product with no finite cell is not a product; storing it would make a
    # later `resolve_bathymetry` return an all-NaN field as if it were covered.
    any(isfinite, elevation) || throw(ArgumentError(
        "Quality control left no finite elevation cells for region $(region); " *
        "check the source coverage, depth bounds and datum offsets."))
    if config.smooth_passes > 0
        if any(!isfinite, elevation)
            # Tethys's smoother adds NaN neighbours into its weighted sum, so
            # every pass would grow the gaps instead of smoothing the field.
            @warn "Smoothing skipped: the field has missing cells and the smoother " *
                  "propagates NaN. Set fill_missing = true or smooth_passes = 0."
        else
            elevation = smooth_bathymetry(
                elevation;
                passes = config.smooth_passes,
                alpha = config.smooth_alpha,
                h_min = config.min_depth,
                h_max = isfinite(config.max_depth) ? config.max_depth : 0.0,
            )
        end
    end

    lon, lat = target_axes(config)
    used_keys = [layer.key for layer in layers]
    unique_datums = sort!(unique(datums))
    resolved_datum = length(unique_datums) == 1 ? unique_datums[1] :
                     "harmonized:" * join(unique_datums, ",")
    applied_offsets = Dict(d => datum_offset(config, d) for d in unique_datums)
    attrs = Dict{String, Any}(
        "title" => "Assimilated bathymetry $(config.key)",
        # Only the layers that actually contributed; skipped sources are not part
        # of the product's provenance.
        "assimilation_sources" => join(string.(used_keys), ","),
        "blend" => string(config.blend),
        "resolution_deg" => config.resolution_deg,
        "datum_offsets" => JSON.json(Dict(string(k) => v
                                          for (k, v) in config.datum_offsets)),
        "datum_offsets_applied" => JSON.json(applied_offsets),
        "source_contributions" => JSON.json(Dict(string(k) => v
                                                 for (k, v) in merged.counts)),
        "quality_control" => JSON.json(Dict(string(k) => v
                                            for (k, v) in pairs(qa.report))),
        "vertical_datum" => resolved_datum,
        "regional_sources_included" => regional,
        "created" => string(Dates.now()),
    )
    data = elevation_dataset(elevation, lon, lat;
                             varname = config.varname, attrs = attrs)
    if any(>(0), merged.source_index)
        # Cell-level provenance: which layer determined each cell.
        data.variables["source_index"] = TethysArray(
            Int32.(merged.source_index), (data.dims[:lon], data.dims[:lat]), data.crs,
            Dict{String, Any}(
                "long_name" => "Contributing layer index (1-based; 0 = uncovered)",
                "layer_keys" => join(string.(merged.keys), ","),
            ),
        )
    end
    if !isempty(config.terrain_variables)
        add_terrain!(data; variables = config.terrain_variables,
                     window = config.terrain_window)
    end
    meta = BathyProductMeta(
        key = config.key,
        source = :assimilated,
        kind = :gridded,
        tier = resolve_tier(config.tier),
        variables = dataset_variables(data),
        region = region,
        resolution_deg = config.resolution_deg,
        vertical_datum = resolved_datum,
        derived_from = used_keys,
        provider = "TethysBathy.jl",
        license = "Composite; see contributing sources",
        attrs = Dict{String, Any}(
            "notes" => "Assimilated from $(join(string.(used_keys), ", ")).",
            "blend" => string(config.blend),
        ),
    )
    product = store_product!(repo, BathyProduct(meta, data);
                             overwrite = true, priority = 1000)
    verbose && println("TethysBathy: stored assimilated product " *
                       "$(product.meta.key) at $(product.meta.location)")
    return product
end

"""
    assimilate_region(repo; region, resolution_deg = 1.0 / 60.0, kwargs...) -> BathyProduct

Convenience wrapper that builds an `AssimilationConfig` from keywords and runs
`assimilate_bathymetry`.
"""
function assimilate_region(
    repo::BathyRepository;
    region::BathyRegion,
    resolution_deg::Real = 1.0 / 60.0,
    kwargs...,
)
    config_kwargs = Dict{Symbol, Any}(kwargs)
    paths = pop!(config_kwargs, :paths, Dict{Symbol, String}())
    config_kwargs[:region] = region
    config_kwargs[:resolution_deg] = resolution_deg
    config = assimilation_config(; config_kwargs...)
    return assimilate_bathymetry(repo; config = config, paths = paths)
end

# ==============================================================================
# Coastline
# ==============================================================================

"""
    assimilate_coastline(repo; region, sources = [:natural_earth],
                         resolution = "10m", key = :coastline,
                         tier = :derived, simplify_tolerance = 0.0,
                         force = false, verbose = true) -> BathyProduct

Assimilate shoreline rings from one or more coastline sources.

Each source is ingested and standardized, rings are deduplicated in source
order, filtered to the region, and optionally simplified. The merged ring
table is stored under `key` and returned.
"""
function assimilate_coastline(
    repo::BathyRepository;
    region::BathyRegion,
    sources::AbstractVector = [:natural_earth],
    resolution::AbstractString = "10m",
    key::Symbol = :coastline,
    tier = :derived,
    simplify_tolerance::Real = 0.0,
    force::Bool = false,
    verbose::Bool = true,
)
    region_n = normalize_region(region)
    isempty(sources) && throw(ArgumentError("At least one coastline source is required."))
    collections = Vector{Vector{NamedTuple}}()
    source_keys = Symbol[]
    for source in sources
        src = bathy_source(source)
        src.kind === :coastline || throw(ArgumentError(
            "Source $(src.key) is a $(src.kind) source, not a coastline."))
        standardized = standardize_product!(
            repo, src.key;
            force = force, region = region_n, resolution = resolution,
            verbose = verbose,
        )
        push!(collections, coastline_rings(standardized.data))
        push!(source_keys, src.key)
    end

    rings = merge_rings(collections...)
    rings = filter_rings_by_region(rings, region_n)
    isempty(rings) && throw(ArgumentError(
        "No coastline rings intersect region $(region_n) for sources $(source_keys)."))
    if simplify_tolerance > 0.0
        rings = simplify_rings(rings; tolerance = simplify_tolerance)
    end

    data = coastline_dataset(
        rings;
        attrs = Dict{String, Any}(
            "sources" => join(string.(source_keys), ","),
            "n_rings" => length(rings),
            "region" => join(region_n, ","),
            "created" => string(Dates.now()),
        ),
    )
    meta = BathyProductMeta(
        key = key, source = :assimilated, kind = :coastline,
        tier = resolve_tier(tier), variables = ["name", "code", "geometry"],
        region = region_n, vertical_datum = "not applicable",
        derived_from = source_keys, provider = "TethysBathy.jl",
        license = "Composite; see contributing sources",
        attrs = Dict{String, Any}("notes" => "Assimilated coastline rings."),
    )
    product = store_product!(repo, BathyProduct(meta, data);
                             overwrite = true, priority = 1000)
    verbose && println("TethysBathy: stored coastline product $(key) " *
                       "($(length(rings)) rings) at $(product.meta.location)")
    return product
end

"""
    coastline_bundle(repo; region, sources = [:natural_earth],
                     resolution = "10m", simplify_tolerance = 0.0) -> Vector{NamedTuple}

Return the assimilated rings without storing a product.
"""
function coastline_bundle(
    repo::BathyRepository;
    region::BathyRegion,
    sources::AbstractVector = [:natural_earth],
    resolution::AbstractString = "10m",
    simplify_tolerance::Real = 0.0,
)
    collections = Vector{Vector{NamedTuple}}()
    for source in sources
        src = bathy_source(source)
        src.kind === :coastline || throw(ArgumentError(
            "Source $(src.key) is a $(src.kind) source, not a coastline."))
        standardized = standardize_product!(repo, src.key;
                                            region = normalize_region(region),
                                            resolution = resolution)
        push!(collections, coastline_rings(standardized.data))
    end
    rings = filter_rings_by_region(merge_rings(collections...), normalize_region(region))
    return simplify_tolerance > 0.0 ?
        simplify_rings(rings; tolerance = simplify_tolerance) : rings
end
