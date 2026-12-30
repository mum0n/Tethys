"""
    harmonize.jl

Bring products from disparate sources onto a common grid, datum and variable
convention before they are merged.
"""

# ==============================================================================
# Target grid
# ==============================================================================

"""
    target_axes(config) -> (lon, lat)

Regular coordinate vectors of the assimilation target grid.
"""
target_axes(config::AssimilationConfig) =
    region_axes(normalize_region(config.region), config.resolution_deg)

"""
    target_dataset(lon, lat; crs = "EPSG:4326") -> TethysDataset

An empty dataset carrying only the target coordinates, suitable as the second
argument of `Tethys.regrid_dataset`.
"""
function target_dataset(lon::AbstractVector, lat::AbstractVector;
                        crs::AbstractString = "EPSG:4326")
    coord = CoordinateSystem(crs = String(crs))
    d_lon = Dimension(name = :lon, size = length(lon), coords = collect(lon),
                      units = "degrees_east", dim_type = DIM_SPATIAL)
    d_lat = Dimension(name = :lat, size = length(lat), coords = collect(lat),
                      units = "degrees_north", dim_type = DIM_SPATIAL)
    return TethysDataset(
        variables = Dict{String, TethysArray}(),
        coords = Dict{Symbol, TethysArray}(
            :lon => TethysArray(collect(lon); dims = [d_lon]),
            :lat => TethysArray(collect(lat); dims = [d_lat]),
        ),
        dims = Dict{Symbol, Dimension}(:lon => d_lon, :lat => d_lat),
        crs = coord,
    )
end

# ==============================================================================
# Datum harmonization
# ==============================================================================

"""
    datum_offset(config, datum) -> Float64

Offset in metres applied to a source on `datum`, from
`config.datum_offsets`. An unknown datum has offset zero, which is the identity
correction; whether that is acceptable is decided by
`datum_conflicts` and reported, not assumed here.
"""
datum_offset(config::AssimilationConfig, datum::AbstractString) =
    get(config.datum_offsets, String(datum), 0.0)

"""
    datum_conflicts(datums, config) -> Vector{String}

Datums that would be merged without an explicit offset. Empty when at most one
datum is present or every datum is configured.
"""
function datum_conflicts(datums, config::AssimilationConfig)
    unique_datums = sort!(unique(String.(collect(datums))))
    length(unique_datums) <= 1 && return String[]
    return [d for d in unique_datums if !haskey(config.datum_offsets, d)]
end

# ==============================================================================
# Grid harmonization
# ==============================================================================

"""
    harmonize_elevation(ds, config; datum = "unknown") -> NamedTuple

Regrid a gridded dataset onto the target grid and shift it onto the common
vertical reference.

Returns `(elevation, lon, lat, datum, offset, n_valid, coverage)`: the
`(lon, lat)`-ordered field, its axes, the declared datum and applied offset,
the number of finite cells inside the source's own extent, and their fraction
of the grid. A source with no overlap with the target grid yields
`coverage == 0`, which the pipeline treats as an error rather than a silent
empty layer.

Coverage is measured inside the source extent because regridding extrapolates
flat beyond it: without that restriction a source that touches none of the
target grid would still report full coverage from its edge values.
"""
function harmonize_elevation(
    ds::TethysDataset,
    config::AssimilationConfig;
    datum::AbstractString = "unknown",
    varname::AbstractString = "elevation",
)
    _, src_lon, src_lat = dataset_elevation(ds; varname = varname)
    src_lon_lo, src_lon_hi = extrema(Float64.(src_lon))
    src_lat_lo, src_lat_hi = extrema(Float64.(src_lat))
    lon, lat = target_axes(config)
    offset = datum_offset(config, datum)

    regridded = regrid_dataset_regular(ds; lon = lon, lat = lat,
                                       method = config.method)
    aligned, regrid_lon, regrid_lat = dataset_elevation(regridded;
                                                       varname = varname)
    regrid_lon == lon && regrid_lat == lat || throw(ArgumentError(
        "Regridded axes do not match the target grid: got ($(regrid_lon), " *
        "$(regrid_lat)) for target ($(lon), $(lat))."))

    aligned = aligned .+ offset
    inside_source = [(src_lon_lo <= x <= src_lon_hi && src_lat_lo <= y <= src_lat_hi)
                     for x in lon, y in lat]
    finite = isfinite.(aligned) .& inside_source
    n_valid = count(finite)
    coverage = n_valid / length(aligned)
    return (
        elevation = aligned,
        lon = lon,
        lat = lat,
        datum = String(datum),
        offset = offset,
        n_valid = n_valid,
        coverage = coverage,
    )
end

# ==============================================================================
# Standardization
# ==============================================================================

"""
    standard_key(source) -> Symbol

Repository key of the standardized form of a source: `<source>_standardized`.
"""
standard_key(source) = Symbol(_source_key(source), "_standardized")

"""
    standardize_product!(repo, source; force = false, varname = "elevation",
                         verbose = true) -> BathyProduct

Convert a raw source product into the canonical form and register it at the
`:processed` tier.

Gridded products are rewritten with a single `elevation` variable in
`(lon, lat)` order; coastline products are converted to ring tables. The raw
product is ingested first when it is not yet stored.
"""
function standardize_product!(
    repo::BathyRepository,
    source;
    force::Bool = false,
    force_ingest::Bool = force,
    varname::AbstractString = "elevation",
    region::Union{Nothing, BathyRegion} = nothing,
    path::Union{Nothing, AbstractString} = nothing,
    resolution::AbstractString = "10m",
    verbose::Bool = true,
)
    src = bathy_source(source)
    key = standard_key(src.key)
    if !force && has_product(repo, key)
        return load_product(repo, key)
    end

    raw_key = src.key
    raw = if !force_ingest && has_product(repo, raw_key)
        load_product(repo, raw_key)
    else
        region === nothing && throw(ArgumentError(
            "Raw product $(raw_key) is not stored. Ingest it first with " *
            "ingest_source!(repo, $(repr(src.key)); region = <region>) or pass " *
            "a region to standardize_product!."))
        ingest_source!(repo, src.key; region = region, force = force_ingest,
                       path = path, resolution = resolution, verbose = verbose)
    end

    if src.kind === :coastline
        rings = coastline_rings(raw.data)
        data = coastline_dataset(
            rings;
            attrs = Dict{String, Any}(
                "source" => string(src.key),
                "provider" => src.provider,
                "license" => src.license,
                "n_rings" => length(rings),
            ),
        )
        meta = BathyProductMeta(
            key = key, source = src.key, kind = :coastline, tier = :processed,
            variables = ["name", "code", "geometry"], region = rings_bounds(rings),
            vertical_datum = "not applicable", provider = src.provider,
            license = src.license, derived_from = [raw_key],
            attrs = Dict{String, Any}("notes" => "Standardized ring table."),
        )
        return store_product!(repo, BathyProduct(meta, data);
                              overwrite = true, priority = src.priority)
    end

    elevation, lon, lat = dataset_elevation(raw.data; varname = varname)
    data = elevation_dataset(
        elevation, lon, lat;
        varname = "elevation",
        attrs = Dict{String, Any}(
            "source" => string(src.key),
            "provider" => src.provider,
            "license" => src.license,
            "vertical_datum" => src.vertical_datum,
        ),
    )
    meta = BathyProductMeta(
        key = key, source = src.key, kind = :gridded, tier = :processed,
        variables = ["elevation"], region = region_from_dataset(data),
        resolution_deg = dataset_resolution(data), vertical_datum = src.vertical_datum,
        provider = src.provider, license = src.license, derived_from = [raw_key],
        attrs = Dict{String, Any}("notes" => "Standardized elevation field."),
    )
    return store_product!(repo, BathyProduct(meta, data);
                          overwrite = true, priority = src.priority)
end
