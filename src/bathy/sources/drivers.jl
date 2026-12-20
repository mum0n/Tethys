"""
    drivers.jl

Acquisition drivers. Each registered source resolves to a concrete
`TethysDataset` through `acquire_source`; the drivers delegate to Tethys
whenever Tethys already owns the acquisition logic (ETOPO, NW Atlantic
soundings, Natural Earth) and only add parsing for local archives that Tethys
does not read (trackline CSV/XYZ, arbitrary NetCDF/Zarr grids).
"""

# ==============================================================================
# Local table parsing
# ==============================================================================

"""
    _split_fields(line) -> Vector{String}

Split one delimited line on commas, tabs, or runs of whitespace.
"""
function _split_fields(line::AbstractString)
    text = strip(line)
    if occursin(',', text)
        return split(text, ',')
    elseif occursin('\t', text)
        return split(text, '\t')
    end
    return split(text)
end

"""
    _numeric_row(fields) -> Union{Vector{Float64}, Nothing}

Parse a row as floats, or return `nothing` when any field is not numeric.
"""
function _numeric_row(fields)
    values = Vector{Float64}(undef, length(fields))
    for (i, field) in enumerate(fields)
        value = tryparse(Float64, strip(field))
        value === nothing && return nothing
        values[i] = value
    end
    return values
end

"""
    read_trackline_table(path; lon_col = nothing, lat_col = nothing,
                         value_col = nothing) -> DataFrame

Read point soundings from a CSV, TSV, or whitespace-delimited XYZ file.

Columns are resolved by header name when a header is present (`lon`/
`longitude`/`x`, `lat`/`latitude`/`y`, and `z`/`depth`/`elevation`/`value`),
or positionally as the first three numeric columns. Comment lines starting
with `#` are skipped. Rows with a missing or non-numeric coordinate are an
error that quotes the line number: silently dropping soundings would change the
product without a record.
"""
function read_trackline_table(
    path::AbstractString;
    lon_col = nothing,
    lat_col = nothing,
    value_col = nothing,
)
    isfile(path) || throw(ArgumentError("Trackline file does not exist: $(path)"))
    lines = readlines(path)
    rows = Tuple{Int, Vector{Float64}}[]
    header = nothing
    for (line_no, line) in enumerate(lines)
        text = strip(line)
        (isempty(text) || startswith(text, '#')) && continue
        fields = _split_fields(text)
        numeric = _numeric_row(fields)
        if numeric === nothing
            # A header can only be the first non-comment line. Accepting one
            # after numeric rows would swallow a malformed data row (e.g. `NA`).
            (header === nothing && isempty(rows)) || throw(ArgumentError(
                "Line $(line_no) of $(path) is neither numeric data nor a header: $(text)"))
            header = [strip(f) for f in fields]
            continue
        end
        push!(rows, (line_no, numeric))
    end
    isempty(rows) && throw(ArgumentError("No numeric records found in $(path)."))

    function resolve_column(index, names, explicit, label)
        explicit !== nothing && return index_of_column(explicit, header, label)
        header === nothing && return index
        for (i, name) in enumerate(header)
            lowercase(name) in names && return i
        end
        return index
    end

    i_lon = resolve_column(1, ("lon", "longitude", "x"), lon_col, "longitude")
    i_lat = resolve_column(2, ("lat", "latitude", "y"), lat_col, "latitude")
    i_val = resolve_column(3, ("z", "elev", "elevation", "depth", "value", "bathy"),
                           value_col, "elevation")
    n_cols = maximum(length(r[2]) for r in rows)
    for i in (i_lon, i_lat, i_val)
        1 <= i <= n_cols || throw(ArgumentError(
            "Column index $(i) is outside the $(n_cols) columns of $(path)."))
    end

    lon = Float64[]
    lat = Float64[]
    elev = Float64[]
    for (line_no, values) in rows
        length(values) >= n_cols || throw(ArgumentError(
            "Line $(line_no) of $(path) has $(length(values)) fields; " *
            "$(n_cols) were found in the widest record."))
        push!(lon, values[i_lon])
        push!(lat, values[i_lat])
        push!(elev, values[i_val])
    end
    return DataFrame(lon = lon, lat = lat, elevation = elev)
end

"""
    index_of_column(spec, header, label) -> Int

Resolve an explicit column specification: an integer index, or a name looked
up in `header`.
"""
function index_of_column(spec, header, label::AbstractString)
    spec isa Integer && return Int(spec)
    name = lowercase(strip(string(spec)))
    header === nothing && throw(ArgumentError(
        "Column $(label) was requested by name $(repr(spec)) but the file has no header."))
    for (i, field) in enumerate(header)
        lowercase(field) == name && return i
    end
    throw(ArgumentError(
        "Column $(repr(spec)) for $(label) not found in header $(header)."))
end

"""
    _nearest_index(axis, value) -> Int

Index of the element of a sorted axis nearest to `value`.
"""
function _nearest_index(axis::AbstractVector, value::Real)
    i = searchsortedfirst(axis, value)
    i <= 1 && return 1
    i > length(axis) && return length(axis)
    return value - axis[i - 1] <= axis[i] - value ? i - 1 : i
end

"""
    grid_trackline_points(df, lon_axis, lat_axis) -> Matrix{Float64}

Average point soundings onto the nearest cells of a regular grid. Cells with
no observations are `NaN`; no interpolation is invented here, it is the
assimilation stage's decision.
"""
function grid_trackline_points(
    df::DataFrame,
    lon_axis::AbstractVector,
    lat_axis::AbstractVector,
)
    issorted(lon_axis) && issorted(lat_axis) || throw(ArgumentError(
        "Binning axes must be ascending."))
    sums = zeros(Float64, length(lon_axis), length(lat_axis))
    counts = zeros(Int, length(lon_axis), length(lat_axis))
    for row in eachrow(df)
        # Check coordinates BEFORE binning: `_nearest_index` maps NaN to the
        # last axis element, which would invent a sounding at the grid edge.
        (isfinite(row.lon) && isfinite(row.lat) && isfinite(row.elevation)) || continue
        i = _nearest_index(lon_axis, row.lon)
        j = _nearest_index(lat_axis, row.lat)
        sums[i, j] += row.elevation
        counts[i, j] += 1
    end
    out = fill(NaN, size(sums))
    for j in axes(out, 2), i in axes(out, 1)
        counts[i, j] > 0 && (out[i, j] = sums[i, j] / counts[i, j])
    end
    return out
end

# ==============================================================================
# Acquisition
# ==============================================================================

"""
    bin_point_field(lon, lat, values, lon_axis, lat_axis) -> NamedTuple

Bin scattered point values onto a regular grid by nearest cell, averaging
multiple observations per cell.

Returns `(elevation, counts, n_filled)`: the mean value per cell (`NaN` where
no observation falls), the observation count per cell, and the number of
filled cells. Coordinates and axes must be finite and the axes ascending.
"""
function bin_point_field(lon, lat, values, lon_axis::AbstractVector,
                         lat_axis::AbstractVector)
    length(lon) == length(lat) == length(values) || throw(ArgumentError(
        "Point columns must have equal lengths; got $(length(lon)), " *
        "$(length(lat)) and $(length(values))."))
    issorted(lon_axis) && issorted(lat_axis) || throw(ArgumentError(
        "Binning axes must be ascending."))
    sums = zeros(Float64, length(lon_axis), length(lat_axis))
    counts = zeros(Int32, length(lon_axis), length(lat_axis))
    for k in eachindex(values)
        value = values[k]
        isfinite(value) || continue
        x = lon[k]
        y = lat[k]
        (isfinite(x) && isfinite(y)) || continue
        i = _nearest_index(lon_axis, x)
        j = _nearest_index(lat_axis, y)
        sums[i, j] += value
        counts[i, j] += Int32(1)
    end
    elevation = fill(NaN, size(sums))
    for j in axes(elevation, 2), i in axes(elevation, 1)
        counts[i, j] > 0 && (elevation[i, j] = sums[i, j] / counts[i, j])
    end
    return (elevation = elevation, counts = counts, n_filled = count(>(0), counts))
end

"""
    point_coordinates(geometries) -> (lon, lat)

Coordinate vectors of point or multipoint GeoInterface geometries.
"""
function point_coordinates(geometries)
    lon = Float64[]
    lat = Float64[]
    for geom in geometries
        trait = GeoInterface.trait(geom)
        if trait isa GeoInterface.PointTrait
            push!(lon, Float64(GeoInterface.x(geom)))
            push!(lat, Float64(GeoInterface.y(geom)))
        elseif trait isa GeoInterface.MultiPointTrait
            for part in GeoInterface.geometries(geom)
                push!(lon, Float64(GeoInterface.x(part)))
                push!(lat, Float64(GeoInterface.y(part)))
            end
        else
            throw(ArgumentError(
                "Expected point geometries, got $(typeof(trait))."))
        end
    end
    return (lon = lon, lat = lat)
end

"""
    point_table_columns(ds::TethysDataset) -> NamedTuple

Read a point table as `(lon, lat, values, varname)`. Coordinates come from the
`:lon`/`:lat` coordinate arrays when the backend extracted them, otherwise
from a `geometry` column. The value variable is the first declared of `z`,
`elevation`, `altitude`, `depth`, or `topo`.
"""
function point_table_columns(ds::TethysDataset)
    probes = ("z", "elevation", "altitude", "depth", "topo")
    value_index = findfirst(n -> haskey(ds.variables, n), probes)
    value_index === nothing && throw(ArgumentError(
        "Point table has no elevation variable. Declared: $(dataset_variables(ds))."))
    value_name = probes[value_index]
    values = Float64.(vec(collect(ds.variables[value_name].data)))

    if haskey(ds.coords, :lon) && haskey(ds.coords, :lat)
        lon = Float64.(vec(collect(ds.coords[:lon].data)))
        lat = Float64.(vec(collect(ds.coords[:lat].data)))
    elseif haskey(ds.variables, "geometry")
        coords = point_coordinates(ds.variables["geometry"].data)
        lon = coords.lon
        lat = coords.lat
    else
        throw(ArgumentError(
            "Point table has neither :lon/:lat coordinates nor a geometry column."))
    end
    length(lon) == length(lat) == length(values) || throw(ArgumentError(
        "Point table columns disagree: $(length(lon)) lon, $(length(lat)) lat, " *
        "$(length(values)) values."))
    return (lon = lon, lat = lat, values = values, varname = value_name)
end

"""
    seed_soundings!(repo; path, source = :nwa, key = :nwa_15arcsec,
                    resolution_deg = NATIVE_NWA_RESOLUTION_DEG, region = nothing,
                    datum = nothing, force = false, verbose = true) -> BathyProduct

Bin a sounding archive into the repository as a gridded high-resolution product.

The archive is any point table Tethys can read (GeoParquet, Arrow, CSV-backed
NetCDF exports) with point geometry and an elevation column. Points are
averaged into 15-arc-second cells by default -- the native CHS spacing -- over
the data's own extent, or `region` when given. The resulting product is stored
at the processed tier and registered under `key`, so later
`resolve_bathymetry` calls in the covered domain read it instead of fetching a
global model. Empty cells stay `NaN`; nothing is interpolated here.
"""
function seed_soundings!(
    repo::BathyRepository;
    path::AbstractString,
    source = :nwa,
    key::Symbol = :nwa_15arcsec,
    resolution_deg::Real = NATIVE_NWA_RESOLUTION_DEG,
    region::Union{Nothing, BathyRegion} = nothing,
    datum::Union{Nothing, AbstractString} = nothing,
    force::Bool = false,
    verbose::Bool = true,
)
    if !force && has_product(repo, key)
        verbose && println("TethysBathy: $(key) already stored; returning it")
        return load_product(repo, key)
    end
    ispath(path) || throw(ArgumentError("Sounding archive does not exist: $(path)"))
    src = bathy_source(source)
    table = point_table_columns(load_dataset(path))
    region_n = region === nothing ?
        normalize_region((minimum(table.lon), maximum(table.lon),
                          minimum(table.lat), maximum(table.lat))) :
        normalize_region(region)
    lon_axis, lat_axis = region_axes(region_n, resolution_deg)
    verbose && println("TethysBathy: binning $(length(table.values)) soundings onto " *
                       "$(length(lon_axis)) x $(length(lat_axis)) cells at " *
                       "$(round(resolution_deg * 3600; digits = 2)) arcsec")

    binned = bin_point_field(table.lon, table.lat, table.values, lon_axis, lat_axis)
    vertical_datum = datum === nothing ? src.vertical_datum : String(datum)
    elevation = elevation_dataset(
        binned.elevation, lon_axis, lat_axis;
        attrs = Dict{String, Any}(
            "source" => string(src.key),
            "vertical_datum" => vertical_datum,
            "resolution_arcsec" => resolution_deg * 3600,
            "n_points" => length(table.values),
            "n_filled" => binned.n_filled,
            "provenance" => abspath(path),
            "note" => "Soundings binned by nearest cell and averaged; empty cells are NaN.",
        ),
    )
    meta = BathyProductMeta(
        key = key, source = src.key, kind = :gridded, tier = :processed,
        variables = ["elevation"], region = region_n,
        resolution_deg = Float64(resolution_deg), vertical_datum = vertical_datum,
        provider = src.provider, license = src.license,
        attrs = Dict{String, Any}(
            "notes" => "Seeded from $(basename(path)) at native sounding resolution.",
            "n_points" => length(table.values),
            "n_filled" => binned.n_filled,
            "provenance" => abspath(path),
        ),
    )
    product = store_product!(repo, BathyProduct(meta, elevation);
                             overwrite = force, priority = src.priority)
    verbose && println("TethysBathy: stored $(key) at $(product.meta.location) " *
                       "($(binned.n_filled) filled cells)")
    return product
end

"""
    acquire_source(source; region, destination, path = nothing,
                    resolution = "10m", resolution_deg = 1.0 / 60.0,
                    force = false, verbose = true, kwargs...) -> TethysDataset

Obtain one source for a region.

Tethys-owned products (ETOPO, the NW Atlantic sounding compilation that also
backs CHS requests, and Natural Earth coastlines) are fetched through the
Tethys drivers, which write to `destination`. Local archives (`:gebco`,
`:multibeam`, `:gshhg`, or any other registered source) are read from `path`
when it is supplied. Trackline files are parsed and binned onto the region
grid at `resolution_deg`. The bundled coastline is returned in memory.

An unknown or unavailable combination raises with the information needed to
fix the request rather than substituting another product.
"""
function acquire_source(
    source;
    region::BathyRegion,
    destination::AbstractString,
    path::Union{Nothing, AbstractString} = nothing,
    resolution::AbstractString = "10m",
    resolution_deg::Real = 1.0 / 60.0,
    force::Bool = false,
    verbose::Bool = true,
    kwargs...,
)
    key = _source_key(source)
    lon_range = (region[1], region[2])
    lat_range = (region[3], region[4])

    if key === :etopo
        return bathymetry_dataset(; source = :etopo, lon_range = lon_range,
                                  lat_range = lat_range, output_path = destination,
                                  force = force, verbose = verbose, kwargs...)
    elseif key === :nwa || key === :chs
        return bathymetry_dataset(; source = :nwa, lon_range = lon_range,
                                  lat_range = lat_range, output_path = destination,
                                  force = force, verbose = verbose, kwargs...)
    elseif key === :natural_earth
        # Not exported by TethysClimateData; qualify it rather than relying on
        # a name that is not in this module's namespace.
        return TethysClimateData.fetch_natural_earth_coastline(;
            lon_range = lon_range, lat_range = lat_range,
            resolution = resolution, output_path = destination,
            force = force, verbose = verbose)
    elseif key === :bundled
        return coastline_dataset(SCOTIAN_SHELF_COASTLINE; name = "bundled")
    elseif key === :trackline
        path === nothing && throw(ArgumentError(
            "Source :trackline requires a local file; pass path = \"soundings.csv\"."))
        table = read_trackline_table(path)
        lon_axis, lat_axis = region_axes(region, resolution_deg)
        elevation = grid_trackline_points(table, lon_axis, lat_axis)
        return elevation_dataset(
            elevation, lon_axis, lat_axis;
            attrs = Dict{String, Any}(
                "source" => "trackline:$(basename(path))",
                "n_points" => nrow(table),
                "note" => "Binned nearest-neighbour means; empty cells are NaN.",
            ),
        )
    elseif path !== nothing
        # Any other registered source is a local archive: GEBCO grids, GSHHG
        # shapefiles, multibeam swaths, and user-registered products all arrive
        # as a file Tethys can open.
        ispath(path) || throw(ArgumentError(
            "Local archive for $(key) does not exist: $(path)"))
        return load_dataset(path)
    elseif key in (:gebco, :multibeam, :gshhg)
        throw(ArgumentError(
            "Source $(key) is a local archive; pass path = \"<file>\"."))
    end
    throw(ArgumentError("No acquisition driver for source $(key)."))
end

"""
    ingest_source!(repo, source; region, path = nothing, key = nothing,
                   tier = :raw, priority = nothing, force = false,
                   verbose = true, kwargs...) -> BathyProduct

Acquire a source into the repository and register it.

When the product is already registered and `force` is false it is loaded
instead of re-fetched, so a run sees the same sea floor every time. The
artefact is stored at `<root>/<tier>/<key><extension>`; sources whose driver
writes the artefact itself are registered in place, while in-memory products
are persisted through `store_product!`.
"""
function ingest_source!(
    repo::BathyRepository,
    source;
    region::BathyRegion,
    path::Union{Nothing, AbstractString} = nothing,
    key::Union{Nothing, Symbol} = nothing,
    tier = :raw,
    priority::Union{Nothing, Int} = nothing,
    force::Bool = false,
    verbose::Bool = true,
    kwargs...,
)
    src = bathy_source(source)
    product_key = key === nothing ? src.key : Symbol(key)
    region_n = normalize_region(region)
    canonical_tier = resolve_tier(tier)

    if !force && has_product(repo, product_key)
        verbose && println("TethysBathy: using stored product $(product_key) " *
                           "for source $(src.key)")
        return load_product(repo, product_key)
    end

    destination =
        product_path(repo, product_key; tier = canonical_tier, kind = src.kind)

    # --force replaces the stored artefact, but it must not destroy the old one
    # before the new acquisition has succeeded: move it aside and restore it if
    # the driver fails.
    backup = nothing
    if force && ispath(destination)
        backup = destination * ".bak"
        ispath(backup) && rm(backup; force = true, recursive = true)
        mv(destination, backup)
    end
    ds = try
        acquire_source(
            src.key;
            region = region_n,
            destination = destination,
            path = path,
            force = force,
            verbose = verbose,
            kwargs...,
        )
    catch err
        if !isnothing(backup) && ispath(backup)
            ispath(destination) && rm(destination; force = true, recursive = true)
            mv(backup, destination)
        end
        rethrow(err)
    end
    !isnothing(backup) && ispath(backup) && rm(backup; force = true, recursive = true)

    resolution = src.kind === :coastline ? nothing : dataset_resolution(ds)
    if resolution === nothing && src.resolution_arcsec !== nothing
        resolution = src.resolution_arcsec / 3600.0
    end
    # Register what the payload covers, not what was requested: a local archive
    # may span less than the request, and the catalog bounds drive later queries.
    payload_region = try
        src.kind === :coastline ? coastline_region(ds) : region_from_dataset(ds)
    catch
        region_n
    end
    # The dataset's own datum wins over the registry's static value.
    payload_datum = let d = get(ds.attrs, "vertical_datum", nothing)
        isnothing(d) ? src.vertical_datum : String(d)
    end
    meta = BathyProductMeta(
        key = product_key,
        source = src.key,
        kind = src.kind,
        tier = canonical_tier,
        variables = dataset_variables(ds),
        region = payload_region,
        resolution_deg = resolution,
        vertical_datum = payload_datum,
        provider = src.provider,
        license = src.license,
        attrs = Dict{String, Any}(
            "title" => src.title,
            "notes" => src.notes,
            "source_kind" => string(src.kind),
        ),
    )
    effective_priority = priority === nothing ? src.priority : priority

    if ispath(destination)
        checksum = compute_lakehouse_checksum(destination)
        stored = _replace_meta(meta; location = String(destination), checksum = checksum)
        _upsert_entry!(repo, _entry_from_meta(stored; priority = effective_priority))
        save_repository!(repo)
        return BathyProduct(stored, ds)
    end
    return store_product!(repo, BathyProduct(meta, ds);
                          overwrite = force, priority = effective_priority)
end
