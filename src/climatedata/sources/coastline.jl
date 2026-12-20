# ==============================================================================
# coastline.jl -- Natural Earth coastline fetch, load, and polygon operations
# ==============================================================================

using Downloads
using JSON
using GeoInterface
using GeoParquet
using DataFrames

# ------------------------------------------------------------------------------
# Request records and clipping
# ------------------------------------------------------------------------------

"""
    _coastline_request_path(output_path) -> String

Sidecar that records the request a coastline GeoParquet file was written for.

GeoParquet carries no dataset attributes through Tethys' backend, so the request record
lives beside the table rather than inside it. A cached table without a matching record is
treated as absent: the path alone does not say which resolution or domain it holds.
"""
_coastline_request_path(output_path::AbstractString) =
    joinpath(dirname(output_path), "." * basename(output_path) * ".request.json")

"""
    _coastline_request_matches(record, request) -> Bool

Whether the sidecar `record` was written for `request` (resolution, effective bbox and
margin). A missing, unreadable or older record is a mismatch.
"""
function _coastline_request_matches(record::AbstractString, request::AbstractDict)
    isfile(record) || return false
    saved = try
        JSON.parsefile(record)
    catch
        return false
    end
    saved isa AbstractDict || return false
    get(saved, "resolution", nothing) == get(request, "resolution", nothing) || return false
    for key in ("lon_min", "lon_max", "lat_min", "lat_max", "margin_deg")
        stored = get(saved, key, nothing)
        wanted = get(request, key, nothing)
        (stored isa Number && wanted isa Number &&
         isapprox(Float64(stored), Float64(wanted); atol = 1e-9, rtol = 0)) || return false
    end
    return true
end

function _write_coastline_request(record::AbstractString, request::AbstractDict)
    mkpath(dirname(record))
    open(record, "w") do io
        JSON.print(io, request, 2)
    end
    return record
end

"""
    _clip_segment(x1, y1, x2, y2, xmin, xmax, ymin, ymax) -> Tuple or nothing

Liang-Barsky clip of one segment to the rectangle, as `(x1, y1, x2, y2)` of the part that
lies inside, or `nothing` when the segment misses it entirely.
"""
function _clip_segment(x1, y1, x2, y2, xmin, xmax, ymin, ymax)
    dx = x2 - x1
    dy = y2 - y1
    p = (-dx, dx, -dy, dy)
    q = (x1 - xmin, xmax - x1, y1 - ymin, ymax - y1)
    t0, t1 = 0.0, 1.0
    for i in 1:4
        pi, qi = p[i], q[i]
        if pi == 0
            qi < 0 && return nothing
        else
            t = qi / pi
            if pi < 0
                t > t1 && return nothing
                t0 = max(t0, t)
            else
                t < t0 && return nothing
                t1 = min(t1, t)
            end
        end
    end
    return (x1 + t0 * dx, y1 + t0 * dy, x1 + t1 * dx, y1 + t1 * dy)
end

"""
    _clip_polyline(lons, lats, xmin, xmax, ymin, ymax) -> Vector{Vector{Tuple}}

Clip a polyline to the rectangle, keeping every contiguous piece inside it.

Each segment is clipped before it is kept; a line that crosses the box therefore keeps
the crossing part rather than being dropped or kept whole. Consecutive clipped segments
that meet are joined into one part.
"""
function _clip_polyline(lons::AbstractVector, lats::AbstractVector,
                        xmin, xmax, ymin, ymax)
    parts = Vector{Vector{Tuple{Float64, Float64}}}()
    current = Tuple{Float64, Float64}[]
    n = min(length(lons), length(lats))
    n < 2 && return parts
    for i in 1:(n - 1)
        seg = _clip_segment(Float64(lons[i]), Float64(lats[i]),
                            Float64(lons[i + 1]), Float64(lats[i + 1]),
                            xmin, xmax, ymin, ymax)
        seg === nothing && continue
        a = (seg[1], seg[2])
        b = (seg[3], seg[4])
        if !isempty(current) &&
           isapprox(current[end][1], a[1]; atol = 1e-9) &&
           isapprox(current[end][2], a[2]; atol = 1e-9)
            push!(current, b)
        else
            isempty(current) || push!(parts, current)
            current = [a, b]
        end
    end
    isempty(current) || push!(parts, current)
    return parts
end

"""
    _coastline_properties(props) -> (name, code)

Name and code for one Natural Earth feature.

`props` is the GeoJSON property object, whose keys are Strings. The coastline layer has no
`name`, so `featurecla` ("Coastline") is used when present; when neither is, the row is
called `"coastline"`. The code is the name lowercased with non-alphanumerics collapsed to
underscores.
"""
function _coastline_properties(props)
    props isa AbstractDict || return ("coastline", "coastline")
    for key in ("name", "featurecla")
        value = get(props, key, nothing)
        value === nothing && continue
        text = strip(string(value))
        isempty(text) && continue
        code = lowercase(replace(text, r"[^A-Za-z0-9]+" => "_"))
        return (text, code)
    end
    return ("coastline", "coastline")
end

"""
    _load_coastline_cache(path, verbose) -> TethysDataset or nothing

Load a cached GeoParquet coastline, or `nothing` when it cannot be read (a report is
printed under `verbose`). The caller decides whether the request record matches.
"""
function _load_coastline_cache(path::AbstractString, verbose::Bool)
    try
        return load_dataset(path; backend = :geoparquet)
    catch err
        verbose && println("Cached coastline at $(path) could not be read " *
                           "($(first(split(sprint(showerror, err), '\n')))); refetching.")
        return nothing
    end
end

"""
    fetch_natural_earth_coastline(;
        lon_range::Tuple{Real, Real},
        lat_range::Tuple{Real, Real},
        resolution::AbstractString = "10m",
        output_path::AbstractString = joinpath("inputs", "coastline.parquet"),
        margin_deg::Real = 1.0,
        backend::Symbol = :geoparquet,
        force::Bool = false,
        verbose::Bool = true
    ) -> TethysDataset

Fetch Natural Earth coastline as GeoParquet via Tethys.

The whole-world GeoJSON is downloaded, clipped segment by segment to the requested
domain plus `margin_deg`, and written as GeoParquet; only the clipped segments are kept.

# Arguments
- `lon_range`: Longitude bounds (min, max)
- `lat_range`: Latitude bounds (min, max)
- `resolution`: Natural Earth resolution ("10m", "50m", "110m")
- `output_path`: Output file path (GeoParquet)
- `margin_deg`: Margin in degrees around bounds
- `backend`: Storage backend; the coastline is written as GeoParquet, so only
  `:geoparquet` is supported
- `force`: Ignore a cached destination and fetch again
- `verbose`: Print progress messages

# Returns
TethysDataset with coastline LineString geometries.

A cached destination is reused only when its request record matches this resolution,
domain and margin; otherwise it is refetched.
"""
function fetch_natural_earth_coastline(;
    lon_range::Tuple{Real, Real},
    lat_range::Tuple{Real, Real},
    resolution::AbstractString = "10m",
    output_path::AbstractString = joinpath("inputs", "coastline.parquet"),
    margin_deg::Real = 1.0,
    backend::Symbol = :geoparquet,
    force::Bool = false,
    verbose::Bool = true
)
    # Resolution and backend are validated before the cache is consulted: a cached 10m
    # table must not satisfy a 110m request, and a .zarr destination cannot hold the
    # GeoParquet this function writes.
    res = lowercase(strip(resolution))
    res in ("10m", "50m", "110m") || error(
        "Natural Earth resolution \"$(resolution)\" must be 10m, 50m, or 110m")
    backend === :geoparquet || error(
        "Natural Earth coastline is written as GeoParquet; backend $(repr(backend)) " *
        "is not supported. Use :geoparquet.")
    inferred = infer_backend(output_path)
    inferred === :geoparquet || error(
        "Natural Earth coastline is written as GeoParquet, but destination " *
        "$(repr(output_path)) names the $(inferred) backend. Use a .parquet path.")

    lo_lon, hi_lon = minmax(Float64(lon_range[1]), Float64(lon_range[2]))
    lo_lat, hi_lat = minmax(Float64(lat_range[1]), Float64(lat_range[2]))
    lo_lon -= Float64(margin_deg); hi_lon += Float64(margin_deg)
    lo_lat -= Float64(margin_deg); hi_lat += Float64(margin_deg)

    request = Dict{String, Any}(
        "resolution" => res,
        "lon_min" => lo_lon, "lon_max" => hi_lon,
        "lat_min" => lo_lat, "lat_max" => hi_lat,
        "margin_deg" => Float64(margin_deg),
    )
    record = _coastline_request_path(output_path)

    if !force && is_cached(output_path)
        cached = _load_coastline_cache(output_path, verbose)
        if cached !== nothing && _coastline_request_matches(record, request)
            verbose && println("Using cached coastline at $(output_path) " *
                               "($(res), lon [$(lo_lon), $(hi_lon)], " *
                               "lat [$(lo_lat), $(hi_lat)])")
            return cached
        end
        verbose && println("Cached coastline at $(output_path) does not match this " *
                           "request ($(res), lon [$(lo_lon), $(hi_lon)], " *
                           "lat [$(lo_lat), $(hi_lat)]); refetching.")
    end

    url = "https://raw.githubusercontent.com/nvkelso/natural-earth-vector/master/geojson/" *
          "ne_$(res)_coastline.geojson"

    mkpath(dirname(output_path))

    if verbose
        println("Retrieving Natural Earth $(res) coastline...")
        println("  bbox: lon [$(lo_lon), $(hi_lon)], lat [$(lo_lat), $(hi_lat)]")
    end

    # Download and parse GeoJSON. The whole-world file is a temporary download, not a
    # product: it is removed even when parsing fails.
    geojson_path = Downloads.download(url)
    gj = try
        JSON.parsefile(geojson_path)
    finally
        rm(geojson_path; force = true)
    end

    # Build DataFrame for GeoParquet
    rows = []
    feature_id = 0
    function append_ring!(ring_lons, ring_lats, nm, code)
        for part in _clip_polyline(ring_lons, ring_lats, lo_lon, hi_lon, lo_lat, hi_lat)
            length(part) < 2 && continue
            feature_id += 1
            push!(rows, (id = feature_id, name = nm, code = code,
                         geometry = GeoInterface.LineString(part)))
        end
        return nothing
    end

    for feat in get(gj, "features", Any[])
        feat isa AbstractDict || continue
        geom = get(feat, "geometry", nothing)
        geom isa AbstractDict || continue
        coords = get(geom, "coordinates", nothing)
        coords === nothing && continue
        nm, code = _coastline_properties(get(feat, "properties", nothing))
        gtype = get(geom, "type", nothing)
        if gtype == "MultiLineString"
            for ring in coords
                append_ring!(Float64[pt[1] for pt in ring],
                             Float64[pt[2] for pt in ring], nm, code)
            end
        elseif gtype == "LineString"
            append_ring!(Float64[pt[1] for pt in coords],
                         Float64[pt[2] for pt in coords], nm, code)
        end
    end

    if isempty(rows)
        error("No coastline features found in bounding box. Check domain bounds.")
    end

    df = DataFrame(rows)
    isfile(output_path) && rm(output_path; force = true)
    GeoParquet.write(output_path, df, (:geometry,); compression_codec = :zstd)
    _write_coastline_request(record, request)

    # Also load as TethysDataset for immediate use
    ds = load_dataset(output_path; backend = :geoparquet)

    verbose && println("  kept $(length(rows)) coastline segments -> $(output_path)")
    return ds
end

"""
    load_coastline(filepath::AbstractString; backend=:geoparquet) -> TethysDataset

Load coastline from GeoParquet file.
"""
function load_coastline(filepath::AbstractString; backend::Symbol = :geoparquet)
    return load_dataset(filepath; backend=backend)
end
