"""
    coastline.jl

Canonical coastline representation and conversion between rings, Tethys
datasets, and the GeoParquet tables stored in the repository.

A ring is the `NamedTuple` shared with Tethys: `(name, code, lons, lats)`.
Closed rings (first point equal to last) are polygon perimeters usable for
containment tests; open rings are shoreline arcs.
"""

# ==============================================================================
# Ring construction
# ==============================================================================

"""
    coastline_ring(lons, lats; name = "coastline", code = :coastline) -> NamedTuple

Build one ring from coordinate vectors. `lons` and `lats` must have equal
length and at least two points.
"""
function coastline_ring(lons, lats; name = "coastline", code = :coastline)
    length(lons) == length(lats) || throw(ArgumentError(
        "A ring needs equal longitude and latitude counts; got $(length(lons)) " *
        "and $(length(lats))."))
    length(lons) >= 2 || throw(ArgumentError("A ring needs at least two points."))
    return (
        name = String(name),
        code = Symbol(code),
        lons = Float64.(collect(lons)),
        lats = Float64.(collect(lats)),
    )
end

"""
    is_closed_ring(ring) -> Bool

Whether the ring's first and last points coincide.
"""
is_closed_ring(ring) =
    length(ring.lons) >= 2 &&
    ring.lons[begin] == ring.lons[end] && ring.lats[begin] == ring.lats[end]

"""
    close_ring(ring) -> NamedTuple

Return the ring with its first point appended when it is not already closed.
"""
function close_ring(ring)
    is_closed_ring(ring) && return ring
    return coastline_ring(
        vcat(ring.lons, ring.lons[begin]),
        vcat(ring.lats, ring.lats[begin]);
        name = ring.name, code = ring.code,
    )
end

"""
    close_rings(rings) -> Vector{NamedTuple}

Close every ring in a collection.
"""
close_rings(rings) = [close_ring(r) for r in rings]

"""
    ring_bounds(ring) -> BathyRegion

Bounding window of one ring.
"""
function ring_bounds(ring)
    lon_lo, lon_hi = extrema(ring.lons)
    lat_lo, lat_hi = extrema(ring.lats)
    return (Float64(lon_lo), Float64(lon_hi), Float64(lat_lo), Float64(lat_hi))
end

"""
    rings_bounds(rings) -> BathyRegion

Bounding window of a collection of rings. An empty collection is an error:
there is no window that contains nothing.
"""
function rings_bounds(rings)
    isempty(rings) && throw(ArgumentError("Cannot compute bounds of an empty ring collection."))
    bounds = [ring_bounds(r) for r in rings]
    return (
        minimum(b[1] for b in bounds), maximum(b[2] for b in bounds),
        minimum(b[3] for b in bounds), maximum(b[4] for b in bounds),
    )
end

# ==============================================================================
# Conversion
# ==============================================================================

"""
    coastline_table(rings) -> DataFrame

Tabular form of a ring collection with `name`, `code`, and `geometry`
(`GeoInterface.LineString`) columns, suitable for GeoParquet storage.
"""
function coastline_table(rings)
    names = String[]
    codes = String[]
    geoms = Any[]
    for ring in rings
        push!(names, ring.name)
        push!(codes, string(ring.code))
        push!(geoms, GeoInterface.LineString(
            [(ring.lons[i], ring.lats[i]) for i in eachindex(ring.lons)]))
    end
    return DataFrame(name = names, code = codes, geometry = geoms)
end

"""
    coastline_dataset(rings; attrs = Dict{String, Any}(), name = "coastline") -> TethysDataset

Wrap rings as a Tethys table over a `:points` axis with `name`, `code`, and
`geometry` variables, the in-memory form of a stored coastline product.
"""
function coastline_dataset(rings; attrs = Dict{String, Any}(), name = "coastline")
    table = coastline_table(rings)
    n = nrow(table)
    points = Dimension(name = :points, size = n)
    crs = CoordinateSystem(crs = "EPSG:4326")
    variables = Dict{String, TethysArray}(
        "name" => TethysArray(table.name, (points,), crs, Dict{String, Any}()),
        "code" => TethysArray(table.code, (points,), crs, Dict{String, Any}()),
        "geometry" => TethysArray(table.geometry, (points,), crs, Dict{String, Any}()),
    )
    global_attrs = Dict{String, Any}("title" => name)
    for (k, v) in attrs
        global_attrs[String(k)] = v
    end
    return TethysDataset(
        variables = variables,
        coords = Dict{Symbol, TethysArray}(),
        dims = Dict{Symbol, Dimension}(:points => points),
        crs = crs,
        attrs = global_attrs,
    )
end

"""
    _ring_from_geometry(geom, name, code) -> Vector{NamedTuple}

Rings represented by a GeoInterface geometry: one ring for a LineString, one
per part for a MultiLineString, and none for other geometry types.
"""
function _ring_from_geometry(geom, name, code)
    trait = GeoInterface.trait(geom)
    if trait isa GeoInterface.LineStringTrait
        coords = GeoInterface.coordinates(geom)
        return [coastline_ring(
            [Float64(pt[1]) for pt in coords],
            [Float64(pt[2]) for pt in coords];
            name = name, code = code,
        )]
    elseif trait isa GeoInterface.MultiLineStringTrait
        rings = NamedTuple[]
        for part in GeoInterface.coordinates(geom)
            push!(rings, coastline_ring(
                [Float64(pt[1]) for pt in part],
                [Float64(pt[2]) for pt in part];
                name = name, code = code,
            ))
        end
        return rings
    end
    return NamedTuple[]
end

"""
    coastline_rings(ds::TethysDataset) -> Vector{NamedTuple}

Extract rings from a coastline dataset. A `geometry` variable is read through
GeoInterface traits; otherwise equal-length `lon`/`lat` variables are read as a
single ring. Any other layout is an error naming the declared variables.
"""
function coastline_rings(ds::TethysDataset)
    if haskey(ds.variables, "geometry")
        geoms = ds.variables["geometry"].data
        names = haskey(ds.variables, "name") ? ds.variables["name"].data : nothing
        codes = haskey(ds.variables, "code") ? ds.variables["code"].data : nothing
        rings = NamedTuple[]
        for i in eachindex(geoms)
            name = names === nothing ? "coastline" : string(names[i])
            code = codes === nothing ? :coastline : Symbol(codes[i])
            append!(rings, _ring_from_geometry(geoms[i], name, code))
        end
        isempty(rings) && throw(ArgumentError(
            "Dataset declares a geometry column but no LineString or " *
            "MultiLineString features were found."))
        return rings
    elseif haskey(ds.variables, "lon") && haskey(ds.variables, "lat")
        lons = vec(ds.variables["lon"].data)
        lats = vec(ds.variables["lat"].data)
        return [coastline_ring(lons, lats)]
    end
    throw(ArgumentError(
        "Dataset is not a coastline: expected a geometry variable or lon/lat " *
        "variables, found $(dataset_variables(ds))."))
end

"""
    coastline_region(source) -> BathyRegion

Geographic window of a ring collection or coastline dataset.
"""
coastline_region(rings::AbstractVector) = rings_bounds(rings)
coastline_region(ds::TethysDataset) = rings_bounds(coastline_rings(ds))
