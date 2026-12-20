"""
    operations.jl

Geometric operations on coastline rings: region filtering, simplification,
deduplication, raster land masking, and distance-to-shore computation.
Containment itself is delegated to `Tethys.point_in_polygon`.
"""

# ==============================================================================
# Selection and simplification
# ==============================================================================

"""
    filter_rings_by_region(rings, region) -> Vector{NamedTuple}

Keep rings whose bounding window intersects `region`. The geometry is not
modified: a ring crossing the window is returned whole, because clipping an
open shoreline arc into closed polygons would invent edges that do not exist.
"""
filter_rings_by_region(rings, region::BathyRegion) =
    [ring for ring in rings if region_intersects(ring_bounds(ring), region)]

"""
    _point_segment_distance(px, py, ax, ay, bx, by) -> Float64

Planar distance from a point to a segment, in the same units as the input.
"""
function _point_segment_distance(px, py, ax, ay, bx, by)
    dx = bx - ax
    dy = by - ay
    len2 = dx * dx + dy * dy
    t = len2 == 0.0 ? 0.0 : clamp(((px - ax) * dx + (py - ay) * dy) / len2, 0.0, 1.0)
    qx = ax + t * dx
    qy = ay + t * dy
    return hypot(px - qx, py - qy)
end

"""
    _douglas_peucker_keep(points, tolerance) -> BitVector

Douglas-Peucker vertex selection for an ordered point list.
"""
function _douglas_peucker_keep(points, tolerance::Real)
    n = length(points)
    keep = falses(n)
    n == 0 && return keep
    keep[1] = true
    keep[end] = true
    stack = Tuple{Int, Int}[(1, n)]
    while !isempty(stack)
        a, b = pop!(stack)
        b - a <= 1 && continue
        ax, ay = points[a]
        bx, by = points[b]
        best_d = -1.0
        best_i = 0
        for i in (a + 1):(b - 1)
            d = _point_segment_distance(points[i][1], points[i][2], ax, ay, bx, by)
            if d > best_d
                best_d = d
                best_i = i
            end
        end
        if best_d > tolerance
            keep[best_i] = true
            push!(stack, (a, best_i))
            push!(stack, (best_i, b))
        end
    end
    return keep
end

"""
    simplify_ring(ring; tolerance = 0.001) -> NamedTuple

Douglas-Peucker simplification of one ring. `tolerance` is in coordinate
units (degrees for geographic rings); endpoints are always retained, so a
closed ring stays closed.
"""
function simplify_ring(ring; tolerance::Real = 0.001)
    points = [(ring.lons[i], ring.lats[i]) for i in eachindex(ring.lons)]
    keep = _douglas_peucker_keep(points, tolerance)
    return coastline_ring(
        ring.lons[keep], ring.lats[keep];
        name = ring.name, code = ring.code,
    )
end

"""
    simplify_rings(rings; tolerance = 0.001) -> Vector{NamedTuple}

Simplify every ring in a collection.
"""
simplify_rings(rings; tolerance::Real = 0.001) =
    [simplify_ring(r; tolerance = tolerance) for r in rings]

# ==============================================================================
# Deduplication
# ==============================================================================

"""
    ring_signature(ring; digits = 6) -> Tuple

Coordinate-rounded identity of a ring, used to recognize duplicates that differ
only by floating-point noise. Segmentation, a rotated start point or reversed
orientation all change the signature and are not recognized as duplicates.
"""
function ring_signature(ring; digits::Int = 6)
    lons = [round(v; digits = digits) for v in ring.lons]
    lats = [round(v; digits = digits) for v in ring.lats]
    return (Tuple(lons), Tuple(lats))
end

"""
    merge_rings(collections...; digits = 6) -> Vector{NamedTuple}

Concatenate ring collections, dropping repeats (same rounded coordinates) and
keeping the first occurrence. Source order therefore decides which name a
duplicate keeps.
"""
function merge_rings(collections...; digits::Int = 6)
    seen = Set{Tuple}()
    out = NamedTuple[]
    for collection in collections
        for ring in collection
            sig = ring_signature(ring; digits = digits)
            sig in seen && continue
            push!(seen, sig)
            push!(out, ring)
        end
    end
    return out
end

# ==============================================================================
# Raster land mask
# ==============================================================================

"""
    land_mask(lons, lats, rings; closed_only = true) -> NamedTuple

Rasterize ring containment onto a coordinate grid.

Returns `(mask, lon, lat)` where `mask` is a `BitMatrix` indexed
`(lat, lon)` -- the same orientation as `Tethys.extract_marine_cells` -- and
`lon`/`lat` are the sorted axes it is indexed by. Only closed rings are tested;
open shoreline arcs cannot enclose area and are skipped rather than closed
implicitly. Ring bounding boxes restrict the ray-casting to the sub-grid each
ring can possibly cover.
"""
function land_mask(lons, lats, rings; closed_only::Bool = true)
    lon = sort(Float64.(collect(lons)))
    lat = sort(Float64.(collect(lats)))
    mask = falses(length(lat), length(lon))
    n_closed = 0
    for ring in rings
        if closed_only && !is_closed_ring(ring)
            continue
        end
        n_closed += 1
        b = ring_bounds(ring)
        i0 = searchsortedfirst(lon, b[1])
        i1 = searchsortedlast(lon, b[2])
        j0 = searchsortedfirst(lat, b[3])
        j1 = searchsortedlast(lat, b[4])
        (i0 > i1 || j0 > j1) && continue
        for j in j0:j1, i in i0:i1
            if !mask[j, i] && point_in_polygon(lon[i], lat[j], ring.lons, ring.lats)
                mask[j, i] = true
            end
        end
    end
    if closed_only && n_closed == 0 && !isempty(rings)
        @warn "land_mask: every ring is open, so no containment was tested; the " *
              "mask is all false. Close the rings or pass closed_only = false."
    end
    return (mask = mask, lon = lon, lat = lat)
end

"""
    land_fraction(lons, lats, rings; closed_only = true) -> Float64

Fraction of grid points enclosed by at least one ring.
"""
function land_fraction(lons, lats, rings; closed_only::Bool = true)
    result = land_mask(lons, lats, rings; closed_only = closed_only)
    return isempty(result.mask) ? 0.0 : mean(result.mask)
end

# ==============================================================================
# Distance to shore
# ==============================================================================

const EARTH_RADIUS_KM = 6371.0088

"""
    haversine_km(lon1, lat1, lon2, lat2) -> Float64

Great-circle distance in kilometres between two geographic points.
"""
function haversine_km(lon1, lat1, lon2, lat2)
    φ1 = deg2rad(lat1)
    φ2 = deg2rad(lat2)
    Δφ = deg2rad(lat2 - lat1)
    Δλ = deg2rad(lon2 - lon1)
    a = sin(Δφ / 2)^2 + cos(φ1) * cos(φ2) * sin(Δλ / 2)^2
    return 2 * EARTH_RADIUS_KM * asin(min(1.0, sqrt(a)))
end

"""
    _segment_distance_km(lon, lat, lon1, lat1, lon2, lat2) -> Float64

Approximate distance in kilometres from a point to a great-circle segment.
The projection parameter is computed in a local equirectangular frame centred
on the point and then evaluated with the haversine metric.
"""
function _segment_distance_km(lon, lat, lon1, lat1, lon2, lat2)
    kx = cosd((lat + lat1 + lat2) / 3)
    ax = (lon1 - lon) * kx
    ay = lat1 - lat
    bx = (lon2 - lon) * kx
    by = lat2 - lat
    dx = bx - ax
    dy = by - ay
    len2 = dx * dx + dy * dy
    t = len2 == 0.0 ? 0.0 : clamp(-(ax * dx + ay * dy) / len2, 0.0, 1.0)
    closest_lon = lon + (ax + t * dx) / max(kx, eps())
    closest_lat = lat + ay + t * dy
    return haversine_km(lon, lat, closest_lon, closest_lat)
end

"""
    nearest_coast_point(lon, lat, rings) -> NamedTuple

Closest point on any ring segment as `(lon, lat, distance_km)`. Ties keep the
first ring in collection order.
"""
function nearest_coast_point(lon::Real, lat::Real, rings)
    best = (lon = Float64(lon), lat = Float64(lat), distance_km = Inf)
    for ring in rings
        n = length(ring.lons)
        n < 2 && continue
        for i in 2:n
            d = _segment_distance_km(lon, lat, ring.lons[i - 1], ring.lats[i - 1],
                                    ring.lons[i], ring.lats[i])
            if d < best.distance_km
                # Re-evaluate the closest point at the winning segment.
                best = _closest_point_on_segment(
                    lon, lat, ring.lons[i - 1], ring.lats[i - 1],
                    ring.lons[i], ring.lats[i])
            end
        end
    end
    return best
end

"""
    _closest_point_on_segment(lon, lat, lon1, lat1, lon2, lat2) -> NamedTuple

Closest point and its distance on one segment, in the local tangent frame.
"""
function _closest_point_on_segment(lon, lat, lon1, lat1, lon2, lat2)
    kx = cosd((lat + lat1 + lat2) / 3)
    ax = (lon1 - lon) * kx
    ay = lat1 - lat
    bx = (lon2 - lon) * kx
    by = lat2 - lat
    dx = bx - ax
    dy = by - ay
    len2 = dx * dx + dy * dy
    t = len2 == 0.0 ? 0.0 : clamp(-(ax * dx + ay * dy) / len2, 0.0, 1.0)
    px = lon + (ax + t * dx) / max(kx, eps())
    py = lat + ay + t * dy
    return (lon = px, lat = py, distance_km = haversine_km(lon, lat, px, py))
end

"""
    distance_to_coast(lon, lat, rings; unit = :km) -> Float64

Distance from a point to the nearest shoreline in kilometres (`unit = :km`)
or metres (`unit = :m`).
"""
function distance_to_coast(lon::Real, lat::Real, rings; unit::Symbol = :km)
    d = nearest_coast_point(lon, lat, rings).distance_km
    unit === :km && return d
    unit === :m && return 1000.0 * d
    throw(ArgumentError("Unknown distance unit $(repr(unit)). Accepted: :km, :m."))
end

"""
    coastline_length_km(rings) -> Float64

Total great-circle length of all rings in kilometres.
"""
function coastline_length_km(rings)
    total = 0.0
    for ring in rings
        for i in 2:length(ring.lons)
            total += haversine_km(ring.lons[i - 1], ring.lats[i - 1],
                                  ring.lons[i], ring.lats[i])
        end
    end
    return total
end
