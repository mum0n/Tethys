"""
    regions.jl

Geographic window algebra shared by the repository, the source drivers, and
the assimilation pipeline. Regions are `(lon_min, lon_max, lat_min, lat_max)`
tuples in degrees.
"""

# ==============================================================================
# Construction and validation
# ==============================================================================

"""
    normalize_region(region) -> BathyRegion

Reorder the longitude and latitude pairs of `region` into ascending order and
return it as a `BathyRegion`. A degenerate axis (equal bounds) is an error: a
window with zero width or height contains no cells and silently produces an
empty product.

Longitudes are not wrapped: a window written as `(170, -170)` is reordered to
`(-170, 170)`, which spans 340° rather than the 20° across the antimeridian.
Windows crossing the antimeridian are not supported and must be split.
"""
function normalize_region(region)::BathyRegion
    length(region) == 4 || throw(ArgumentError(
        "A region must have four elements (lon_min, lon_max, lat_min, lat_max); " *
        "got $(length(region)): $(region)."))
    lon_lo, lon_hi = minmax(Float64(region[1]), Float64(region[2]))
    lat_lo, lat_hi = minmax(Float64(region[3]), Float64(region[4]))
    lon_lo == lon_hi && throw(ArgumentError(
        "Region longitude bounds are equal ($(lon_lo)); the window has zero width."))
    lat_lo == lat_hi && throw(ArgumentError(
        "Region latitude bounds are equal ($(lat_lo)); the window has zero height."))
    all(isfinite, (lon_lo, lon_hi, lat_lo, lat_hi)) || throw(ArgumentError(
        "Region bounds must be finite; got $(region)."))
    return (lon_lo, lon_hi, lat_lo, lat_hi)
end

"""
    region_contains(region, lon, lat) -> Bool

Whether the point `(lon, lat)` lies inside `region`, boundary inclusive.
"""
function region_contains(region::BathyRegion, lon::Real, lat::Real)::Bool
    return region[1] <= lon <= region[2] && region[3] <= lat <= region[4]
end

"""
    region_intersects(a, b) -> Bool

Whether two geographic windows overlap or touch.
"""
function region_intersects(a::BathyRegion, b::BathyRegion)::Bool
    return !(a[2] < b[1] || b[2] < a[1] || a[4] < b[3] || b[4] < a[3])
end

"""
    region_intersection(a, b) -> Union{BathyRegion, Nothing}

The positive-area overlap of two windows, or `nothing` when they are disjoint or
only touch. A zero-width or zero-height overlap is not returned, because every
other region entry point rejects degenerate windows.
"""
function region_intersection(a::BathyRegion, b::BathyRegion)
    region_intersects(a, b) || return nothing
    overlap = (max(a[1], b[1]), min(a[2], b[2]), max(a[3], b[3]), min(a[4], b[4]))
    (overlap[1] < overlap[2] && overlap[3] < overlap[4]) || return nothing
    return overlap
end

"""
    region_union(a, b) -> BathyRegion

The smallest window containing both inputs.
"""
region_union(a::BathyRegion, b::BathyRegion)::BathyRegion =
    (min(a[1], b[1]), max(a[2], b[2]), min(a[3], b[3]), max(a[4], b[4]))

"""
    region_center(region) -> (lon, lat)

Midpoint of a window.
"""
region_center(r::BathyRegion) = (0.5 * (r[1] + r[2]), 0.5 * (r[3] + r[4]))

"""
    region_area_deg2(region) -> Float64

Planar area of a window in square degrees.
"""
region_area_deg2(r::BathyRegion) = (r[2] - r[1]) * (r[4] - r[3])

"""
    region_contains_region(outer, inner) -> Bool

Whether `inner` lies entirely inside `outer`.
"""
region_contains_region(outer::BathyRegion, inner::BathyRegion)::Bool =
    outer[1] <= inner[1] && inner[2] <= outer[2] &&
    outer[3] <= inner[3] && inner[4] <= outer[4]

"""
    region_axes(region, resolution) -> (lon, lat)

Cell-centred coordinate vectors for a regular grid covering `region` at
`resolution` degrees. The end points are always included, so the actual spacing
is at most `resolution` (exactly it when the span is a multiple) and the whole
requested window is covered. The vectors always have at least two elements.
"""
function region_axes(region::BathyRegion, resolution::Real)
    resolution > 0 || throw(ArgumentError(
        "Grid resolution must be positive; got $(resolution)."))
    (region[2] - region[1]) >= resolution || throw(ArgumentError(
        "Region longitude span $(region[2] - region[1]) is smaller than the " *
        "resolution $(resolution); the grid would have one column."))
    (region[4] - region[3]) >= resolution || throw(ArgumentError(
        "Region latitude span $(region[4] - region[3]) is smaller than the " *
        "resolution $(resolution); the grid would have one row."))
    # `ceil`, not `round`: rounding down would give a spacing coarser than the
    # requested resolution, and the product would claim a resolution it does not have.
    n_lon = ceil(Int, (region[2] - region[1]) / resolution) + 1
    n_lat = ceil(Int, (region[4] - region[3]) / resolution) + 1
    return (collect(range(region[1], region[2]; length = n_lon)),
            collect(range(region[3], region[4]; length = n_lat)))
end

"""
    region_from_dataset(ds::TethysDataset) -> BathyRegion

The geographic window spanned by a dataset's `:lon` and `:lat` axes. A
one-dimensional product (a transect or a single station) yields a degenerate
window: the bounds are reported as they are rather than padded, since inventing
width would misstate the coverage.
"""
function region_from_dataset(ds::TethysDataset)::BathyRegion
    lons, _ = axis(ds, :lon)
    lats, _ = axis(ds, :lat)
    isempty(lons) && throw(ArgumentError("Dataset has an empty :lon axis."))
    isempty(lats) && throw(ArgumentError("Dataset has an empty :lat axis."))
    lon_lo, lon_hi = extrema(Float64.(lons))
    lat_lo, lat_hi = extrema(Float64.(lats))
    all(isfinite, (lon_lo, lon_hi, lat_lo, lat_hi)) || throw(ArgumentError(
        "Dataset axes contain non-finite coordinates."))
    return (lon_lo, lon_hi, lat_lo, lat_hi)
end

"""
    region_overlaps_dataset(region, ds) -> Bool

Whether a window overlaps the geographic extent of a dataset.
"""
region_overlaps_dataset(region::BathyRegion, ds::TethysDataset) =
    region_intersects(region, region_from_dataset(ds))
