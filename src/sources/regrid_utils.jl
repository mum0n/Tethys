# ==============================================================================
# regrid_utils.jl -- Slicing helpers for fetched datasets
# ==============================================================================

"""
    slice_bathymetry(ds::GeoDataset; lon_range, lat_range) -> GeoDataset

Slice a bathymetry GeoDataset to a geographic bounding box.

# Inputs
- `ds`: Source bathymetry `GeoDataset`.
- `lon_range`: Tuple of `(min_lon, max_lon)` in degrees east.
- `lat_range`: Tuple of `(min_lat, max_lat)` in degrees north.

# Outputs
- Sliced `GeoDataset`.
"""
function slice_bathymetry(
    ds::GeoDataset;
    lon_range::Tuple{Real, Real} = (-180.0, 180.0),
    lat_range::Tuple{Real, Real} = (-90.0, 90.0)
)
    return slice_dataset(ds; lon = lon_range, lat = lat_range)
end

"""
    slice_wind(ds::GeoDataset; lon_range, lat_range, time_range=nothing) -> GeoDataset

Slice a wind GeoDataset spatially and optionally temporally.

# Inputs
- `ds`: Source wind `GeoDataset`.
- `lon_range`: Tuple of `(min_lon, max_lon)` in degrees east.
- `lat_range`: Tuple of `(min_lat, max_lat)` in degrees north.
- `time_range`: Optional tuple of `(min_time, max_time)`.

# Outputs
- Sliced `GeoDataset`.
"""
function slice_wind(
    ds::GeoDataset;
    lon_range::Tuple{Real, Real} = (-180.0, 180.0),
    lat_range::Tuple{Real, Real} = (-90.0, 90.0),
    time_range::Union{Nothing, Tuple{Real, Real}} = nothing
)
    if isnothing(time_range)
        return slice_dataset(ds; lon = lon_range, lat = lat_range)
    else
        return slice_dataset(ds; lon = lon_range, lat = lat_range, time = time_range)
    end
end

"""
    extract_grid_coordinates(ds::GeoDataset) -> NamedTuple

Extract 1D coordinate vectors (`lons`, `lats`, `depths`) from a `GeoDataset`.

# Inputs
- `ds`: Input `GeoDataset` containing coordinate axes.

# Outputs
- `NamedTuple` with fields `(lons, lats, depths)`.
"""
function extract_grid_coordinates(ds::GeoDataset)
    # Coordinate axes are required; missing axes will raise informative exceptions.
    lons, _ = axis(ds, :lon)
    lats, _ = axis(ds, :lat)
    depths, _ = axis(ds, :depth)

    return (lons = lons, lats = lats, depths = depths)
end
