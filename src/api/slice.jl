"""
High-level API: dataset slicing.
"""

export slice_dataset, slice_dataset_indices, slice_dataset_bbox

"""
    slice_dataset(data::TethysDataset; kwargs...) -> TethysDataset

Return a subset of `data` selected by coordinate range, coordinate list, or single value.
See `Operations.slice` for the keyword contract: a `(min, max)` pair selects a
range, a vector selects those coordinates, and a single value selects a point and drops
the dimension.

`backend` is accepted and ignored: slicing is a generic coordinate operation and runs the
same way for every backend. It is retained so callers do not have to special-case a
dataset they happened to load from Zarr.
"""
function slice_dataset(data::TethysDataset; backend = nothing, kwargs...)
    return slice(data; kwargs...)
end






"""
    slice_dataset_bbox(ds::TethysDataset; lon_range=nothing, lat_range=nothing, depth_range=nothing, time_range=nothing, backend=nothing) -> TethysDataset

Slice to a geographic bounding box given in degrees.

A range is applied only when the dataset has that dimension, so a 2-D bathymetry set can
be sliced with the same keyword list as a 4-D temperature set. Ranges outside the
dataset's extent snap inward, never silently expanding it.
"""
function slice_dataset_bbox(ds::TethysDataset; lon_range = nothing, lat_range = nothing,
                       depth_range = nothing, time_range = nothing, backend = nothing)
    kwargs = Dict{Symbol, Any}()
    for (dim, rng) in ((:lon, lon_range), (:lat, lat_range), (:depth, depth_range),
                       (:time, time_range))
        if rng === nothing
            continue
        end
        if !haskey(ds.dims, dim)
            continue     # the dataset has no such axis; nothing to bound
        end
        kwargs[dim] = rng
    end
    isempty(kwargs) && error(
        "slice_dataset_bbox got no range that applies to this dataset. Dimensions present: " *
        "$(sort(collect(keys(ds.dims)))).")
    return slice_dataset(ds; backend = backend, kwargs...)
end

"""
    slice_dataset_indices(ds::TethysDataset, coord::Symbol, indices::Vector{Int}) -> TethysDataset

Subset to explicit integer indices along `coord`, in the given order. The indices are
translated to coordinate values, so the result keeps working for every later operation
that selects by coordinate.
"""
function slice_dataset_indices(ds::TethysDataset, coord::Symbol, indices::Vector{Int})
    haskey(ds.coords, coord) || error(
        "Cannot subset by :$coord: the dataset has no such coordinate. Coordinates: " *
        "$(sort(collect(keys(ds.coords)))).")
    isempty(indices) && error("slice_dataset_indices needs at least one index.")
    c = vec(ds.coords[coord].data)
    all(i -> 1 <= i <= length(c), indices) ||
        error("Indices out of range for :$coord (1..$(length(c))).")
    # Selecting by coordinate value keeps the order and any duplicates of `indices`.
    return slice_dataset(ds; coord => c[indices])
end
