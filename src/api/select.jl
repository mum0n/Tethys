"""
High-level API: nearest-coordinate selection.
"""

export tethys_nearest


"""
    tethys_nearest(ds::TethysDataset; lon, lat, depth=nothing, time=nothing) -> TethysDataset

Select the dataset at the point nearest the given coordinates.

Dimensions the dataset does not have are ignored rather than defaulted to zero: `depth`
and `time` are omitted unless passed.
"""
function tethys_nearest(ds::TethysDataset; lon, lat, depth = nothing, time = nothing)
    kwargs = Dict{Symbol, Any}(:lon => lon, :lat => lat)
    depth === nothing || (kwargs[:depth] = depth)
    time === nothing || (kwargs[:time] = time)
    return slice_dataset(ds; kwargs...)
end
