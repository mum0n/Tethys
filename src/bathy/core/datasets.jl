"""
    datasets.jl

Construction and inspection helpers for the canonical TethysBathy datasets:
a gridded elevation field on `:lon`/`:lat` axes, or a coastline table on a
`:points` axis.
"""

"""
    elevation_dataset(elevation, lon, lat; crs = "EPSG:4326",
                      varname = "elevation", attrs = Dict{String, Any}()) -> TethysDataset

Wrap a 2-D elevation array with `(lon, lat)` ordering into the canonical
bathymetry container: one `Float64` variable over `:lon` and `:lat`
`DIM_SPATIAL` dimensions, a geographic coordinate system, and elevation in
metres (positive up; the sea floor is negative).

`size(elevation)` must equal `(length(lon), length(lat))`; a mismatch is an
error naming both shapes rather than a silent transpose.
"""
function elevation_dataset(
    elevation::AbstractMatrix,
    lon::AbstractVector,
    lat::AbstractVector;
    crs::AbstractString = "EPSG:4326",
    varname::AbstractString = "elevation",
    attrs = Dict{String, Any}(),
)
    size(elevation) == (length(lon), length(lat)) || throw(ArgumentError(
        "Elevation grid $(size(elevation)) must have shape (lon, lat) = " *
        "($(length(lon)), $(length(lat)))."))
    coord = CoordinateSystem(crs = String(crs))
    d_lon = Dimension(name = :lon, size = length(lon), coords = collect(Float64, lon),
                      units = "degrees_east", standard_name = "longitude",
                      dim_type = DIM_SPATIAL)
    d_lat = Dimension(name = :lat, size = length(lat), coords = collect(Float64, lat),
                      units = "degrees_north", standard_name = "latitude",
                      dim_type = DIM_SPATIAL)
    merged_attrs = Dict{String, Any}(
        "units" => "m",
        "long_name" => "Sea floor elevation (positive up)",
        "positive" => "up",
    )
    for (k, v) in attrs
        merged_attrs[String(k)] = v
    end
    variable = TethysArray(
        Array{Float64}(elevation), (d_lon, d_lat), coord,
        Dict{String, Any}("units" => "m", "positive" => "up"),
    )
    return TethysDataset(
        variables = Dict{String, TethysArray}(String(varname) => variable),
        coords = Dict{Symbol, TethysArray}(
            :lon => TethysArray(collect(Float64, lon); dims = [d_lon]),
            :lat => TethysArray(collect(Float64, lat); dims = [d_lat]),
        ),
        dims = Dict{Symbol, Dimension}(:lon => d_lon, :lat => d_lat),
        crs = coord,
        attrs = merged_attrs,
    )
end

"""
    dataset_elevation(ds; varname = "elevation") -> (elevation, lon, lat)

Read a bathymetry dataset as an `(lon, lat)`-ordered `Float64` matrix with its
coordinate vectors. Dispatch goes through `TethysClimateData.bathymetry_arrays`, so the
accepted elevation spellings and orientation checks are the same as in the
rest of the ecosystem.
"""
function dataset_elevation(ds::TethysDataset; varname::AbstractString = "elevation")
    arrays = bathymetry_arrays(ds; varname = varname)
    return (arrays.elevation, Float64.(arrays.lon), Float64.(arrays.lat))
end

"""
    dataset_resolution(ds) -> Union{Float64, Nothing}

Median spacing of the `:lon` axis in degrees, or `nothing` when the axis has
fewer than two distinct values.
"""
function dataset_resolution(ds::TethysDataset)
    lons, _ = axis(ds, :lon)
    length(lons) < 2 && return nothing
    gaps = diff(sort(Float64.(lons)))
    gaps = filter(>(0.0), gaps)
    return isempty(gaps) ? nothing : median(gaps)
end

"""
    is_coastline_dataset(ds) -> Bool

Whether a dataset is a coastline table, recognized by a `geometry` variable
over a `:points` axis.
"""
is_coastline_dataset(ds::TethysDataset) =
    haskey(ds.variables, "geometry") && haskey(ds.dims, :points)

"""
    dataset_variables(ds) -> Vector{String}

Sorted variable names of a dataset.
"""
dataset_variables(ds::TethysDataset) = sort!(collect(keys(ds.variables)))
