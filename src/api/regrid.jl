"""
High-level API: regridding.
"""

export regrid_dataset, regrid_dataset_regular

"""
    regrid_dataset(ds::TethysDataset, target_grid::TethysDataset; method::Symbol=:bilinear, vars::Vector{String}=String[]) -> TethysDataset

Regrid dataset to a target grid.

# Arguments
- `ds`: Source dataset
- `target_grid`: Dataset defining target coordinates
- `method`: Interpolation method (`:bilinear`, `:nearest`)
- `vars`: Variables to regrid (empty = all data variables)

# Returns
Regridded `TethysDataset`.

# Examples
```julia
ds_regrid = regrid_dataset(ds, target_grid)
ds_regrid = regrid_dataset(ds, target_grid, method=:nearest, vars=["temperature"])
```
"""
function regrid_dataset(ds::TethysDataset, target_grid::TethysDataset; method::Symbol=:bilinear, vars::Vector{String}=String[])
    return regrid(ds, target_grid; method=method, vars=vars)
end


# Convenience: regrid to regular lat/lon grid
"""
    regrid_dataset_regular(ds::TethysDataset; lon::AbstractVector, lat::AbstractVector, depth::AbstractVector=Float64[], method::Symbol=:bilinear) -> TethysDataset

Regrid to a regular lat/lon/depth grid.
"""
function regrid_dataset_regular(ds::TethysDataset; lon::AbstractVector, lat::AbstractVector, depth::AbstractVector=Float64[], method::Symbol=:bilinear)
    # Build target grid dataset
    coords = Dict{Symbol, TethysArray}()
    dims = Dict{Symbol, Dimension}()
    
    lon_dim = Dimension(name=:lon, size=length(lon), coords=lon, units="degrees_east")
    lat_dim = Dimension(name=:lat, size=length(lat), coords=lat, units="degrees_north")
    target_crs = CoordinateSystem(crs = "EPSG:4326")
    coords[:lon] = TethysArray(lon, (lon_dim,), target_crs, Dict{String, Any}())
    coords[:lat] = TethysArray(lat, (lat_dim,), target_crs, Dict{String, Any}())
    dims[:lon] = lon_dim
    dims[:lat] = lat_dim
    
    if !isempty(depth)
        dep_dim = Dimension(name=:depth, size=length(depth), coords=depth, units="meters", standard_name="depth")
        coords[:depth] = TethysArray(depth, (dep_dim,), target_crs, Dict{String, Any}())
        dims[:depth] = dep_dim
    end
    
    target = TethysDataset(Dict{String, TethysArray}(), coords, dims, target_crs, Dict{String, Any}(), ds.backend, "regular_grid")
    
    return regrid_dataset(ds, target; method=method)
end