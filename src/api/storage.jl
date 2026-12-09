"""
    storage.jl

Hierarchical analytical and trajectory storage abstraction for Tethys.

Provides a unified interface (`TethysStorage`) for managing multi-group, multi-dataset
scientific archives (such as simulation runs, particle trajectories, metrics,
and demographic connectivity matrices) across Zarr/NCZarr, NetCDF4 (`NCDatasets`),
GeoParquet/Parquet, and Apache Arrow IPC backends.
"""

using ..Types
using DataFrames
using Dates
import Arrow
import NCDatasets
import Zarr
import GeoInterface
import GeoParquet
import Parquet2
import TOML

export TethysStorage,
       open_tethys_storage,
       close_tethys_storage,
       create_storage_group,
       has_storage_group,
       write_storage_variable!,
       write_data,
       read_storage_variable,
       read_data,
       list_storage_variables,
       list_storage_groups,
       lakehouse_dir
"""
    TethysStorage

Abstract container representing a hierarchical analytical storage archive.
Supports Zarr multi-group stores and Parquet directory collections, with GeoParquet metadata for tables containing geometry.
"""
mutable struct TethysStorage
    uri::String
    backend::Symbol
    backend_obj::TethysBackend
    read_only::Bool
    handle::Any

    function TethysStorage(
        uri::AbstractString;
        backend::Union{Symbol, TethysBackend, Nothing} = nothing,
        read_only::Bool = false,
        create::Bool = true
    )
        resolved_be, be_obj = if backend isa TethysBackend
            be_sym = if backend isa NCDatasetsBackend
                backend.format == "nczarr" ? :nczarr : :ncdatasets
            else
                Symbol(lowercase(replace(string(nameof(typeof(backend))), "Backend" => "")))
            end
            (be_sym, backend)
        elseif backend isa Symbol
            (backend, get_backend(backend))
        else
            inferred = if endswith(lowercase(uri), ".parquet")
                :geoparquet
            elseif endswith(lowercase(uri), ".arrow") || endswith(lowercase(uri), ".feather")
                :arrow
            elseif startswith(lowercase(uri), "nczarr://")
                :nczarr
            elseif endswith(lowercase(uri), ".nc")
                :ncdatasets
            else
                :zarr
            end
            (inferred, get_backend(inferred))
        end

        caps = backend_capabilities(be_obj)
        if read_only && !caps.read
            error("Backend $(resolved_be) does not support reading.")
        end
        if !read_only && !caps.write
            error("Backend $(resolved_be) does not support writing.")
        end

        norm_path = if resolved_be == :zarr
            endswith(uri, ".zarr") ? String(uri) : String(uri) * ".zarr"
        elseif resolved_be == :nczarr
            clean_u = strip_scheme(uri)
            endswith(lowercase(clean_u), ".zarr") || endswith(lowercase(clean_u), ".nczarr") ?
                String(clean_u) : String(clean_u) * ".zarr"
        elseif resolved_be == :geoparquet
            endswith(uri, ".parquet") ? String(uri) : String(uri) * ".parquet"
        elseif resolved_be == :arrow
            (endswith(lowercase(uri), ".arrow") || endswith(lowercase(uri), ".feather")) ?
                String(uri) : String(uri) * ".arrow"
        elseif resolved_be == :ncdatasets
            endswith(lowercase(uri), ".nc") ? String(uri) : String(uri) * ".nc"
        else
            String(uri)
        end

        h = if resolved_be in (:zarr, :nczarr)
            _init_zarr_storage(norm_path, read_only, create)
        elseif resolved_be == :geoparquet || resolved_be == :arrow
            _init_parquet_storage(norm_path, read_only, create)
        elseif resolved_be == :ncdatasets
            _init_ncdatasets_storage(norm_path, read_only, create)
        else
            error("Unsupported storage backend: $(resolved_be). Supported: :zarr, :nczarr, :geoparquet, :arrow, :ncdatasets")
        end

        return new(norm_path, resolved_be, be_obj, read_only, h)
    end
end

backend_capabilities(storage::TethysStorage) = backend_capabilities(storage.backend_obj)

function _init_ncdatasets_storage(path::String, read_only::Bool, create::Bool)
    clean_p = strip_scheme(path)
    if read_only
        return NCDatasets.NCDataset(clean_p, "r"; format = :netcdf4)
    end
    if isfile(clean_p)
        return NCDatasets.NCDataset(clean_p, "a"; format = :netcdf4)
    else
        create && mkpath(dirname(clean_p))
        return NCDatasets.NCDataset(clean_p, "c"; format = :netcdf4)
    end
end

function _init_zarr_storage(path::String, read_only::Bool, create::Bool)
    if read_only
        return Zarr.zopen(path, "r")
    end
    if isdir(path) && isfile(joinpath(path, ".zgroup"))
        return Zarr.zopen(path, "w")
    else
        create || error("Zarr store '$(path)' does not exist and create=false.")
        mkpath(path)
        return Zarr.zgroup(path)
    end
end

mutable struct ParquetDirectoryHandle
    path::String
    read_only::Bool
end

function _init_parquet_storage(path::String, read_only::Bool, create::Bool)
    low = lowercase(path)
    base_dir = if isdir(path)
        path
    elseif endswith(low, ".parquet") || endswith(low, ".arrow") || endswith(low, ".feather")
        d = dirname(path)
        isempty(d) ? "." : d
    else
        path
    end
    if create && !read_only
        mkpath(base_dir)
    end
    return ParquetDirectoryHandle(path, read_only)
end

function _storage_tabular_path(storage::TethysStorage, var_path::AbstractString)::String
    isempty(var_path) && return storage.uri
    low = lowercase(var_path)
    if storage.backend == :geoparquet
        return endswith(low, ".parquet") ?
            joinpath(dirname(storage.uri), var_path) :
            joinpath(dirname(storage.uri), var_path * ".parquet")
    elseif storage.backend == :arrow
        return (endswith(low, ".arrow") || endswith(low, ".feather")) ?
            joinpath(dirname(storage.uri), var_path) :
            joinpath(dirname(storage.uri), var_path * ".arrow")
    else
        error("_storage_tabular_path called on non-tabular backend $(storage.backend)")
    end
end

"""
    open_tethys_storage(uri::AbstractString; backend=:auto, read_only=false, create=true) -> TethysStorage

Open or initialize a hierarchical storage container at `uri`.
"""
function open_tethys_storage(
    uri::AbstractString;
    backend::Union{Symbol, TethysBackend, Nothing} = nothing,
    read_only::Bool = false,
    create::Bool = true
)::TethysStorage
    return TethysStorage(uri; backend = backend, read_only = read_only, create = create)
end

"""
    close_tethys_storage(storage::TethysStorage) -> Nothing

Flush buffered data and release file locks.
"""
function close_tethys_storage(storage::TethysStorage)
    if storage.backend == :ncdatasets && storage.handle !== nothing
        close(storage.handle)
    end
    GC.gc()
    return nothing
end

"""
    create_storage_group(storage::TethysStorage, group_path::AbstractString)

Create a nested group hierarchy in the storage archive.
"""
function create_storage_group(storage::TethysStorage, group_path::AbstractString)
    if storage.backend in (:zarr, :nczarr)
        grp = storage.handle
        parts = split(replace(group_path, "\\" => "/"), "/")
        cur = grp
        for p in parts
            s = String(p)
            isempty(s) && continue
            cur = haskey(cur, s) ? cur[s] : Zarr.zgroup(cur, s)
        end
        return cur
    elseif storage.backend == :geoparquet || storage.backend == :arrow
        target_dir = joinpath(dirname(storage.uri), group_path)
        mkpath(target_dir)
        return target_dir
    elseif storage.backend == :ncdatasets
        parts = split(replace(group_path, "\\" => "/"), "/")
        cur = storage.handle
        for p in parts
            s = String(p)
            isempty(s) && continue
            cur = haskey(cur.group, s) ? cur.group[s] : NCDatasets.defGroup(cur, s)
        end
        return cur
    end
end

"""
    has_storage_group(storage::TethysStorage, group_path::AbstractString) -> Bool
"""
function has_storage_group(storage::TethysStorage, group_path::AbstractString)::Bool
    if storage.backend in (:zarr, :nczarr)
        return _storage_zarr_group(storage, group_path) !== nothing
    elseif storage.backend == :geoparquet || storage.backend == :arrow
        target_dir = joinpath(dirname(storage.uri), group_path)
        return isdir(target_dir)
    elseif storage.backend == :ncdatasets
        return _storage_nc_group(storage, group_path) !== nothing
    end
    return false
end

"""
    write_storage_variable!(storage::TethysStorage, var_path::AbstractString, data; kwargs...)

Write an array, vector, or table into `storage` at `var_path`. Tabular TethysStorage uses GeoParquet when a geometry column is present and Zstd-compressed Parquet otherwise.
"""
function write_storage_variable!(
    storage::TethysStorage,
    var_path::AbstractString,
    data;
    chunks = nothing,
    compressor = nothing
)
    storage.read_only && error("Cannot write to read-only TethysStorage at $(storage.uri)")

    if storage.backend in (:zarr, :nczarr)
        norm = replace(var_path, "\\" => "/")
        parts = split(norm, "/")
        var_name = String(last(parts))
        parent_group = storage.handle
        if length(parts) > 1
            for p in parts[1:end-1]
                s = String(p)
                isempty(s) && continue
                parent_group = haskey(parent_group, s) ?
                    parent_group[s] : Zarr.zgroup(parent_group, s)
            end
        end

        if haskey(parent_group, var_name)
            parent_group[var_name][:] = data
        else
            c_size = isnothing(chunks) ? size(data) : chunks
            comp = if !isnothing(compressor)
                compressor
            elseif eltype(data) <: AbstractString
                Zarr.ZstdCompressor(; level = 7)
            else
                Zarr.BloscCompressor(; cname = "zstd", clevel = 7, shuffle = 1)
            end
            kw = Dict{Symbol, Any}(:chunks => c_size, :compressor => comp)
            arr = Zarr.zcreate(
                eltype(data), parent_group, var_name, size(data)...;
                kw...
            )
            arr[:] = data
        end
        return nothing
    elseif storage.backend == :geoparquet
        target_file = _storage_tabular_path(storage, var_path)
        mkpath(dirname(target_file))
        df = data isa DataFrame ? data : DataFrame(value = vec(data))
        if _has_geometry_column(df)
            GeoParquet.write(target_file, df; compression_codec = :zstd)
        else
            Parquet2.writefile(target_file, df; compression_codec = :zstd)
        end
        return nothing
    elseif storage.backend == :arrow
        target_file = _storage_tabular_path(storage, var_path)
        mkpath(dirname(target_file))
        if data isa DataFrame
            Arrow.write(target_file, data)
        elseif data isa AbstractArray && ndims(data) > 1
            _save_nested_arrow(target_file, Dict("__tethys_array__" => data); overwrite = true)
        else
            Arrow.write(target_file, DataFrame(value = vec(data)))
        end
        return nothing
    elseif storage.backend == :ncdatasets
        data isa DataFrame && error(
            "NetCDF TethysStorage does not support heterogeneous DataFrame writes; " *
            "use :geoparquet or :arrow for tabular data."
        )
        norm = replace(var_path, "\\" => "/")
        parts = split(norm, "/")
        var_name = String(last(parts))
        parent_group = storage.handle
        if length(parts) > 1
            for p in parts[1:end-1]
                s = String(p)
                isempty(s) && continue
                parent_group = haskey(parent_group.group, s) ?
                    parent_group.group[s] : NCDatasets.defGroup(parent_group, s)
            end
        end
        arr_data = Array(data)
        dim_names = ntuple(i -> "$(var_name)_dim_$(i)", ndims(arr_data))
        for (i, dname) in enumerate(dim_names)
            if !haskey(parent_group.dim, dname)
                NCDatasets.defDim(parent_group, dname, size(arr_data, i))
            end
        end
        if haskey(parent_group, var_name)
            parent_group[var_name][:] = arr_data
        else
            nc_comp_kw = eltype(arr_data) <: Number ? (; shuffle = true, deflatelevel = 7) : (;)
            NCDatasets.defVar(parent_group, var_name, arr_data, dim_names; nc_comp_kw...)
        end
        return nothing
    end
end

function write_storage_variable!(
    storage::TethysStorage,
    var_path::AbstractString,
    ds::TethysDataset;
    kwargs...
)
    storage.read_only && error("Cannot write to read-only TethysStorage at $(storage.uri)")
    if storage.backend in (:zarr, :nczarr)
        grp_path = isempty(var_path) ? storage.uri : joinpath(storage.uri, String(var_path))
        backend_write(storage.backend_obj, grp_path, ds; overwrite = true, kwargs...)
        if isempty(var_path)
            storage.handle = _init_zarr_storage(storage.uri, storage.read_only, true)
        end
        return nothing
    elseif storage.backend == :ncdatasets
        grp = isempty(var_path) ? storage.handle : create_storage_group(storage, var_path)
        _write_nc_dataset!(grp, ds)
        return nothing
    elseif storage.backend == :arrow || storage.backend == :geoparquet
        target_file = _storage_tabular_path(storage, var_path)
        mkpath(dirname(target_file))
        save_dataset(target_file, ds; backend = storage.backend, overwrite = true)
        return nothing
    else
        error("write_storage_variable! for TethysDataset is not supported on backend $(storage.backend)")
    end
end

"""
    write_data(
        storage::TethysStorage,
        group_path::AbstractString,
        data;
        kwargs...
    )
    write_data(storage::TethysStorage, data; kwargs...)

Write a `TethysDataset`, nested container (`AbstractDict`, `NamedTuple`, `DataFrame`),
or array into `group_path` inside `storage`, or at the storage root when `group_path`
is empty. Symmetric counterpart to [`read_data`](@ref).
"""
function write_data(
    storage::TethysStorage,
    group_path::AbstractString,
    data;
    kwargs...
)
    storage.read_only && error("Cannot write to read-only TethysStorage at $(storage.uri)")
    if data isa TethysDataset
        return write_storage_variable!(storage, group_path, data; kwargs...)
    elseif data isa AbstractDict || data isa NamedTuple
        if storage.backend in (:zarr, :nczarr)
            grp_path = isempty(group_path) ? storage.uri : joinpath(storage.uri, String(group_path))
            _save_nested_zarr(grp_path, data; overwrite = true)
            if isempty(group_path)
                storage.handle = _init_zarr_storage(storage.uri, storage.read_only, true)
            end
            return nothing
        elseif storage.backend == :arrow
            target_file = _storage_tabular_path(storage, group_path)
            _save_nested_arrow(target_file, data; overwrite = true)
            return nothing
        else
            error("write_data for nested $(typeof(data)) is not supported on backend $(storage.backend); use :zarr or :arrow.")
        end
    else
        return write_storage_variable!(storage, group_path, data; kwargs...)
    end
end

write_data(
    storage::TethysStorage,
    data;
    kwargs...
) = write_data(storage, "", data; kwargs...)

"""
    read_data(storage::TethysStorage, group_path::AbstractString = "")

Read a `TethysDataset` or nested container (`Dict`, `NamedTuple`, `DataFrame`, etc.)
from `group_path` inside `storage`.
"""
function read_data(
    storage::TethysStorage,
    group_path::AbstractString = ""
)
    if storage.backend in (:zarr, :nczarr)
        grp_path = isempty(group_path) ? storage.uri : joinpath(storage.uri, String(group_path))
        return read_data(grp_path; backend = :zarr)
    elseif storage.backend == :ncdatasets
        grp = isempty(group_path) ? storage.handle : _storage_nc_group(storage, group_path)
        grp === nothing && error("Group '$(group_path)' not found in NetCDF storage")
        var_names = collect(keys(grp))
        dim_names = collect(keys(grp.dim))
        dims = Dict{Symbol, Dimension}()
        coords = Dict{Symbol, TethysArray}()
        for dname in dim_names
            canon = standardize_dimension_name(Symbol(dname))
            sz = grp.dim[dname]
            c_vals = haskey(grp, dname) ? _read_coord(grp[dname], dname) : nothing
            c_units = haskey(grp, dname) ? get(grp[dname].attrib, "units", nothing) : nothing
            d_obj = Dimension(name = canon, size = sz, coords = c_vals, units = c_units)
            dims[canon] = d_obj
            if c_vals !== nothing
                coords[canon] = TethysArray(c_vals; dims = [d_obj])
            end
        end
        variables = Dict{String, TethysArray}()
        for vname in var_names
            vname in dim_names && continue
            v = grp[vname]
            arr = _read_data(v)
            v_dims = _dims_for(size(arr), v, dims)
            v_attrs = Dict{String, Any}(string(k) => val for (k, val) in v.attrib)
            variables[string(vname)] = TethysArray(arr; dims = collect(Dimension, v_dims), attrs = v_attrs)
        end
        g_attrs = Dict{String, Any}(string(k) => val for (k, val) in grp.attrib)
        crs = _dataset_crs(grp)
        return TethysDataset(variables, coords, dims, crs, g_attrs, nothing, string(group_path))
    elseif storage.backend == :arrow || storage.backend == :geoparquet
        target_file = _storage_tabular_path(storage, group_path)
        return read_data(target_file; backend = storage.backend)
    else
        error("read_data is not supported on backend $(storage.backend)")
    end
end

write_storage_variable!(
    storage::TethysStorage,
    group::AbstractString,
    var_name::AbstractString,
    data;
    kwargs...
) = write_storage_variable!(
    storage,
    isempty(group) ? String(var_name) : joinpath(String(group), String(var_name)),
    data;
    kwargs...
)

"""
    _storage_zarr_group(storage, group_path) -> Union{Zarr.ZGroup, Nothing}

Walk to `group_path` from the store's root, creating nothing, and return the group there, or
`nothing` when any component of the path is absent. The two listing functions share it because
the walk is one decision spelled two ways otherwise, and `create_storage_group` and
`has_storage_group` each carry their own copy of the same steps.
"""
function _storage_zarr_group(storage::TethysStorage, group_path::AbstractString)
    cur = storage.handle
    for p in split(replace(group_path, "\\" => "/"), "/")
        s = String(p)
        isempty(s) && continue
        haskey(cur, s) || return nothing
        cur = cur[s]
    end
    return cur
end

"""
    list_storage_groups(storage::TethysStorage; group_path::AbstractString = "") -> Vector{String}

Return the sorted group names one level below `group_path` (or at the store root when
`group_path` is empty).
"""
function _storage_nc_group(storage::TethysStorage, group_path::AbstractString)
    cur = storage.handle
    for p in split(replace(group_path, "\\" => "/"), "/")
        s = String(p)
        isempty(s) && continue
        haskey(cur.group, s) || return nothing
        cur = cur.group[s]
    end
    return cur
end

function list_storage_groups(storage::TethysStorage; group_path::AbstractString = "")
    if storage.backend in (:zarr, :nczarr)
        grp = _storage_zarr_group(storage, group_path)
        grp === nothing && return String[]      # a path that is not there has no groups
        return sort(String.(collect(keys(grp.groups))))
    elseif storage.backend == :geoparquet || storage.backend == :arrow
        # A group is a directory under the storage root; a nested path is relative to it.
        base = isempty(group_path) ? dirname(storage.uri) :
               joinpath(dirname(storage.uri), group_path)
        isdir(base) || return String[]
        return sort([String(d) for d in readdir(base) if isdir(joinpath(base, d))])
    elseif storage.backend == :ncdatasets
        grp = _storage_nc_group(storage, group_path)
        grp === nothing && return String[]
        return sort(String.(collect(keys(grp.group))))
    end
    return String[]
end

"""
    list_storage_variables(storage::TethysStorage; group::AbstractString = "") -> Vector{String}

The variable names written directly inside `group`, sorted, without the path prefix. An empty
`group` asks about the store's root. A variable in a nested group is listed by naming that group.
"""
function list_storage_variables(storage::TethysStorage; group::AbstractString = "")
    if storage.backend in (:zarr, :nczarr)
        grp = _storage_zarr_group(storage, group)
        grp === nothing && return String[]      # a path that is not there has no variables
        return sort(String.(collect(keys(grp.arrays))))
    elseif storage.backend == :geoparquet
        base = isempty(group) ? dirname(storage.uri) :
               joinpath(dirname(storage.uri), group)
        isdir(base) || return String[]
        return sort([String(replace(f, ".parquet" => "")) for f in readdir(base)
                     if f isa String && endswith(String(f), ".parquet")])
    elseif storage.backend == :arrow
        base = isempty(group) ? dirname(storage.uri) :
               joinpath(dirname(storage.uri), group)
        isdir(base) || return String[]
        return sort([String(replace(replace(f, ".arrow" => ""), ".feather" => ""))
                     for f in readdir(base)
                     if f isa String && (endswith(lowercase(String(f)), ".arrow") ||
                                         endswith(lowercase(String(f)), ".feather"))])
    elseif storage.backend == :ncdatasets
        grp = _storage_nc_group(storage, group)
        grp === nothing && return String[]
        return sort(String.(collect(keys(grp))))
    end
    return String[]
end

"""
    read_storage_variable(storage::TethysStorage, var_path::AbstractString)

Read an array or tabular dataset from `storage` at `var_path`.
"""
function read_storage_variable(storage::TethysStorage, var_path::AbstractString)
    if storage.backend in (:zarr, :nczarr)
        parts = split(replace(var_path, "\\" => "/"), "/")
        cur = storage.handle
        for p in parts
            s = String(p)
            isempty(s) && continue
            cur = cur[s]
        end
        # `cur[:]` flattens a multi-dimensional array to a vector. Index by range per axis
        # instead: a 7x5 field read back as 35 numbers has lost the shape that was written,
        # and the caller cannot tell that from the values.
        return cur[ntuple(i -> 1:size(cur, i), ndims(cur))...]
    elseif storage.backend == :geoparquet
        target_file = _storage_tabular_path(storage, var_path)
        isfile(target_file) || error("Variable file not found at $(target_file)")
        parquet = Parquet2.Dataset(target_file)
        is_geo = try
            GeoParquet.is_valid(parquet)
        finally
            close(parquet)
        end
        if is_geo
            return GeoParquet.read(target_file)
        end
        parquet_tbl = Parquet2.Dataset(target_file)
        try
            return DataFrame(parquet_tbl; copycols = true)
        finally
            close(parquet_tbl)
        end
    elseif storage.backend == :arrow
        target_file = _storage_tabular_path(storage, var_path)
        isfile(target_file) || error("Variable file not found at $(target_file)")
        tbl = Arrow.Table(read(target_file))
        meta = Arrow.getmetadata(tbl)
        if meta !== nothing && haskey(meta, "_tethys_nested_kind")
            res = _load_nested_arrow(target_file)
            return res isa AbstractDict && haskey(res, "__tethys_array__") ?
                res["__tethys_array__"] : res
        end
        return DataFrame(tbl; copycols = true)
    elseif storage.backend == :ncdatasets
        parts = split(replace(var_path, "\\" => "/"), "/")
        var_name = String(last(parts))
        grp = length(parts) > 1 ? _storage_nc_group(storage, join(parts[1:end-1], "/")) : storage.handle
        grp === nothing && error("Group not found for variable '$(var_path)'")
        haskey(grp, var_name) || error("Variable '$(var_path)' not found in NetCDF storage")
        return Array(grp[var_name])
    end
end

read_storage_variable(
    storage::TethysStorage,
    group::AbstractString,
    var_name::AbstractString
) = read_storage_variable(
    storage,
    isempty(group) ? String(var_name) : joinpath(String(group), String(var_name))
)

"""
    lakehouse_dir(subpaths...; create::Bool=false) -> String

Resolve the canonical root directory of the shared data lakehouse across all
projects. There is a single source of truth: the sibling workspace directory
`projects/lakehouse` (relative to this package). No environment variables,
`LocalPreferences.toml`, or user config files are consulted.

If `subpaths` are provided, they are concatenated to the resolved root using
`joinpath` (e.g. `lakehouse_dir("TethysFlow", "scotian_shelf")`).
When `create=true`, any missing intermediate directories are created on disk.
"""
function lakehouse_dir(subpaths...; create::Bool = false)::String
    # Single source of truth: the shared sibling workspace lakehouse.
    # No environment variables, LocalPreferences, or user config files are
    # consulted — `projects/lakehouse` (relative to this package) is the root.
    root = normpath(joinpath(@__DIR__, "..", "..", "..", "lakehouse"))
    target = isempty(subpaths) ? root : joinpath(root, subpaths...)
    if create && !isdir(target)
        mkpath(target)
    end
    return normpath(target)
end

"""
    project_lakehouse_path(path::AbstractString, project_root::AbstractString) -> String

Resolve a configured output path against a *project root* rather than the current working
directory. All lakehouse references resolve canonically to the shared sibling workspace
lakehouse:

- `../lakehouse/...` -> resolves relative to `project_root` into the sibling `../lakehouse`
- `lakehouse/...`    -> resolved to the shared sibling `../lakehouse/...`

An absolute path is returned unchanged. A relative path that does not name a lakehouse
(e.g. `outputs/run`) is anchored to `project_root`.

# Inputs
- `path`: The configured path, relative or absolute.
- `project_root`: The root of the project the path belongs to.

# Outputs
An absolute normalized path.
"""
function project_lakehouse_path(path::AbstractString, project_root::AbstractString)::String
    isabspath(path) && return normpath(path)

    root = normpath(project_root)
    cleaned = normpath(path)

    # Lakehouse paths always resolve to the shared sibling workspace lakehouse:
    # `lakehouse/...` or `../lakehouse/...` -> `projects/lakehouse/...`
    if startswith(cleaned, "lakehouse")
        return normpath(joinpath(root, "..", cleaned))
    end

    return normpath(joinpath(root, path))
end

