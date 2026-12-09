"""
    nested.jl

Open-format serialization for complex/nested lists, ragged arrays, tables, and
hierarchical scientific containers via Hierarchical Zarr and Apache Arrow IPC.
"""

using Arrow
using DataFrames
using Dates
using GeoInterface
using Zarr

const _Tables = DataFrames.Tables

export write_data, read_data

function _parse_dim_type(s::AbstractString)::DimensionType
    s == "DIM_SPATIAL" && return DIM_SPATIAL
    s == "DIM_TEMPORAL" && return DIM_TEMPORAL
    s == "DIM_PARAMETRIC" && return DIM_PARAMETRIC
    return DIM_GENERIC
end

function _encode_tethys_dataset(ds::TethysDataset)
    dims_dict = Dict{String, Any}()
    for (k, d) in pairs(ds.dims)
        dims_dict[string(k)] = Dict{String, Any}(
            "name" => string(d.name),
            "size" => d.size,
            "coords" => d.coords === nothing ? nothing : collect(d.coords),
            "units" => d.units,
            "standard_name" => d.standard_name,
            "dim_type" => string(d.dim_type),
            "calendar" => d.calendar,
            "is_unlimited" => d.is_unlimited
        )
    end
    encode_array(ga) = Dict{String, Any}(
        "data" => Array(ga.data),
        "dims" => [string(d.name) for d in ga.dims],
        "crs" => coordinate_system_attributes(ga.crs),
        "attrs" => ga.attrs
    )
    return Dict{String, Any}(
        "__tethys_type__" => "TethysDataset",
        "dims" => dims_dict,
        "coords" => Dict{String, Any}(string(k) => encode_array(ga) for (k, ga) in pairs(ds.coords)),
        "variables" => Dict{String, Any}(string(k) => encode_array(ga) for (k, ga) in pairs(ds.variables)),
        "crs" => coordinate_system_attributes(ds.crs),
        "attrs" => ds.attrs,
        "source" => ds.source
    )
end

function _decode_tethys_dataset(d::AbstractDict)::TethysDataset
    dims_map = Dict{Symbol, Dimension}()
    for (k, v) in d["dims"]
        dims_map[Symbol(k)] = Dimension(
            name = Symbol(v["name"]),
            size = v["size"],
            coords = v["coords"],
            units = v["units"],
            standard_name = v["standard_name"],
            dim_type = _parse_dim_type(string(v["dim_type"])),
            calendar = v["calendar"],
            is_unlimited = Bool(v["is_unlimited"])
        )
    end
    decode_array(entry) = begin
        arr = entry["data"]
        dnames = entry["dims"]
        dim_vec = Dimension[
            haskey(dims_map, Symbol(dn)) ? dims_map[Symbol(dn)] :
            Dimension(name = Symbol(dn), size = size(arr, i))
            for (i, dn) in enumerate(dnames)
        ]
        TethysArray(
            arr,
            Tuple(dim_vec),
            CoordinateSystem(entry["crs"]),
            Dict{String, Any}(string(k) => v for (k, v) in entry["attrs"])
        )
    end
    coords_map = Dict{Symbol, TethysArray}(
        Symbol(k) => decode_array(v) for (k, v) in d["coords"]
    )
    vars_map = Dict{String, TethysArray}(
        string(k) => decode_array(v) for (k, v) in d["variables"]
    )
    attrs_map = Dict{String, Any}(string(k) => v for (k, v) in d["attrs"])
    return TethysDataset(;
        variables = vars_map,
        coords = coords_map,
        dims = dims_map,
        crs = CoordinateSystem(d["crs"]),
        attrs = attrs_map,
        source = string(get(d, "source", ""))
    )
end

function _has_geometry_column(df::DataFrame)::Bool
    gcols = GeoInterface.geometrycolumns(df)
    gcols = gcols isa Symbol ? (gcols,) : gcols
    return any(gcols) do gc
        col = Symbol(gc)
        col in propertynames(df) || return false
        vals = skipmissing(df[!, col])
        first_val = iterate(vals)
        first_val !== nothing && GeoInterface.isgeometry(first_val[1])
    end
end

function _has_explicit_backend_hint(uri::AbstractString)::Bool
    low = lowercase(strip(uri))
    contains(low, "://") && return true
    for ext in (".zarr", ".nc", ".nczarr", ".arrow", ".feather", ".parquet")
        endswith(low, ext) && return true
    end
    return false
end

function _optimal_backend_for_data(uri::AbstractString, data, backend)
    if backend !== nothing
        return (resolve_backend(backend, uri), String(uri))
    end
    if _has_explicit_backend_hint(uri)
        return (resolve_backend(nothing, uri), String(uri))
    end
    if data isa DataFrame
        return (get_backend(:arrow), String(uri) * ".arrow")
    end
    return (get_backend(:zarr), String(uri) * ".zarr")
end

"""
    write_data(uri::AbstractString, data; backend=nothing, overwrite=false, kwargs...)

Persist any supported data structure (`TethysDataset`, `AbstractDict`, `NamedTuple`,
`DataFrame`, N-D `Array`, or ragged `Vector{Vector{<:Real}}`) to `uri`.

When `backend` is omitted and `uri` has no explicit extension or scheme, the optimal
backend is selected automatically from `data`: `:arrow` for `DataFrame`s (flat or ragged,
preserving `DataFrame` round-trip symmetry), and `:zarr` for `TethysDataset`, nested
trees, and N-D arrays. Explicit `.parquet` URIs or `backend = :geoparquet` route
`DataFrame`s to GeoParquet (when geometry columns are present) or Zstd-compressed Parquet.
"""
function write_data(
    uri::AbstractString,
    data;
    backend::Union{Symbol, TethysBackend, Nothing} = nothing,
    overwrite::Bool = false,
    kwargs...
)
    be, target_uri = _optimal_backend_for_data(uri, data, backend)
    path = strip_scheme(target_uri)
    if data isa TethysDataset
        if be isa ArrowBackend
            _save_nested_arrow(path, _encode_tethys_dataset(data); overwrite = overwrite)
        else
            save_dataset(target_uri, data; backend = be, overwrite = overwrite, kwargs...)
        end
        return target_uri
    elseif be isa ZarrBackend
        payload = data isa AbstractArray ? Dict{String, Any}("__tethys_array__" => data) : data
        comp = get(kwargs, :compressor, Zarr.BloscCompressor(; cname = "zstd", clevel = 7, shuffle = 1))
        _save_nested_zarr(path, payload; overwrite = overwrite, compressor = comp)
        return target_uri
    elseif be isa ArrowBackend
        payload = data isa AbstractArray ? Dict{String, Any}("__tethys_array__" => data) : data
        _save_nested_arrow(path, payload; overwrite = overwrite)
        return target_uri
    elseif be isa GeoParquetBackend && data isa DataFrame
        if isfile(path) && !overwrite
            error("Parquet file '$(path)' exists. Pass overwrite=true to replace it.")
        end
        mkpath(dirname(path))
        if _has_geometry_column(data)
            GeoParquet.write(path, data; compression_codec = :zstd)
        else
            Parquet2.writefile(path, data; compression_codec = :zstd)
        end
        return target_uri
    else
        error("write_data does not support $(typeof(data)) with backend $(typeof(be)).")
    end
end

"""
    read_data(uri::AbstractString; backend=nothing, kwargs...)

Load a dataset or nested container from `uri`, automatically detecting whether the stored
artifact is a `TethysDataset`, nested `Dict{String, Any}`, `NamedTuple`, `DataFrame`,
N-D `Array`, or ragged `Vector{Vector{T}}`.
"""
function read_data(
    uri::AbstractString;
    backend::Union{Symbol, TethysBackend, Nothing} = nothing,
    kwargs...
)
    target_uri = String(uri)
    if backend === nothing && !_has_explicit_backend_hint(target_uri) && !ispath(target_uri)
        for ext in (".zarr", ".arrow", ".parquet", ".nc", ".nczarr", ".feather")
            cand = target_uri * ext
            if ispath(cand)
                target_uri = cand
                break
            end
        end
    end
    be = resolve_backend(backend, target_uri)
    path = strip_scheme(target_uri)
    if be isa ZarrBackend
        isdir(path) || error("Cannot open Zarr store '$(path)': directory does not exist.")
        root = Zarr.zopen(path, "r")
        if haskey(root.attrs, "_tethys_kind")
            res = _read_zarr_group(root)
            if res isa AbstractDict && get(res, "__tethys_type__", nothing) == "TethysDataset"
                return _decode_tethys_dataset(res)
            elseif res isa AbstractDict && haskey(res, "__tethys_array__") && length(res) == 1
                return res["__tethys_array__"]
            end
            return res
        end
        return load_dataset(target_uri; backend = be, kwargs...)
    elseif be isa ArrowBackend
        isfile(path) || error("Cannot open Arrow file '$(path)': file does not exist.")
        tbl = Arrow.Table(read(path))
        meta = Arrow.getmetadata(tbl)
        if meta !== nothing && haskey(meta, "_tethys_nested_kind")
            res = _load_nested_arrow(path)
            if res isa AbstractDict && get(res, "__tethys_type__", nothing) == "TethysDataset"
                return _decode_tethys_dataset(res)
            elseif res isa AbstractDict && haskey(res, "__tethys_array__") && length(res) == 1
                return res["__tethys_array__"]
            end
            return res
        end
        return load_dataset(target_uri; backend = be, kwargs...)
    else
        return load_dataset(target_uri; backend = be, kwargs...)
    end
end

# ==============================================================================
# Hierarchical Zarr Implementation
# ==============================================================================

function _encode_zarr_scalar(v)
    if v === nothing
        return (nothing, "nothing")
    elseif v isa Bool
        return (v, "bool")
    elseif v isa Integer
        return (Int64(v), "int64")
    elseif v isa AbstractFloat
        if isnan(v)
            return ("NaN", "float64_special")
        elseif isinf(v)
            return (v > 0 ? "Inf" : "-Inf", "float64_special")
        end
        return (Float64(v), "float64")
    elseif v isa Symbol
        return (String(v), "symbol")
    elseif v isa Date
        return (Dates.format(v, dateformat"yyyy-mm-dd"), "date")
    elseif v isa DateTime
        return (Dates.format(v, dateformat"yyyy-mm-ddTHH:MM:SS.sss"), "datetime")
    elseif v isa AbstractString
        return (String(v), "string")
    else
        return (string(v), "string")
    end
end

function _decode_zarr_scalar(val, kind::String)
    kind == "nothing" && return nothing
    kind == "bool" && return Bool(val)
    kind == "int64" && return Int64(val)
    kind == "float64" && return Float64(val)
    kind == "float64_special" && return parse(Float64, String(val))
    kind == "symbol" && return Symbol(val)
    kind == "date" && return Date(String(val), dateformat"yyyy-mm-dd")
    kind == "datetime" && return DateTime(String(val), dateformat"yyyy-mm-ddTHH:MM:SS.sss")
    return String(val)
end

function _is_scalar_leaf(v)
    return v === nothing || v isa Bool || v isa Real || v isa Symbol ||
           v isa Date || v isa DateTime || v isa AbstractString
end

function _prepare_zarr_attrs(kv_pairs, base_attrs::Dict{String, Any})
    attrs = copy(base_attrs)
    scalars = Dict{String, Any}()
    scalar_types = Dict{String, String}()
    string_vecs = Dict{String, Vector{String}}()
    children = Pair{String, Any}[]

    for (k, v) in kv_pairs
        sk = string(k)
        if _is_scalar_leaf(v)
            enc, kind = _encode_zarr_scalar(v)
            scalars[sk] = enc
            scalar_types[sk] = kind
        elseif v isa AbstractVector{<:AbstractString}
            string_vecs[sk] = String.(v)
        else
            push!(children, sk => v)
        end
    end

    !isempty(scalars) && (attrs["_scalars"] = scalars; attrs["_scalar_types"] = scalar_types)
    !isempty(string_vecs) && (attrs["_string_vectors"] = string_vecs)
    return attrs, children
end

const _MAX_NESTED_CHUNK_ELEMS = 16_777_216

function _nested_zarr_chunks(sz::Tuple)
    isempty(sz) && return ()
    prod(sz) <= _MAX_NESTED_CHUNK_ELEMS && return sz
    n = length(sz)
    if n == 1
        return (min(sz[1], _MAX_NESTED_CHUNK_ELEMS),)
    elseif n == 2
        c1 = min(sz[1], 10_000)
        c2 = clamp(fld(_MAX_NESTED_CHUNK_ELEMS, max(1, c1)), 1, sz[2])
        return (c1, c2)
    else
        return default_chunks(sz)
    end
end

function _write_zarr_node!(
    parent::Zarr.ZGroup,
    key::String,
    val;
    compressor = Zarr.BloscCompressor(; cname = "zstd", clevel = 7, shuffle = 1)
)
    if val isa AbstractDict
        attrs, children = _prepare_zarr_attrs(pairs(val), Dict{String, Any}("_tethys_kind" => "dict"))
        grp = Zarr.zgroup(parent, key; attrs = attrs)
        for (ck, cv) in children
            _write_zarr_node!(grp, ck, cv; compressor = compressor)
        end
    elseif val isa NamedTuple
        attrs, children = _prepare_zarr_attrs(
            pairs(val),
            Dict{String, Any}(
                "_tethys_kind" => "namedtuple",
                "_field_order" => String.(collect(keys(val))),
            )
        )
        grp = Zarr.zgroup(parent, key; attrs = attrs)
        for (ck, cv) in children
            _write_zarr_node!(grp, ck, cv; compressor = compressor)
        end
    elseif val isa DataFrame
        cols = String.(names(val))
        attrs, children = _prepare_zarr_attrs(
            (c => val[!, c] for c in cols),
            Dict{String, Any}("_tethys_kind" => "table", "_columns" => cols)
        )
        grp = Zarr.zgroup(parent, key; attrs = attrs)
        for (ck, cv) in children
            _write_zarr_node!(grp, ck, cv; compressor = compressor)
        end
    elseif val isa AbstractVector && !isempty(val) && all(x -> x isa AbstractVector && eltype(x) <: Real, val)
        T = promote_type((eltype(x) for x in val)...)
        T == Any && (T = Float64)
        indptr = Vector{Int64}(undef, length(val) + 1)
        indptr[1] = 1
        total = 0
        for (i, sub) in enumerate(val)
            total += length(sub)
            indptr[i + 1] = total + 1
        end
        flat = Vector{T}(undef, total)
        pos = 1
        for sub in val
            n = length(sub)
            if n > 0
                flat[pos:(pos + n - 1)] .= T.(sub)
                pos += n
            end
        end
        attrs = Dict{String, Any}("_tethys_kind" => "ragged_csr")
        total == 0 && (attrs["_empty_eltype"] = string(T))
        grp = Zarr.zgroup(parent, key; attrs = attrs)
        z_ptr = Zarr.zcreate(
            Int64, grp, "indptr", length(indptr);
            chunks = _nested_zarr_chunks(size(indptr)), compressor = compressor
        )
        z_ptr[:] = indptr
        if total > 0
            z_val = Zarr.zcreate(
                T, grp, "values", total;
                chunks = _nested_zarr_chunks(size(flat)), compressor = compressor
            )
            z_val[:] = flat
        end
    elseif val isa AbstractArray{Symbol} || val isa AbstractArray{<:AbstractString}
        arr = Array(val)
        kind_tag = val isa AbstractArray{Symbol} ? "symbol_array" : "string_array"
        str_arr = String.(arr)
        uniq = unique(str_arr)
        idx_map = Dict{String, Int32}(s => Int32(i) for (i, s) in enumerate(uniq))
        codes = Int32[idx_map[s] for s in str_arr]
        grp = Zarr.zgroup(
            parent,
            key;
            attrs = Dict{String, Any}(
                "_tethys_kind" => kind_tag,
                "_palette" => uniq,
            )
        )
        if !isempty(codes)
            z = Zarr.zcreate(
                Int32, grp, "codes", size(codes)...;
                chunks = _nested_zarr_chunks(size(codes)), compressor = compressor
            )
            z[ntuple(_ -> :, ndims(codes))...] = codes
        else
            grp.attrs["_empty_shape"] = collect(Int64, size(codes))
        end
    elseif val isa AbstractArray{<:Real} || val isa AbstractArray{Bool}
        arr = Array(val)
        if isempty(arr)
            Zarr.zgroup(
                parent,
                key;
                attrs = Dict{String, Any}(
                    "_tethys_kind" => "empty_array",
                    "_eltype" => string(eltype(arr)),
                    "_shape" => collect(Int64, size(arr)),
                )
            )
        else
            T = eltype(arr)
            z = Zarr.zcreate(
                T, parent, key, size(arr)...;
                chunks = _nested_zarr_chunks(size(arr)), compressor = compressor
            )
            z[ntuple(_ -> :, ndims(arr))...] = arr
        end
    elseif val isa AbstractArray{Missing}
        Zarr.zgroup(
            parent,
            key;
            attrs = Dict{String, Any}(
                "_tethys_kind" => "all_missing_array",
                "_shape" => collect(Int64, size(val)),
            )
        )
    elseif val isa AbstractArray && Missing <: eltype(val) &&
           nonmissingtype(eltype(val)) <: Union{Real, Bool, AbstractString, Symbol}
        S = nonmissingtype(eltype(val))
        mask = reshape(Bool[ismissing(x) for x in val], size(val))
        dense = if S <: AbstractString
            reshape(String[ismissing(x) ? "" : String(x) for x in val], size(val))
        elseif S === Symbol
            reshape(Symbol[ismissing(x) ? Symbol("") : x for x in val], size(val))
        elseif S === Bool
            reshape(Bool[ismissing(x) ? false : x for x in val], size(val))
        else
            S_out = isconcretetype(S) ? S : Float64
            reshape(S_out[ismissing(x) ? zero(S_out) : S_out(x) for x in val], size(val))
        end
        grp = Zarr.zgroup(
            parent,
            key;
            attrs = Dict{String, Any}("_tethys_kind" => "nullable_array")
        )
        _write_zarr_node!(grp, "mask", mask; compressor = compressor)
        _write_zarr_node!(grp, "data", dense; compressor = compressor)
    else
        error("Unsupported value type $(typeof(val)) for key '$(key)' in Hierarchical Zarr.")
    end
end

function _save_nested_zarr(
    path::String,
    data;
    overwrite::Bool = false,
    compressor = Zarr.BloscCompressor(; cname = "zstd", clevel = 7, shuffle = 1)
)
    if ispath(path)
        overwrite || error("Zarr store '$(path)' exists. Pass overwrite=true to replace it.")
        rm(path; recursive = true, force = true)
    end
    mkpath(dirname(path))

    if data isa AbstractDict
        attrs, children = _prepare_zarr_attrs(pairs(data), Dict{String, Any}("_tethys_kind" => "dict"))
    elseif data isa NamedTuple
        attrs, children = _prepare_zarr_attrs(
            pairs(data),
            Dict{String, Any}(
                "_tethys_kind" => "namedtuple",
                "_field_order" => String.(collect(keys(data))),
            )
        )
    elseif data isa DataFrame
        cols = String.(names(data))
        attrs, children = _prepare_zarr_attrs(
            (c => data[!, c] for c in cols),
            Dict{String, Any}("_tethys_kind" => "table", "_columns" => cols)
        )
    else
        error("write_data(:zarr) expects AbstractDict, NamedTuple, or DataFrame; got $(typeof(data)).")
    end

    root = Zarr.zgroup(path; attrs = attrs)
    for (ck, cv) in children
        _write_zarr_node!(root, ck, cv; compressor = compressor)
    end
    return path
end

function _read_zarr_group(grp::Zarr.ZGroup)
    kind = get(grp.attrs, "_tethys_kind", "dict")

    if kind == "ragged_csr"
        indptr = Vector{Int64}(grp["indptr"][:])
        n = length(indptr) - 1
        if haskey(grp.arrays, "values")
            vals = collect(grp["values"][:])
            T = eltype(vals)
            out = Vector{Vector{T}}(undef, n)
            for i in 1:n
                out[i] = vals[indptr[i]:(indptr[i + 1] - 1)]
            end
            return out
        else
            return [Float64[] for _ in 1:n]
        end
    elseif kind == "symbol_array" || kind == "string_array"
        raw_pal = String.(grp.attrs["_palette"])
        palette = kind == "symbol_array" ? Symbol.(raw_pal) : raw_pal
        if haskey(grp.arrays, "codes")
            codes = Array(grp["codes"])
            return map(i -> palette[i], codes)
        else
            shp = Tuple(Int.(grp.attrs["_empty_shape"]))
            T = kind == "symbol_array" ? Symbol : String
            return Array{T}(undef, shp)
        end
    elseif kind == "empty_array"
        el_str = String(grp.attrs["_eltype"])
        shp = Tuple(Int.(grp.attrs["_shape"]))
        T = el_str == "Bool" ? Bool :
            el_str == "Int32" ? Int32 :
            el_str == "Int64" ? Int64 :
            el_str == "Float32" ? Float32 : Float64
        return Array{T}(undef, shp)
    elseif kind == "all_missing_array"
        shp = Tuple(Int.(grp.attrs["_shape"]))
        return fill(missing, shp)
    elseif kind == "nullable_array"
        mask = haskey(grp.arrays, "mask") ? Array(grp["mask"]) :
               _read_zarr_group(grp.groups["mask"])
        data = haskey(grp.arrays, "data") ? Array(grp["data"]) :
               _read_zarr_group(grp.groups["data"])
        T = eltype(data)
        out = Array{Union{Missing, T}}(undef, size(data))
        for i in eachindex(data)
            out[i] = mask[i] ? missing : data[i]
        end
        return out
    end

    result = Dict{String, Any}()
    if haskey(grp.attrs, "_scalars")
        scalars = grp.attrs["_scalars"]
        types = grp.attrs["_scalar_types"]
        for (k, v) in scalars
            result[string(k)] = _decode_zarr_scalar(v, string(types[k]))
        end
    end
    if haskey(grp.attrs, "_string_vectors")
        for (k, v) in grp.attrs["_string_vectors"]
            result[string(k)] = String.(v)
        end
    end
    for (k, arr) in grp.arrays
        result[string(k)] = Array(arr)
    end
    for (k, sub) in grp.groups
        result[string(k)] = _read_zarr_group(sub)
    end

    if kind == "table"
        cols = String.(grp.attrs["_columns"])
        df = DataFrame()
        for c in cols
            df[!, c] = result[c]
        end
        return df
    elseif kind == "namedtuple"
        ks = if haskey(grp.attrs, "_field_order")
            Tuple(Symbol.(String.(grp.attrs["_field_order"])))
        else
            Tuple(Symbol.(sort!(collect(keys(result)))))
        end
        vs = Tuple(result[string(k)] for k in ks)
        return NamedTuple{ks}(vs)
    end
    return result
end

function _load_nested_zarr(path::String)
    isdir(path) || error("Cannot open Zarr store '$(path)': directory does not exist.")
    root = Zarr.zopen(path, "r")
    return _read_zarr_group(root)
end

# ==============================================================================
# Apache Arrow IPC Implementation
# ==============================================================================

function _pack_arrow_value(v)
    if v isa AbstractDict
        ks = sort!(collect(keys(v)); by = string)
        syms = Tuple(Symbol.(ks))
        vals = Tuple(_pack_arrow_value(v[k]) for k in ks)
        return (tethys_kind = "dict", payload = NamedTuple{syms}(vals))
    elseif v isa NamedTuple
        ks = keys(v)
        vals = Tuple(_pack_arrow_value(v[k]) for k in ks)
        return (tethys_kind = "namedtuple", payload = NamedTuple{ks}(vals))
    elseif v isa DataFrame
        cols = String.(names(v))
        syms = Tuple(Symbol.(cols))
        vals = Tuple([_pack_arrow_value(x) for x in v[!, c]] for c in cols)
        return (tethys_kind = "table", payload = NamedTuple{syms}(vals))
    elseif v isa AbstractArray{Symbol}
        arr = Array(v)
        return (tethys_kind = "symbol_array", data = String.(vec(arr)), shape = collect(Int64, size(arr)))
    elseif v isa AbstractArray{<:AbstractString} && ndims(v) > 1
        arr = Array(v)
        return (tethys_kind = "string_array", data = String.(vec(arr)), shape = collect(Int64, size(arr)))
    elseif v isa AbstractArray{<:Real} && ndims(v) > 1
        arr = Array(v)
        return (tethys_kind = "ndarray", data = vec(arr), shape = collect(Int64, size(arr)))
    elseif v isa Symbol
        return (tethys_kind = "symbol", value = String(v))
    elseif v === nothing
        return (tethys_kind = "nothing", value = missing)
    else
        return v
    end
end

function _unpack_arrow_value(v)
    if v isa NamedTuple && haskey(v, :tethys_kind)
        k = v.tethys_kind
        if k == "dict"
            out = Dict{String, Any}()
            for (fk, fv) in pairs(v.payload)
                out[string(fk)] = _unpack_arrow_value(fv)
            end
            return out
        elseif k == "namedtuple"
            ks = keys(v.payload)
            vs = Tuple(_unpack_arrow_value(v.payload[fk]) for fk in ks)
            return NamedTuple{ks}(vs)
        elseif k == "table"
            df = DataFrame()
            for (fk, fv) in pairs(v.payload)
                df[!, string(fk)] = [_unpack_arrow_value(x) for x in fv]
            end
            return df
        elseif k == "symbol_array"
            return reshape(Symbol.(v.data), Tuple(Int.(v.shape)))
        elseif k == "string_array"
            return reshape(String.(v.data), Tuple(Int.(v.shape)))
        elseif k == "ndarray"
            return reshape(collect(v.data), Tuple(Int.(v.shape)))
        elseif k == "symbol"
            return Symbol(v.value)
        elseif k == "nothing"
            return nothing
        end
    elseif v isa AbstractVector
        # Materialize Arrow views into standard Julia Vectors
        return [_unpack_arrow_value(x) for x in v]
    elseif v isa NamedTuple
        ks = keys(v)
        vs = Tuple(_unpack_arrow_value(v[fk]) for fk in ks)
        return NamedTuple{ks}(vs)
    end
    return v
end

function _save_nested_arrow(path::String, data; overwrite::Bool = false)
    if isfile(path)
        overwrite || error("Arrow file '$(path)' exists. Pass overwrite=true to replace it.")
    end
    mkpath(dirname(path))

    if data isa DataFrame || _Tables.istable(data)
        Arrow.write(path, data; metadata = ["_tethys_nested_kind" => "table"])
    elseif data isa AbstractDict || data isa NamedTuple
        kind = data isa NamedTuple ? "namedtuple" : "dict"
        ks = sort!(collect(keys(data)); by = string)
        syms = Tuple(Symbol.(ks))
        cols = Tuple([_pack_arrow_value(data[k])] for k in ks)
        tbl = NamedTuple{syms}(cols)
        Arrow.write(path, tbl; metadata = ["_tethys_nested_kind" => kind])
    else
        error("write_data(:arrow) expects DataFrame, Tables.jl table, AbstractDict, or " *
              "NamedTuple; got $(typeof(data)).")
    end
    return path
end

function _load_nested_arrow(path::String)
    isfile(path) || error("Cannot open Arrow file '$(path)': file does not exist.")
    tbl = Arrow.Table(read(path))
    meta = Arrow.getmetadata(tbl)
    kind = meta === nothing ? "table" : get(meta, "_tethys_nested_kind", "table")

    if kind == "table"
        df = DataFrame(tbl; copycols = true)
        for col in names(df)
            v = df[!, col]
            if eltype(v) <: AbstractVector || eltype(v) <: NamedTuple
                df[!, col] = [_unpack_arrow_value(x) for x in v]
            end
        end
        return df
    elseif kind == "dict"
        out = Dict{String, Any}()
        for col in _Tables.columnnames(tbl)
            out[string(col)] = _unpack_arrow_value(_Tables.getcolumn(tbl, col)[1])
        end
        return out
    elseif kind == "namedtuple"
        ks = Tuple(_Tables.columnnames(tbl))
        vs = Tuple(_unpack_arrow_value(_Tables.getcolumn(tbl, col)[1]) for col in ks)
        return NamedTuple{ks}(vs)
    else
        error("Unknown Arrow nested kind: $(kind)")
    end
end
