"""
    arrow_backend.jl

Apache Arrow IPC storage backend for tabular, ragged-list, and nested datasets.
"""

using Arrow
using DataFrames

struct ArrowBackend <: TethysBackend end

function backend_capabilities(::ArrowBackend)
    BackendCapabilities(
        read = true,
        write = true,
        lazy = false,
        chunked = false,
        compression = true
    )
end

"""
    backend_create(backend::ArrowBackend, uri, dims; kwargs...)

Arrow IPC files are single-file self-describing tables; `backend_write` creates
the file directly.
"""
backend_create(backend::ArrowBackend, uri::AbstractString,
               dims::Dict{Symbol, Dimension}; kwargs...) = backend

backend_close(backend::ArrowBackend, ds::TethysDataset; kwargs...) = nothing

function _arrow_coordinate_system(meta)::CoordinateSystem
    isnothing(meta) && return CoordinateSystem()
    attrs = Dict{String, Any}()
    for (k, v) in pairs(meta)
        attrs[string(k)] = v
    end
    return CoordinateSystem(attrs)
end

function backend_open(backend::ArrowBackend, uri::AbstractString; kwargs...)
    path = strip_scheme(uri)
    isfile(path) || error("Cannot open Arrow file '$(uri)': file does not exist.")

    # Read bytes into memory so Windows does not hold an mmap handle open.
    tbl = Arrow.Table(read(path))
    df = DataFrame(tbl; copycols = true)
    n_rows = nrow(df)
    n_rows > 0 || error("Cannot open Arrow file '$(uri)': the table is empty.")

    meta = Arrow.getmetadata(tbl)
    crs = _arrow_coordinate_system(meta)
    attrs = Dict{String, Any}()
    if meta !== nothing
        for (k, v) in pairs(meta)
            sk = string(k)
            sk in ("crs", "crs_wkt", "proj4", "epsg_code", "spatial_ref", "wkt") && continue
            attrs[sk] = v
        end
    end

    points_dim = Dimension(name = :points, size = n_rows, coords = nothing)
    dims = Dict{Symbol, Dimension}(:points => points_dim)
    coords = Dict{Symbol, TethysArray}()

    for (cand, canon, units) in (
        ("lon", :lon, "degrees_east"),
        ("longitude", :lon, "degrees_east"),
        ("lat", :lat, "degrees_north"),
        ("latitude", :lat, "degrees_north")
    )
        if hasproperty(df, Symbol(cand)) && !haskey(coords, canon)
            col_vals = df[!, cand]
            if eltype(col_vals) <: Real
                vals = Float64.(col_vals)
                d = Dimension(
                    name = canon,
                    size = n_rows,
                    coords = vals,
                    units = units,
                    dim_type = DIM_SPATIAL
                )
                dims[canon] = d
                coords[canon] = TethysArray(vals, (points_dim,), crs, Dict{String, Any}())
            end
        end
    end

    vars = Dict{String, TethysArray}()
    for col in names(df)
        vars[col] = TethysArray(collect(df[!, col]), (points_dim,), crs, Dict{String, Any}())
    end

    return TethysDataset(vars, coords, dims, crs, attrs, backend, path)
end

function backend_write(backend::ArrowBackend, uri::AbstractString,
                       ds::TethysDataset; kwargs...)
    path = strip_scheme(uri)
    if isfile(path) && !get(kwargs, :overwrite, false)
        error("Arrow file '$(uri)' exists. Pass overwrite=true to replace it.")
    end

    columns = Dict{String, Vector}()
    for (name, ga) in ds.variables
        if ndims(ga) == 0
            columns[name] = [ga.data[]]
        elseif ndims(ga) == 1
            columns[name] = collect(vec(ga.data))
        else
            error("Variable '$name' has $(ndims(ga)) dimensions; ArrowBackend " *
                  "requires 1-D columns for TethysDataset. Use write_data for N-D trees.")
        end
    end
    isempty(columns) && error("Cannot write an Arrow file from a dataset with no variables.")

    lengths = unique(length.(values(columns)))
    length(lengths) == 1 || error(
        "Cannot write an Arrow file: columns have different lengths $(lengths)."
    )

    df = DataFrame()
    for n in sort!(collect(keys(columns)))
        df[!, n] = columns[n]
    end

    meta_pairs = Pair{String, String}[]
    for (k, v) in coordinate_system_attributes(ds.crs)
        push!(meta_pairs, string(k) => string(v))
    end
    for (k, v) in ds.attrs
        push!(meta_pairs, string(k) => string(v))
    end

    mkpath(dirname(path))
    Arrow.write(path, df; metadata = isempty(meta_pairs) ? nothing : meta_pairs)
    return ds
end
