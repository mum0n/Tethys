"""
High-level API: loading datasets.
"""

export load_dataset, register_source_provider!, unregister_source_provider!,
       list_source_providers, close_dataset, infer_backend

# Global registry of source acquisition providers (e.g. :erddap, :copernicus, :open_meteo, :woa23)
const _SOURCE_PROVIDERS = Dict{Symbol, Function}()

"""
    register_source_provider!(scheme::Union{Symbol, AbstractString}, handler::Function)

Register an acquisition driver plugin for `load_dataset`. `handler` must accept
`(uri_or_urn::AbstractString; cache_dir, bounds, kwargs...)` and return a `TethysDataset`.
"""
function register_source_provider!(scheme::Union{Symbol, AbstractString}, handler::Function)
    _SOURCE_PROVIDERS[Symbol(scheme)] = handler
    return handler
end

"""
    unregister_source_provider!(scheme::Union{Symbol, AbstractString})

Unregister an acquisition provider plugin.
"""
function unregister_source_provider!(scheme::Union{Symbol, AbstractString})
    delete!(_SOURCE_PROVIDERS, Symbol(scheme))
    return nothing
end

"""
    list_source_providers() -> Vector{Symbol}

List registered source acquisition providers.
"""
list_source_providers() = sort!(collect(keys(_SOURCE_PROVIDERS)))

"""
    load_dataset(uri_or_urn::AbstractString; cache_dir=nothing, bounds=nothing,
                 force=false, backend=nothing, kwargs...) -> TethysDataset

Load a local dataset or acquire it through a registered source provider. Local paths
are opened with the backend inferred from their path or the explicit `backend`; provider
URIs (for example, `erddap://...`) are dispatched to the registered provider.

# Examples
```julia
ds = load_dataset("inputs/bathymetry.nc")
ds = load_dataset("erddap://ETOPO_2022_v1_15s";
                  bounds = ((-71.0, -53.0), (40.0, 48.5)))
```
"""
function load_dataset(
    uri_or_urn::AbstractString;
    cache_dir::Union{Nothing, AbstractString} = nothing,
    bounds = nothing,
    force::Bool = false,
    backend::Union{Symbol, TethysBackend, Nothing} = nothing,
    kwargs...
)
    local_path = isfile(uri_or_urn) || isdir(uri_or_urn)
    if local_path && !force
        be = resolve_backend(backend, uri_or_urn)
        return backend_open(be, uri_or_urn; kwargs...)
    end

    m = match(r"^([a-zA-Z0-9_-]+)://(.*)$", uri_or_urn)
    provider_key = m !== nothing ? Symbol(lowercase(m[1])) : Symbol(lowercase(uri_or_urn))
    if haskey(_SOURCE_PROVIDERS, provider_key)
        handler = _SOURCE_PROVIDERS[provider_key]
        if backend === nothing
            return handler(
                uri_or_urn;
                cache_dir = cache_dir,
                bounds = bounds,
                force = force,
                kwargs...
            )
        end
        return handler(
            uri_or_urn;
            cache_dir = cache_dir,
            bounds = bounds,
            force = force,
            backend = backend,
            kwargs...
        )
    end

    be = resolve_backend(backend, uri_or_urn)
    return backend_open(be, uri_or_urn; kwargs...)
end

"""
    close_dataset(dataset::TethysDataset) -> Nothing

Close a dataset and release resources.
"""
function close_dataset(dataset::TethysDataset)
    if dataset.backend !== nothing
        backend_close(dataset.backend, dataset)
    end
    return nothing
end