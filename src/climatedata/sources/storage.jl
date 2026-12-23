# ==============================================================================
#  storage.jl -- where assimilated data goes, and it is the user's to change
# ==============================================================================
#
#  Every product Tethys assimilates -- bathymetry, coastline, winds, WOA23,
#  boundary physics, tides -- is kept in ONE central, shared registry rather than in
#  each run's private `outputs/<scenario>/inputs/`. A dataset is fetched once per
#  machine and reused across scenarios, regions and halves, which is the whole point
#  of a lakehouse.
#
#  The location is not a constant buried in code. It is read at call time from
#  `default_storage.toml` beside this package (`TethysClimateData/default_storage.toml`),
#  so an operator relocates the registry by editing one file -- no recompile, no
#  environment variables. Read at call time (not baked into the precompiled image) is
#  what makes a user edit take effect on the next assimilation.
# ==============================================================================

"""
    storage_file_path() -> String

Path to the user-editable configuration at the Tethys package root, so the
error message can name it.
"""
storage_file_path() = joinpath(Base.pkgdir(@__MODULE__), "default_storage.toml")

"""
    storage_config() -> Dict{String, Any}

The parsed assimilation-storage configuration from `default_storage.toml` at the
Tethys package root. Throws `ArgumentError` if the file is missing, unparseable, or
lacks `[storage]`.
"""
function storage_config()::Dict{String, Any}
    path = storage_file_path()
    isfile(path) || throw(ArgumentError(
        "Storage configuration file not found: $path. " *
        "Create it (see the template shipped with Tethys) to declare store_root."
    ))
    parsed = try
        TOML.parsefile(path)
    catch e
        throw(ArgumentError("Failed to parse storage configuration $path: $e"))
    end
    haskey(parsed, "storage") || throw(ArgumentError(
        "Storage configuration $path is missing the [storage] table."
    ))
    return parsed["storage"]::Dict{String, Any}
end

"""
    store_root() -> String

The central registry every assimilated product lives under. Configured by
`default_storage.toml [storage] store_root`, resolved relative to the
Tethys package directory (so a relative value is stable regardless of the
caller's working directory). Defaults to `../lakehouse/Tethys`, which from this package
is the workspace's `projects/lakehouse/Tethys`.
"""
function store_root()::String
    path = storage_file_path()
    isfile(path) || return lakehouse_dir("Tethys")
    cfg = storage_config()
    haskey(cfg, "store_root") || return lakehouse_dir("Tethys")
    root = String(cfg["store_root"])
    isempty(root) && throw(ArgumentError(
        "[storage].store_root must not be empty in $(path)."
    ))
    lowercase(strip(root)) == "default" && return lakehouse_dir("Tethys")
    if isabspath(root)
        return root
    end
    base = dirname(abspath(path))
    return normpath(joinpath(base, root))
end

"""
    store_path(source::AbstractString) -> String

The pre-medallion directory for one source inside the registry, `<store>/<source>`
(e.g. `store_path("etopo")`, `store_path("woa23")`).

This is a compatibility view for callers and legacy caches that still use a flat
per-source directory. New products are placed by the manifest's `resolved_cache_path`
(and its `tier_path` view) under `<store>/<tier>/...`, with the raw/discretized/modelled
vocabulary.
"""
store_path(source::AbstractString) = joinpath(store_root(), source)

"""
    storage_option(name::AbstractString, default::Bool) -> Bool

A boolean assimilation option from `default_storage.toml`, with a default when unset
(e.g. `verify_checksum`). Returns `default` if the key is missing.
"""
function storage_option(name::AbstractString, default::Bool)::Bool
    isfile(storage_file_path()) || return default
    cfg = storage_config()
    haskey(cfg, name) ? Bool(cfg[name]) : default
end

"""
    ensure_store_dir(sub::AbstractString) -> String

Make `store_path(sub)` exist and return it, so a fetcher writes into a directory that
is already there.
"""
function ensure_store_dir(sub::AbstractString)::String
    d = store_path(sub)
    mkpath(d)
    return d
end
