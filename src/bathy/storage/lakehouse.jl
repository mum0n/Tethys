"""
    lakehouse.jl

Location of the TethysBathy repository inside the shared Tethys lakehouse.

The root is read at call time from `default_storage.toml` beside the package,
so relocating the repository is a one-file edit that takes effect on the next
call. Nothing here is baked into the precompiled image.
"""

const STORAGE_CONFIG_NAME = "default_storage.toml"

"""
    bathy_storage_config_path() -> String

Path of the user-editable storage configuration.
"""
bathy_storage_config_path() = joinpath(Base.pkgdir(@__MODULE__), STORAGE_CONFIG_NAME)

"""
    bathy_storage_config() -> Dict{String, Any}

The parsed `[storage]` table of `default_storage.toml`. The table must exist;
a missing or unparseable file is an `ArgumentError` naming the path.
"""
function bathy_storage_config()::Dict{String, Any}
    path = bathy_storage_config_path()
    isfile(path) || throw(ArgumentError(
        "Storage configuration file not found: $(path). Create it with a " *
        "[storage] table to declare store_root."))
    parsed = try
        TOML.parsefile(path)
    catch err
        throw(ArgumentError("Failed to parse storage configuration $(path): $(err)"))
    end
    haskey(parsed, "storage") || throw(ArgumentError(
        "Storage configuration $(path) is missing the [storage] table."))
    return parsed["storage"]::Dict{String, Any}
end

"""
    bathy_store_root() -> String

Root of the TethysBathy repository, as configured by
`default_storage.toml [storage] bathy_store_root` (falling back to `store_root`
when absent). Relative values resolve against the Tethys package directory, so
the default `../lakehouse/TethysBathy` names `projects/lakehouse/TethysBathy`
regardless of the working directory.
"""
function bathy_store_root()::String
    path = bathy_storage_config_path()
    isfile(path) || return lakehouse_dir("TethysBathy")
    config = bathy_storage_config()
    root_key = haskey(config, "bathy_store_root") ? "bathy_store_root" : "store_root"
    haskey(config, root_key) || return lakehouse_dir("TethysBathy")
    root = String(config[root_key])
    isempty(strip(root)) && throw(ArgumentError(
        "[storage].$(root_key) must not be empty in $(path)."))
    lowercase(strip(root)) == "default" && return lakehouse_dir("TethysBathy")
    isabspath(root) && return normpath(root)
    return normpath(joinpath(dirname(path), root))
end

"""
    bathy_store_path(parts...) -> String

Path inside the repository: `bathy_store_path("raw", "etopo")` is
`<bathy_store_root>/raw/etopo`. With `create = true` through `ensure_bathy_store_dir`, the
directory is made first.
"""
bathy_store_path(parts...) = joinpath(bathy_store_root(), String.(parts)...)

"""
    ensure_bathy_store_dir(parts...) -> String

Create `<bathy_store_root>/<parts...>` if needed and return it.
"""
function ensure_bathy_store_dir(parts...)::String
    dir = bathy_store_path(parts...)
    mkpath(dir)
    return dir
end

"""
    bathy_storage_option(name, default) -> Bool

Boolean option from `default_storage.toml [storage]`, such as
`bathy_storage_option("verify_checksum", true)`.
"""
function bathy_storage_option(name::AbstractString, default::Bool)::Bool
    # Match `bathy_store_root`: an absent configuration file falls back to the
    # documented default rather than making every option read an error.
    isfile(bathy_storage_config_path()) || return default
    config = bathy_storage_config()
    return haskey(config, name) ? Bool(config[name]) : default
end
