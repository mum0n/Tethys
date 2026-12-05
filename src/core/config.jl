"""
    config.jl

Unified configuration management, TOML reading/writing, parameter schema validation,
and strict typed configuration accessors.
"""
module Config

using TOML

export load_config, save_config, get_config_value, validate_config,
       resolve_config_path, parse_file, require_section, require_key,
       load_float, load_int, load_bool, load_reals, load_ints,
       positive, non_negative, unit_range_ok

"""
    load_config(path_or_dict; base_dir = "") -> Dict{String, Any}

Parse a TOML configuration file or validate an existing configuration dictionary.
Automatically resolves relative paths against `base_dir` (default: directory of the file).
"""
function load_config(path_or_dict; base_dir::AbstractString = "")::Dict{String, Any}
    if path_or_dict isa AbstractDict
        return deepcopy(Dict{String, Any}(string(k) => v for (k, v) in path_or_dict))
    elseif path_or_dict isa AbstractString
        target = abspath(path_or_dict)
        isfile(target) || error("Configuration file does not exist: $(path_or_dict)")
        parsed = TOML.parsefile(target)
        # Store configuration file metadata
        dir = isempty(base_dir) ? dirname(target) : base_dir
        parsed["_config_path"] = target
        parsed["_config_dir"] = dir
        return parsed
    else
        error("Unsupported configuration source type: $(typeof(path_or_dict))")
    end
end

"""
    save_config(path::AbstractString, config::AbstractDict)

Serialize a configuration dictionary to a TOML file. Strips internal metadata keys (e.g. `_config_path`).
"""
function save_config(path::AbstractString, config::AbstractDict)
    clean = Dict{String, Any}()
    for (k, v) in config
        if !startswith(string(k), "_")
            clean[string(k)] = v
        end
    end
    open(path, "w") do io
        TOML.print(io, clean; sorted = true)
    end
    return path
end

"""
    get_config_value(config::AbstractDict, section::AbstractString, key::AbstractString, default_val)

Safely extract a nested configuration value with fallback.
"""
function get_config_value(config::AbstractDict, section::AbstractString, key::AbstractString, default_val)
    sec_str = string(section)
    key_str = string(key)
    if haskey(config, sec_str) && config[sec_str] isa AbstractDict && haskey(config[sec_str], key_str)
        return config[sec_str][key_str]
    end
    return default_val
end

"""
    resolve_config_path(config::AbstractDict, raw_path::AbstractString) -> String

Resolve `raw_path` relative to `config["_config_dir"]` if it is a relative path.
"""
function resolve_config_path(config::AbstractDict, raw_path::AbstractString)::String
    isempty(strip(raw_path)) && return ""
    isabspath(raw_path) && return normpath(raw_path)
    base = get(config, "_config_dir", pwd())
    return normpath(joinpath(base, raw_path))
end

"""
    validate_config(config::AbstractDict, required_sections::Vector{String}) -> Bool

Ensure all required top-level sections exist in the configuration.
"""
function validate_config(config::AbstractDict, required_sections::Vector{String})::Bool
    for sec in required_sections
        haskey(config, sec) || error("Missing required configuration section: [$(sec)]")
    end
    return true
end

"""
    parse_file(path::AbstractString) -> Dict{String, Any}

Read a TOML configuration file, raising an informative error if missing or invalid.
"""
function parse_file(path::AbstractString)::Dict{String, Any}
    isfile(path) || error("Configuration file not found: $path")
    try
        return TOML.parsefile(path)
    catch err
        error("Configuration file $path could not be parsed as TOML: $(sprint(showerror, err))")
    end
end

"""
    require_section(table::AbstractDict, section::AbstractString, path::AbstractString) -> AbstractDict

Return `table[section]`, raising an error if absent or not a TOML table.
"""
function require_section(table::AbstractDict, section::AbstractString, path::AbstractString)
    haskey(table, section) ||
        error("Configuration file $path is missing required section [$section].")
    v = table[section]
    v isa AbstractDict ||
        error("Configuration file $path: section [$section] must be a TOML table.")
    return v
end

"""
    require_key(table::AbstractDict, key::AbstractString, where::AbstractString) -> Any

Return `table[key]`, raising an error naming `key` and `where` if absent.
"""
function require_key(table::AbstractDict, key::AbstractString, where::AbstractString)
    haskey(table, key) ||
        error("Missing required configuration key '$key' in $where. Add it to the configuration file.")
    return table[key]
end

_as_float(v, key, where) = v isa Real ? Float64(v) :
    error("Configuration key '$key' in $where must be a real number, got $(typeof(v)).")
_as_int(v, key, where) = v isa Integer ? Int(v) :
    error("Configuration key '$key' in $where must be an integer, got $(typeof(v)).")
_as_bool(v, key, where) = v isa Bool ? v :
    error("Configuration key '$key' in $where must be true or false, got $(typeof(v)).")
_reals(v, key, where) = (v isa AbstractVector && all(x -> x isa Real, v)) ?
    Float64.(v) :
    error("Configuration key '$key' in $where must be a vector of real numbers.")

load_float(table::AbstractDict, key::AbstractString, where::AbstractString) =
    _as_float(require_key(table, key, where), key, where)

load_int(table::AbstractDict, key::AbstractString, where::AbstractString) =
    _as_int(require_key(table, key, where), key, where)

load_bool(table::AbstractDict, key::AbstractString, where::AbstractString) =
    _as_bool(require_key(table, key, where), key, where)

load_reals(table::AbstractDict, key::AbstractString, where::AbstractString) =
    _reals(require_key(table, key, where), key, where)

function load_ints(table::AbstractDict, key::AbstractString, where::AbstractString)
    v = require_key(table, key, where)
    v isa AbstractVector ||
        error("Configuration key '$key' in $where must be a vector of integers.")
    return [_as_int(x, key, "$where (element of '$key')") for x in v]
end

function positive(table::AbstractDict, key::AbstractString, where::AbstractString)
    v = load_float(table, key, where)
    v > 0 || error("Configuration key '$key' in $where must be strictly positive, got $v.")
    return v
end

function non_negative(table::AbstractDict, key::AbstractString, where::AbstractString)
    v = load_float(table, key, where)
    v >= 0 || error("Configuration key '$key' in $where must be non-negative, got $v.")
    return v
end

function unit_range_ok(table::AbstractDict, key::AbstractString, where::AbstractString)
    v = load_float(table, key, where)
    (0 <= v <= 1) ||
        error("Configuration key '$key' in $where must lie in [0, 1], got $v.")
    return v
end

end # module Config
