"""
    config.jl

Validation and TOML persistence for `AssimilationConfig`.
"""

const BLEND_METHODS = (:priority, :weighted, :mean, :maximum_depth, :minimum_depth)
const REGRID_METHODS = (:bilinear, :nearest)

"""
    resolve_tier(tier) -> Symbol

Map a tier spelling (`:bronze`, `:silver`, `:gold`, `:standardized`,
`:assimilated`, ...) to its canonical `LAKEHOUSE_TIERS` value. An unknown
spelling is an error that lists the accepted ones rather than a silent default.
"""
function resolve_tier(tier)::Symbol
    key = Symbol(lowercase(string(tier)))
    haskey(TIER_ALIASES, key) || throw(ArgumentError(
        "Unknown lakehouse tier $(repr(tier)). Accepted spellings: " *
        join(sort!(collect(keys(TIER_ALIASES)); by = string), ", ") * "."))
    return TIER_ALIASES[key]
end

"""
    validate_assimilation_config(config) -> AssimilationConfig

Check the invariants an assimilation run relies on and return `config`.

Checks: the region is non-degenerate, the resolution is positive and finer than
the region, source keys are unique, priorities and weights are finite and
non-negative, depth bounds are ordered and positive, and the blend and regrid
methods are known. Every failure raises `ArgumentError` naming the offending
field.
"""
function validate_assimilation_config(config::AssimilationConfig)
    # Validate the normalized window: a reversed (but valid) region would
    # otherwise fail with a misleading "span is smaller than the resolution".
    region_n = normalize_region(config.region)
    config.resolution_deg > 0 || throw(ArgumentError(
        "resolution_deg must be positive; got $(config.resolution_deg)."))
    region_axes(region_n, config.resolution_deg)
    length(unique(config.sources)) == length(config.sources) || throw(ArgumentError(
        "sources contains duplicates: $(config.sources)."))
    config.blend in BLEND_METHODS || throw(ArgumentError(
        "Unknown blend method $(repr(config.blend)). Accepted: " *
        join(BLEND_METHODS, ", ") * "."))
    config.method in REGRID_METHODS || throw(ArgumentError(
        "Unknown regrid method $(repr(config.method)). Accepted: " *
        join(REGRID_METHODS, ", ") * "."))
    0.0 <= config.min_depth < config.max_depth || throw(ArgumentError(
        "Depth bounds must satisfy 0 <= min_depth < max_depth; got " *
        "min_depth = $(config.min_depth), max_depth = $(config.max_depth)."))
    for (key, value) in config.weights
        isfinite(value) && value >= 0.0 || throw(ArgumentError(
            "Weight for source $(key) must be finite and non-negative; got $(value)."))
    end
    for (key, value) in config.priority
        value >= 0 || throw(ArgumentError(
            "Priority for source $(key) must be non-negative; got $(value)."))
    end
    0.0 <= config.smooth_alpha <= 1.0 || throw(ArgumentError(
        "smooth_alpha must lie in [0, 1]; got $(config.smooth_alpha)."))
    config.smooth_passes >= 0 || throw(ArgumentError(
        "smooth_passes must be non-negative; got $(config.smooth_passes)."))
    config.despike_threshold >= 0.0 || throw(ArgumentError(
        "despike_threshold must be non-negative; got $(config.despike_threshold)."))
    for name in config.terrain_variables
        name in QUERYABLE_TERRAIN_VARIABLES || throw(ArgumentError(
            "Unknown terrain variable $(repr(name)). Declared: " *
            join(QUERYABLE_TERRAIN_VARIABLES, ", ") * "."))
    end
    config.terrain_window >= 1 && isodd(config.terrain_window) || throw(ArgumentError(
        "terrain_window must be a positive odd integer; got $(config.terrain_window)."))
    resolve_tier(config.tier)
    return config
end

"""
    assimilation_config(; kwargs...) -> AssimilationConfig

Construct an `AssimilationConfig` from keyword arguments and validate it.
"""
function assimilation_config(; kwargs...)
    config = AssimilationConfig(; kwargs...)
    validate_assimilation_config(config)
    config.region = normalize_region(config.region)
    config.tier = resolve_tier(config.tier)
    return config
end

"""
    _config_table(config) -> Dict{String, Any}

TOML-serializable representation of an `AssimilationConfig`.
"""
function _config_table(config::AssimilationConfig)
    return Dict{String, Any}(
        "region" => Dict{String, Any}(
            "lon_min" => config.region[1],
            "lon_max" => config.region[2],
            "lat_min" => config.region[3],
            "lat_max" => config.region[4],
        ),
        "resolution_deg" => config.resolution_deg,
        "sources" => string.(config.sources),
        "varname" => config.varname,
        "blend" => string(config.blend),
        "priority" => Dict(string(k) => v for (k, v) in config.priority),
        "weights" => Dict(string(k) => v for (k, v) in config.weights),
        "datum_offsets" => config.datum_offsets,
        "min_depth" => config.min_depth,
        "max_depth" => config.max_depth,
        "smooth_passes" => config.smooth_passes,
        "smooth_alpha" => config.smooth_alpha,
        "key" => string(config.key),
        # Canonical spelling, so a saved :gold reloads as :derived rather than
        # depending on the loader's alias table.
        "tier" => string(resolve_tier(config.tier)),
        "force" => config.force,
        "despike_threshold" => config.despike_threshold,
        "fill_missing" => config.fill_missing,
        "method" => string(config.method),
        "terrain_variables" => string.(config.terrain_variables),
        "terrain_window" => config.terrain_window,
    )
end

"""
    save_assimilation_config(path, config) -> String

Validate `config` and write it as TOML. Returns `path`.
"""
function save_assimilation_config(path::AbstractString, config::AssimilationConfig)
    validate_assimilation_config(config)
    save_config(path, Dict("assimilation" => _config_table(config)))
    return String(path)
end

"""
    load_assimilation_config(path) -> AssimilationConfig

Read an `AssimilationConfig` from a TOML file written by
`save_assimilation_config`, or from an equivalent `[assimilation]` table.
Missing keys take their type defaults; unknown keys are rejected so a typo is
reported rather than ignored.
"""
function load_assimilation_config(path::AbstractString)
    raw = load_config(path)
    table = get(raw, "assimilation", raw)
    table isa AbstractDict || throw(ArgumentError(
        "Configuration $(path) has no [assimilation] table."))

    known = Set([
        "region", "resolution_deg", "sources", "varname", "blend", "priority",
        "weights", "datum_offsets", "min_depth", "max_depth", "smooth_passes",
        "smooth_alpha", "key", "tier", "force", "despike_threshold",
        "fill_missing", "method", "terrain_variables", "terrain_window",
    ])
    unknown = sort!(setdiff(collect(keys(table)), collect(known)))
    isempty(unknown) || throw(ArgumentError(
        "Unknown [assimilation] keys in $(path): $(join(unknown, ", "))."))

    region_raw = get(table, "region", nothing)
    region = region_raw === nothing ? AssimilationConfig().region :
             region_raw isa AbstractDict ?
                 (Float64(region_raw["lon_min"]), Float64(region_raw["lon_max"]),
                  Float64(region_raw["lat_min"]), Float64(region_raw["lat_max"])) :
                 Tuple(Float64.(region_raw))

    config = AssimilationConfig(
        region = normalize_region(region),
        resolution_deg = Float64(get(table, "resolution_deg", 1.0 / 60.0)),
        sources = Symbol[Symbol(s) for s in get(table, "sources", String[])],
        varname = String(get(table, "varname", "elevation")),
        blend = Symbol(get(table, "blend", "priority")),
        priority = Dict{Symbol, Int}(Symbol(k) => Int(v)
                                     for (k, v) in get(table, "priority", Dict())),
        weights = Dict{Symbol, Float64}(Symbol(k) => Float64(v)
                                       for (k, v) in get(table, "weights", Dict())),
        datum_offsets = Dict{String, Float64}(String(k) => Float64(v)
                                             for (k, v) in get(table, "datum_offsets", Dict())),
        min_depth = Float64(get(table, "min_depth", 0.0)),
        max_depth = Float64(get(table, "max_depth", 12_000.0)),
        smooth_passes = Int(get(table, "smooth_passes", 0)),
        smooth_alpha = Float64(get(table, "smooth_alpha", 0.5)),
        key = Symbol(get(table, "key", "assimilated_bathymetry")),
        tier = resolve_tier(get(table, "tier", "derived")),
        force = Bool(get(table, "force", false)),
        despike_threshold = Float64(get(table, "despike_threshold", 0.0)),
        fill_missing = Bool(get(table, "fill_missing", true)),
        method = Symbol(get(table, "method", "bilinear")),
        terrain_variables = Symbol[Symbol(s) for s in get(
            table, "terrain_variables",
            ["depth", "slope", "curvature", "roughness", "relief"])],
        terrain_window = Int(get(table, "terrain_window", 3)),
    )
    return validate_assimilation_config(config)
end
