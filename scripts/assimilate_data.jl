# ==============================================================================
#  assimilate_data.jl -- fetch the declared sources, and optionally the cube
# ==============================================================================
#
#  The Makefile's `data` and `cube` targets run this. It is a script rather
#  than a one-line `julia -e` because the per-source keyword arguments, the
#  credential policy, and the failure report are logic worth reading.
#
#  Every source goes through `fetch_input`, so its cache location, tier and
#  provenance come from the manifest rather than from this script.
#
#  Usage:
#    julia --project=. scripts/assimilate_data.jl [options] [SOURCE ...]
#
#  Options:
#    --sources=a,b     Fetch only these source keys (same as naming them).
#    --lon=MIN,MAX     Longitude bounds (default -71.0,-53.0).
#    --lat=MIN,MAX     Latitude bounds (default 40.0,48.5).
#    --all             Include sources that need an account (Copernicus).
#    --force           Re-fetch even when a cache exists.
#    --cube=PATH       After fetching, assimilate the cube from this TOML.
#    --list            Print the source registry and exit.
#
#  Credentialed sources are skipped by default: a machine without
#  ~/.copernicusmarine should still be able to run the keyless part.
# ==============================================================================

using TethysClimateData

const DEFAULT_LON_RANGE = (-71.0, -53.0)
const DEFAULT_LAT_RANGE = (40.0, 48.5)

"""
    parse_pair(text, name) -> Tuple{Float64, Float64}

Parse a `MIN,MAX` option value, naming the option when it is malformed.
"""
function parse_pair(text::AbstractString, name::AbstractString)
    parts = split(text, ',')
    length(parts) == 2 || error("$(name) expects MIN,MAX, got $(repr(text))")
    return (parse(Float64, parts[1]), parse(Float64, parts[2]))
end

"""
    fetch_declared_sources!(requested; lon_range, lat_range, include_accounts,
                            force) -> Vector{Pair{Symbol, String}}

Fetch each requested source through the manifest and return the failures as
`key => message` pairs. A source that needs an account is skipped, with a
message, unless `include_accounts` is true.
"""
function fetch_declared_sources!(
    requested::Vector{Symbol};
    lon_range::Tuple{Float64, Float64} = DEFAULT_LON_RANGE,
    lat_range::Tuple{Float64, Float64} = DEFAULT_LAT_RANGE,
    include_accounts::Bool = false,
    force::Bool = false
)
    failures = Pair{Symbol, String}[]
    n_ok = 0
    for key in requested
        d = DATA_SOURCES[key]
        if !include_accounts && !d.keyless
            println("[skip]  $(key): needs an account ($(d.primary)); pass --all")
            continue
        end
        if !buildable(key)
            println("[skip]  $(key): declared, but no fetcher is registered")
            continue
        end
        print("[fetch] $(key) ... ")
        flush(stdout)
        try
            path = fetch_input(key, "inputs"; lon_range = lon_range,
                               lat_range = lat_range, force = force)
            println("ok -> $(path)")
            n_ok += 1
        catch err
            msg = first(split(sprint(showerror, err), '\n'))
            println("FAILED: $(msg)")
            push!(failures, key => msg)
        end
    end
    println("\n$(n_ok) source(s) fetched, $(length(failures)) failed")
    for (key, msg) in failures
        println("  $(key): $(msg)")
    end
    return failures
end

function main(args::Vector{String})
    lon_range = DEFAULT_LON_RANGE
    lat_range = DEFAULT_LAT_RANGE
    requested = Symbol[]
    include_accounts = false
    force = false
    cube_config = nothing
    list_only = false

    for a in args
        if a == "--all"
            include_accounts = true
        elseif a == "--force"
            force = true
        elseif a == "--list"
            list_only = true
        elseif startswith(a, "--sources=")
            append!(requested,
                    Symbol.(split(split(a, "=", limit = 2)[2], ',')))
        elseif startswith(a, "--lon=")
            lon_range = parse_pair(split(a, "=", limit = 2)[2], "--lon")
        elseif startswith(a, "--lat=")
            lat_range = parse_pair(split(a, "=", limit = 2)[2], "--lat")
        elseif startswith(a, "--cube=")
            cube_config = split(a, "=", limit = 2)[2]
            isempty(strip(cube_config)) && error(
                "--cube needs a configuration path; pass --cube=PATH or set " *
                "CUBE_CONFIG on the make command line.")
        elseif startswith(a, "--")
            error("Unknown option $(a). See scripts/assimilate_data.jl.")
        else
            push!(requested, Symbol(a))
        end
    end

    if list_only
        data_summary(stdout)
        return 0
    end

    for key in requested
        haskey(DATA_SOURCES, key) || error(
            "Unknown source $(repr(key)). Declared: " *
            join(sort(string.(collect(keys(DATA_SOURCES)))), ", "))
    end
    isempty(requested) && append!(requested, buildable_sources())

    failures = fetch_declared_sources!(
        requested;
        lon_range = lon_range, lat_range = lat_range,
        include_accounts = include_accounts, force = force
    )

    if cube_config !== nothing
        println("\nAssimilating the regional cube from $(cube_config) ...")
        cube_path = assimilate_regional_cube(load_cube_config(cube_config))
        println("Cube written to $(cube_path)")
    end

    return isempty(failures) ? 0 : 1
end

exit(main(ARGS))
