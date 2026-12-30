#!/usr/bin/env julia
# ==============================================================================
# sync_cioos_observations.jl
#
# Incrementally fetch CIOOS Atlantic ERDDAP CTD profiles (AZMP, Ecosystem
# Survey) and moored CTD time series, clean and deduplicate them against the
# legacy bottom-temperature store, and write year-partitioned Parquet tables
# (`profiles/`, `bottom/`, `moorings/`) ready for TethysFlow assimilation.
#
# Usage:
#   julia --project=. scripts/sync_cioos_observations.jl --years=2018:2025
#   julia --project=. scripts/sync_cioos_observations.jl --years=2022 --no-fetch
# ==============================================================================

using Dates
using Tethys

function parse_years(spec::AbstractString)::Vector{Int}
    s = strip(spec)
    if occursin(":", s)
        parts = split(s, ":")
        length(parts) == 2 || error("Invalid --years range: $(spec)")
        return collect(parse(Int, parts[1]):parse(Int, parts[2]))
    elseif occursin(",", s)
        return [parse(Int, strip(p)) for p in split(s, ",") if !isempty(strip(p))]
    else
        return [parse(Int, s)]
    end
end

function main(args::Vector{String})
    years = collect(1996:Dates.year(Dates.today()))
    lon_range = (-71.0, -53.0)
    lat_range = (40.0, 48.5)
    fetch_missing = true
    include_legacy = true
    vertical_bin_m = 5.0
    mooring_hours = 24.0
    output_dir = joinpath(store_root(), "ingested", "observations")

    for a in args
        if startswith(a, "--years=")
            years = parse_years(split(a, "="; limit = 2)[2])
        elseif startswith(a, "--output-dir=")
            output_dir = split(a, "="; limit = 2)[2]
        elseif startswith(a, "--vertical-bin-m=")
            vertical_bin_m = parse(Float64, split(a, "="; limit = 2)[2])
        elseif startswith(a, "--mooring-hours=")
            mooring_hours = parse(Float64, split(a, "="; limit = 2)[2])
        elseif a == "--no-fetch"
            fetch_missing = false
        elseif a == "--no-legacy"
            include_legacy = false
        else
            error("Unknown option: $(a)")
        end
    end

    println("Syncing CIOOS Atlantic observations for years $(first(years))..$(last(years))")
    build_tethysflow_observation_store(;
        years = years,
        lon_range = lon_range,
        lat_range = lat_range,
        output_dir = output_dir,
        fetch_missing = fetch_missing,
        include_legacy_bottom = include_legacy,
        vertical_bin_m = vertical_bin_m,
        mooring_interval_hours = mooring_hours,
        verbose = true,
    )
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(ARGS)
end
