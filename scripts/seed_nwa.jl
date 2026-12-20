# =============================================================================
#  scripts/seed_nwa.jl -- seed the TethysBathy repository with CHS soundings
#
#  Usage, from the TethysBathy project root:
#      julia --project=. scripts/seed_nwa.jl [options] [path-to-soundings]
#
#  Without a path the shared lakehouse copy of the Northwest Atlantic CHS
#  15-arc-second soundings is used. Points are binned at their native
#  15-arc-second spacing over the data extent and stored as the `nwa_15arcsec`
#  product, so every consumer of `resolve_bathymetry` in that domain reads this
#  product instead of fetching ETOPO.
#
#  Options:
#      --key=<name>              product key (default nwa_15arcsec)
#      --source=<key>            registered source (default nwa)
#      --resolution-arcsec=<v>   grid spacing in arc seconds (default 15)
#      --region=<w,e,s,n>        binning window (default: data extent)
#      --datum=<name>            override the source vertical datum
#      --store=<path>            repository root (default configured store)
#      --force                   replace an existing product
#      --dry-run                 print the plan without writing anything
# =============================================================================

using TethysBathy

options = Dict{String, String}()
flags = Set{String}()
positional = String[]
for arg in ARGS
    if startswith(arg, "--")
        body = arg[3:end]
        if occursin('=', body)
            key, value = split(body, '='; limit = 2)
            options[key] = value
        else
            push!(flags, body)
        end
    else
        push!(positional, arg)
    end
end

default_path = normpath(joinpath(
    @__DIR__, "..", "..", "lakehouse", "GeoData", "raw",
    "northwest_atlantic_chs_15arcsec_soundings.parquet"))
path = isempty(positional) ? default_path : positional[1]
isfile(path) || error("Sounding archive not found: $(path)")

key = Symbol(get(options, "key", "nwa_15arcsec"))
source = Symbol(get(options, "source", "nwa"))
resolution_arcsec = parse(Float64, get(options, "resolution-arcsec", "15"))
resolution_deg = resolution_arcsec / 3600.0
datum = get(options, "datum", nothing)

region = if haskey(options, "region")
    parts = parse.(Float64, split(options["region"], ','))
    length(parts) == 4 || error("--region needs lon_min,lon_max,lat_min,lat_max")
    (parts[1], parts[2], parts[3], parts[4])
else
    nothing
end

root = get(options, "store", bathy_store_root())
repo = BathyRepository(root = root)
force = "force" in flags

println("Sounding archive : ", path)
println("Repository       : ", repo.root)
println("Source / key     : ", source, " / ", key)
println("Resolution       : ", resolution_arcsec, " arcsec")
println("Region           : ", region === nothing ? "data extent" : region)
println("Datum            : ", datum === nothing ? "from the source registry" : datum)

if "dry-run" in flags
    println("\n--dry-run: nothing written.")
    exit(0)
end

product = seed_soundings!(
    repo;
    path = path,
    source = source,
    key = key,
    resolution_deg = resolution_deg,
    region = region,
    datum = datum,
    force = force,
    verbose = true,
)

describe_repository(repo)
println("\nSeeded ", product.meta.key, " over ", product.meta.region, " at ",
        round(product.meta.resolution_deg * 3600; digits = 2), " arcsec (",
        product.meta.vertical_datum, ").")
