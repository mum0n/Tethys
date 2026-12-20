# =============================================================================
#  scripts/build_data.jl -- acquire and assimilate the registered data sets
#
#  Usage, from the TethysBathy project root:
#      julia --project=. scripts/build_data.jl --region=<w,e,s,n> [options]
#
#  For every requested source the script ingests the artefact into the local
#  repository and standardizes it. Gridded sources are then assimilated into
#  one bathymetry product and coastline sources into one coastline product.
#  Sources that already have a stored product are reused unless --force.
#
#  Options:
#      --region=<w,e,s,n>          target window (required)
#      --resolution-arcsec=<v>     assimilation grid spacing (default 60)
#      --sources=<a,b,...>         registered sources to process
#                                  (default etopo,nwa,natural_earth)
#      --paths=<key=path,...>      local archives for file-backed sources
#      --datum-offsets=<name=m,...> vertical datum offsets in metres
#      --key=<name>                assimilated bathymetry key (default shelf_bathymetry)
#      --coastline-key=<name>      assimilated coastline key (default coastline)
#      --blend=<method>            merge rule (default priority)
#      --store=<path>              repository root (default configured store)
#      --force                     re-acquire and replace stored products
#      --skip-bathymetry           process coastline sources only
#      --skip-coastline            process bathymetry sources only
#      --dry-run                   print the plan without writing anything
# =============================================================================

using TethysBathy

options = Dict{String, String}()
flags = Set{String}()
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
        error("Unexpected positional argument: $(arg). Every option is --key=value.")
    end
end

function parse_region(text::AbstractString)
    parts = parse.(Float64, split(text, ','))
    length(parts) == 4 || error(
        "--region needs lon_min,lon_max,lat_min,lat_max; got $(text)")
    return (parts[1], parts[2], parts[3], parts[4])
end

function parse_paths(text::AbstractString)
    out = Dict{Symbol, String}()
    for chunk in split(text, ',')
        isempty(strip(chunk)) && continue
        occursin('=', chunk) || error("--paths entries must be key=path; got $(chunk)")
        key, value = split(chunk, '='; limit = 2)
        out[Symbol(strip(key))] = String(strip(value))
    end
    return out
end

function parse_datum_offsets(text::AbstractString)
    out = Dict{String, Float64}()
    for chunk in split(text, ',')
        isempty(strip(chunk)) && continue
        occursin('=', chunk) || error(
            "--datum-offsets entries must be datum=metres; got $(chunk)")
        key, value = split(chunk, '='; limit = 2)
        out[String(strip(key))] = parse(Float64, strip(value))
    end
    return out
end

haskey(options, "region") || error("--region=<w,e,s,n> is required.")
region = parse_region(options["region"])
resolution_deg = parse(Float64, get(options, "resolution-arcsec", "60")) / 3600.0
# Default: the regional soundings plus the shoreline. Adding ETOPO (or CHS)
# mixes vertical datums, which requires --datum-offsets.
sources = [Symbol(strip(s)) for s in split(get(options, "sources",
                                                "nwa,natural_earth"), ',')
           if !isempty(strip(s))]
paths = haskey(options, "paths") ? parse_paths(options["paths"]) : Dict{Symbol, String}()
datum_offsets = haskey(options, "datum-offsets") ?
                parse_datum_offsets(options["datum-offsets"]) : Dict{String, Float64}()
key = Symbol(get(options, "key", "shelf_bathymetry"))
coastline_key = Symbol(get(options, "coastline-key", "coastline"))
blend = Symbol(get(options, "blend", "priority"))
root = get(options, "store", bathy_store_root())
force = "force" in flags
dry_run = "dry-run" in flags
process_bathymetry = !("skip-bathymetry" in flags)
process_coastline = !("skip-coastline" in flags)

isempty(sources) && error("--sources is empty; name at least one registered source.")
srcs = [bathy_source(s) for s in sources]
gridded = [s.key for s in srcs if s.kind !== :coastline]
coastal = [s.key for s in srcs if s.kind === :coastline]
isempty(gridded) && isempty(coastal) && error("No sources to process.")

config = if isempty(gridded) || !process_bathymetry
    nothing
else
    assimilation_config(
        region = region,
        resolution_deg = resolution_deg,
        sources = gridded,
        blend = blend,
        datum_offsets = datum_offsets,
        key = key,
        force = force,
    )
end

# Datum plan before anything is downloaded: mixing reference surfaces without
# an explicit offset is refused downstream, so refuse it here first.
if !isnothing(config)
    datums = sort!(unique([bathy_source(k).vertical_datum for k in gridded]))
    conflicts = datum_conflicts(datums, config)
    if !isempty(conflicts)
        needed = join(["$(d)=<metres>" for d in datums], ",")
        error("Sources span datums $(datums) but no offset is configured for " *
              "$(conflicts). Pass --datum-offsets=\"$(needed)\" (or set " *
              "DATA_DATUM_OFFSETS when running make).")
    end
end

println("Repository      : ", root)
println("Region          : ", region)
println("Resolution      : ", round(resolution_deg * 3600; digits = 2), " arcsec")
println("Sources         : ", join(string.(sources), ", "))
println("Bathymetry key  : ", process_bathymetry ? key : "(skipped)")
println("Coastline key   : ", process_coastline ? coastline_key : "(skipped)")
println("Blend           : ", blend)
println("Datum offsets   : ", isempty(datum_offsets) ? "(none)" : datum_offsets)
println("Force           : ", force)
for (k, v) in sort!(collect(paths); by = first)
    println("Local path      : ", k, " = ", v)
end

if dry_run
    println("\n--dry-run: nothing written.")
    exit(0)
end

repo = BathyRepository(root = root)

for source in sources
    src = bathy_source(source)
    println("\n== ", uppercase(string(src.key)), ": ", src.title, " ==")
    ingest_source!(
        repo, src.key;
        region = region,
        path = get(paths, src.key, nothing),
        force = force,
        resolution_deg = resolution_deg,
        verbose = true,
    )
    standardize_product!(
        repo, src.key;
        region = region,
        path = get(paths, src.key, nothing),
        force = force,
        verbose = true,
    )
end

if !isempty(gridded) && process_bathymetry
    println("\n== Assimilating bathymetry: ", join(string.(gridded), ", "), " ==")
    product = assimilate_bathymetry(repo; config = config, paths = paths)
    println("Assimilated bathymetry: ", product.meta.key, " at ", product.meta.location)
end

if !isempty(coastal) && process_coastline
    println("\n== Assimilating coastline: ", join(string.(coastal), ", "), " ==")
    product = assimilate_coastline(
        repo;
        region = region,
        sources = coastal,
        key = coastline_key,
        force = force,
    )
    println("Assimilated coastline: ", product.meta.key, " at ", product.meta.location)
end

describe_repository(repo)
