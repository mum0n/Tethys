"""
    manifest.jl

The TethysBathy source registry: one `BathySource` record per data provider,
the alias table that maps human spellings onto registry keys, and the
introspection functions used by the drivers and the command line.
"""

# ==============================================================================
# Default registry
# ==============================================================================

"""
    BATHY_SOURCES

The registered bathymetric and coastline sources, keyed by `BathySource.key`.
Priorities encode preference on overlap: measured soundings and multibeam
outrank global relief models, and the bundled offline coastline is the last
resort.
"""
const BATHY_SOURCES = Dict{Symbol, BathySource}(
    :etopo => BathySource(
        key = :etopo,
        title = "ETOPO 2022 global relief model (15 arc-second)",
        kind = :gridded,
        provider = "NOAA National Centers for Environmental Information",
        urls = [
            "https://coastwatch.pfeg.noaa.gov/erddap/griddap/ETOPO_2022_v1_15s.nc",
            "https://www.ncei.noaa.gov/products/etopo-global-relief-model",
        ],
        license = "Public domain (NOAA)",
        resolution_arcsec = 15.0,
        vertical_datum = "MSL",
        priority = 10,
        keyless = true,
        notes = "Global failsafe. Modelled relief, not survey soundings; " *
                "smoothed at fjord and shelf scales.",
    ),
    :gebco => BathySource(
        key = :gebco,
        title = "GEBCO global bathymetric grid",
        kind = :gridded,
        provider = "GEBCO / IHO / IOC-UNESCO",
        urls = ["https://www.gebco.net/data_and_products/gridded_bathymetry_data/"],
        license = "GEBCO terms of use (open, attribution required)",
        resolution_arcsec = 15.0,
        vertical_datum = "MSL",
        priority = 20,
        keyless = false,
        notes = "A local NetCDF/GeoPackage file is required; the GEBCO download " *
                "portal asks for a subset selection and acceptance of terms.",
    ),
    :chs => BathySource(
        key = :chs,
        title = "Canadian Hydrographic Service non-navigational soundings",
        kind = :soundings,
        provider = "Fisheries and Oceans Canada / CHS",
        urls = ["https://www.chs-shc.ca/"],
        license = "Open Government Licence - Canada",
        resolution_arcsec = nothing,
        vertical_datum = "Chart Datum",
        priority = 80,
        keyless = true,
        notes = "Survey soundings on chart datum; shallower than MSL products " *
                "by the local tidal range.",
    ),
    :nwa => BathySource(
        key = :nwa,
        title = "Northwest Atlantic shelf sounding compilation",
        kind = :soundings,
        provider = "Tethys biodata record",
        urls = ["https://github.com/jae0/aegis"],
        license = "See the underlying CHS product terms",
        resolution_arcsec = 15.0,
        vertical_datum = "Chart Datum",
        priority = 70,
        keyless = true,
        notes = "Regional sounding compilation distributed with the Tethys store.",
    ),
    :multibeam => BathySource(
        key = :multibeam,
        title = "Local multibeam survey",
        kind = :multibeam,
        provider = "Local survey archive",
        urls = String[],
        license = "Source specific",
        resolution_arcsec = nothing,
        vertical_datum = "unknown",
        priority = 100,
        keyless = true,
        notes = "Ingested from a local file; inherits the survey's datum and " *
                "must declare it in the product attributes.",
    ),
    :trackline => BathySource(
        key = :trackline,
        title = "Trackline soundings (CSV/XYZ)",
        kind = :trackline,
        provider = "Local archive",
        urls = String[],
        license = "Source specific",
        resolution_arcsec = nothing,
        vertical_datum = "unknown",
        priority = 90,
        keyless = true,
        notes = "Point records with lon, lat, and elevation columns; gridded by " *
                "nearest-neighbour assignment during assimilation.",
    ),
    :natural_earth => BathySource(
        key = :natural_earth,
        title = "Natural Earth coastline",
        kind = :coastline,
        provider = "Natural Earth",
        urls = ["https://www.naturalearthdata.com/"],
        license = "Public domain",
        resolution_arcsec = nothing,
        vertical_datum = "not applicable",
        priority = 50,
        keyless = true,
        notes = "Global shoreline LineStrings at 10m, 50m, or 110m resolution.",
    ),
    :gshhg => BathySource(
        key = :gshhg,
        title = "GSHHG shoreline database",
        kind = :coastline,
        provider = "NOAA / University of Hawaii",
        urls = ["https://www.ngdc.noaa.gov/mgg/shorelines/gshhs.html"],
        license = "LGPL",
        resolution_arcsec = nothing,
        vertical_datum = "not applicable",
        priority = 60,
        keyless = false,
        notes = "Full-resolution shoreline polygons from a local Shapefile; " *
                "requires the Shapefile extension of Tethys.",
    ),
    :bundled => BathySource(
        key = :bundled,
        title = "Bundled Scotian Shelf coastline rings",
        kind = :coastline,
        provider = "Tethys.jl",
        urls = String[],
        license = "Public domain",
        resolution_arcsec = nothing,
        vertical_datum = "not applicable",
        priority = 10,
        keyless = true,
        notes = "Offline fallback shipped with Tethys; coarse hand-drawn rings.",
    ),
)

"""
    SOURCE_ALIASES

Accepted spellings for source keys, mapping to the registry key they name.
Unknown spellings are rejected with the list of accepted keys rather than
falling back to a default.
"""
const SOURCE_ALIASES = Dict{String, Symbol}(
    "etopo" => :etopo,
    "etopo2022" => :etopo,
    "etopo_2022" => :etopo,
    "global" => :etopo,
    "erddap" => :etopo,
    "gebco" => :gebco,
    "gebco2024" => :gebco,
    "chs" => :chs,
    "chart_datum" => :chs,
    "nwa" => :nwa,
    "nwa_bathymetry" => :nwa,
    "northwest_atlantic" => :nwa,
    "scotian_shelf" => :nwa,
    "multibeam" => :multibeam,
    "mbes" => :multibeam,
    "trackline" => :trackline,
    "xyz" => :trackline,
    "points" => :trackline,
    "natural_earth" => :natural_earth,
    "ne" => :natural_earth,
    "gshhg" => :gshhg,
    "gshhs" => :gshhg,
    "bundled" => :bundled,
)

# ==============================================================================
# Registry access
# ==============================================================================

"""
    _source_key(source) -> Symbol

Normalize one source spelling to a registry key. Throws an `ArgumentError`
listing the registered keys when the spelling is unknown.
"""
function _source_key(source)::Symbol
    source isa Symbol && haskey(BATHY_SOURCES, source) && return source
    text = strip(lowercase(string(source)))
    key = get(SOURCE_ALIASES, text, nothing)
    key === nothing && haskey(BATHY_SOURCES, Symbol(text)) && (key = Symbol(text))
    if key === nothing || !haskey(BATHY_SOURCES, key)
        known = join(sort!(string.(collect(keys(BATHY_SOURCES)))), ", ")
        throw(ArgumentError(
            "Unknown bathymetry source $(repr(source)). Registered sources: $(known)."))
    end
    return key
end

"""
    bathy_source(source) -> BathySource

Look up a source by key or accepted spelling, raising when it is not
registered.
"""
bathy_source(source) = BATHY_SOURCES[_source_key(source)]

"""
    register_bathy_source!(source::BathySource) -> BathySource

Add or replace a source in the registry. The kind must be one of
`BATHY_KINDS`; the key must be non-empty.
"""
function register_bathy_source!(source::BathySource)
    isempty(string(source.key)) && throw(ArgumentError("A bathymetry source needs a key."))
    source.kind in BATHY_KINDS || throw(ArgumentError(
        "Unknown source kind $(repr(source.kind)) for $(source.key). Accepted: " *
        join(BATHY_KINDS, ", ") * "."))
    BATHY_SOURCES[source.key] = source
    return source
end

"""
    unregister_bathy_source!(key) -> Bool

Remove a source from the registry. Returns whether it was present. A key that
resolves through `SOURCE_ALIASES` removes the registry entry it names.
"""
function unregister_bathy_source!(key)::Bool
    text = lowercase(strip(string(key)))
    resolved = get(SOURCE_ALIASES, text, Symbol(text))
    haskey(BATHY_SOURCES, resolved) || return false
    delete!(BATHY_SOURCES, resolved)
    return true
end

"""
    bathy_source_keys(; kind = nothing) -> Vector{Symbol}

Registered source keys, sorted by name, optionally restricted to one kind.
"""
function bathy_source_keys(; kind::Union{Nothing, Symbol} = nothing)
    found = collect(keys(BATHY_SOURCES))
    kind === nothing || filter!(k -> BATHY_SOURCES[k].kind === kind, found)
    return sort!(found; by = string)
end

"""
    sources_for_kind(kind) -> Vector{BathySource}

Registered sources of one kind, ordered by descending priority.
"""
function sources_for_kind(kind::Symbol)
    srcs = [BATHY_SOURCES[k] for k in bathy_source_keys(; kind = kind)]
    return sort!(srcs; by = s -> (-s.priority, string(s.key)))
end

"""
    source_priority(source; overrides = Dict{Symbol, Int}()) -> Int

Priority of a source, honouring a per-run override table.
"""
function source_priority(source; overrides = Dict{Symbol, Int}())
    key = _source_key(source)
    return get(overrides, key, BATHY_SOURCES[key].priority)
end

"""
    describe_bathy_sources(io = stdout) -> Nothing

Print the registry: title, kind, provider, datum, priority, access
requirements, and notes for every source.
"""
function describe_bathy_sources(io::IO = stdout)
    println(io, "TethysBathy source registry")
    println(io, "="^78)
    for key in bathy_source_keys()
        src = BATHY_SOURCES[key]
        println(io, "\n", uppercase(string(key)), "  (", src.kind,
                ", priority ", src.priority, ", keyless=", src.keyless, ")")
        println(io, "  ", src.title)
        println(io, "  provider : ", src.provider)
        println(io, "  datum    : ", src.vertical_datum)
        println(io, "  license  : ", src.license)
        for url in src.urls
            println(io, "  url      : ", url)
        end
        isempty(src.notes) || println(io, "  notes    : ", src.notes)
    end
    return nothing
end
