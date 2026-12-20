---
title: "TethysClimateData.jl: The Data Assimilation and Access Layer of the Tethys Ecosystem"
subtitle: "Acquisition drivers, provenance, lakehouse storage, and the regional environmental cube"
author:
  - name: Jae S. Choi
    affiliation: Bedford Institute of Oceanography, Fisheries and Oceans Canada, Dartmouth, Nova Scotia, Canada
    email: choi.jae.seok@gmail.com
    orcid: 0000-0003-3632-5723
date: "December 2026"
abstract: |
  Environmental data enter a modelling project through many doors: NOAA
  ERDDAP grids, hydrographic sounding archives, shoreline databases,
  atmospheric reanalysis, tidal atlases, and remote ocean reanalyses. Each
  door has its own protocol, credentials, file format, licence, and vertical
  datum, and a project that opens them independently ends up with several
  copies of the same sea floor and no record of which one a result used.
  TethysClimateData.jl consolidates that layer for the Tethys ecosystem. It
  owns the acquisition drivers, the provenance manifest with declared URLs,
  licences, cache paths, and SHA-256 provenance where a digest is recorded,
  the medallion lakehouse layout, the shared dataset catalog, and the
  regional environmental cube.
  Tethys.jl keeps the geospatial data model, storage backends, coordinate
  reference systems, geometry, and spatial partitioning; TethysClimateData is
  the single provisioning entry point that every other Tethys* project
  depends on. This paper documents the split, the component architecture, and
  the public API.
keyword: |
  Keywords: Data assimilation, Provenance, Lakehouse, Oceanography, Julia,
  Reproducible research
bibliography: references.bib
citeproc: true
documentclass: article
papersize: letterpaper
fontsize: 11pt
geometry: margin=2.5cm
colorlinks: true
linkcolor: NavyBlue
urlcolor: RoyalBlue
---

# Introduction

A study that needs bathymetry, winds, hydrography, and tides touches at least
four data providers. Doing so reproducibly requires more than a download
function: each product needs a declared identity, a licence, a cache location,
a checksum, and a processing tier, and different projects must agree on which
copy they are reading. The Tethys ecosystem answered this with a provenance
manifest and a shared lakehouse [@Choi2026Tethys]. That machinery originally
lived inside Tethys.jl together with the geospatial data model, storage
backends [@ZarrSpec; @ApacheParquet; @ApacheArrow], coordinate reference
systems [@CoordRefSystems], geometry, and partitioning.

TethysClimateData.jl separates the data-provisioning concern from the
geospatial foundation. The split follows the dependency direction: every
acquisition driver needs the storage and array model, so the data layer
depends on Tethys; nothing in Tethys needs the data layer. Siblings --
TethysBathy for the sea floor and shoreline, TethysHabitat for habitat
characterization, TethysFlow for hydrodynamics, TethysDrift and TethysPath for
transport and movement, TethysBio for individual-based ecology -- depend on
TethysClimateData when they acquire environmental products, and on Tethys
alone when they only carry arrays and coordinates.

# Architecture

TethysClimateData is a Julia module whose source tree mirrors the moved
subsystem:

```
TethysClimateData/
├── Project.toml
├── default_storage.toml        # shared lakehouse root and checksum policy
├── src/
│   ├── TethysClimateData.jl   # module, includes, registration, exports
│   └── sources/
│       ├── Fetch/            # download, tides, Copernicus
│       ├── storage.jl        # store root, tiers, paths
│       ├── manifest.jl       # DATA_SOURCES, provenance, fetch_input
│       ├── catalog.jl        # TethysDataCatalog, DatasetEntry
│       ├── lakehouse.jl      # checksums and medallion layout
│       ├── regional_cube.jl  # 4D assimilation engine
│       ├── bathymetry.jl     # ETOPO, CHS/NWA, bathymetry dispatch
│       ├── biodata.jl        # soundings, substrate, bottom temperature
│       ├── coastline.jl      # Natural Earth shoreline acquisition
│       ├── bundled_coastline.jl
│       ├── winds.jl          # Open-Meteo 10 m winds and stress
│       ├── woa23.jl          # World Ocean Atlas hydrography
│       ├── regrid_utils.jl   # coordinate extraction helpers
│       └── boundary.jl       # open-boundary hydrography
└── test/runtests.jl
```

The dependency direction is `TethysClimateData -> Tethys`. No method of the
moved subsystem is re-implemented in Tethys, and Tethys exports nothing from
it.

# The provenance manifest

Every product TethysClimateData can obtain is declared once as a `DataSource`
in `DATA_SOURCES`:

- a key and human title;
- the product kind (gridded, vector, table, archive) and whether access is
  keyless;
- the primary URL and documented alternatives;
- the cache path inside the lakehouse and its processing tier;
- the licence and operational notes.

`data_source(key)` returns the declaration, `available_data()` lists the keys,
`describe_data_sources()` prints the registry, and `fetch_input(key, dir)`
resolves an input, downloading it when it is absent, and returns the resolved
cache path. A declared SHA-256 (`DataSource.sha256`) is verified on download;
no source records one yet. `strict = false` lets the WOA reader return a
labelled modelled fallback for an unavailable climatology variable. The
manifest is the machine-readable half of this contract; `data_provenance`
writes the human-readable record of what a run actually read.

# Lakehouse and catalog

The shared registry root is read at call time from `default_storage.toml`:

```toml
[storage]
store_root = "../lakehouse/Tethys"
verify_checksum = true
```

Relative paths resolve against the package directory, so the root is the
workspace `projects/lakehouse/Tethys` regardless of the caller's working
directory. Products are organized in the medallion tiers -- raw, discretized,
modelled -- shared by the manifest and expressed through `DatasetEntry.tier`.

`TethysDataCatalog` is the product registry persisted at
`<lakehouse>/catalog.toml`. Each `DatasetEntry` records a key, variables,
spatial and vertical bounds, temporal coverage, source, location, format,
tier, producer, upstream lineage, priority, and a SHA-256 digest. The catalog
supports registration, update, unregistration, and queries by key, name,
variables, tier, producer, lineage, time, space, depth, format, and access
method. `dataset_location` resolves an entry to a filesystem path, and
`compute_lakehouse_checksum` digests a file or a Zarr group so a stored
product can be verified before it is trusted.

# Acquisition drivers

Drivers are functions of a declared source, not of a URL scattered through
caller code:

- *Bathymetry*: ETOPO 2022 through ERDDAP, CHS/NW Atlantic sounding
  compilation, and a product dispatcher (`bathymetry`, `bathymetry_dataset`,
  `bathymetry_field`, `bathymetry_arrays`) that resolves "which product" from
  coverage and keeps a domain on one sea floor [@ETOPO2022; @CHS].
- *Coastline*: Natural Earth line strings clipped to the domain
  [@NaturalEarth].
- *Atmosphere*: Open-Meteo 10 m winds converted to kinematic surface stress
  with the Large and Pond drag formulation [@OpenMeteo2023; @Large1981].
- *Hydrography*: WOA23 climatology and GLORYS/Copernicus reanalysis subsets
  for open boundary conditions [@WOA2023; @JeanMichel2021].
- *Tides*: TPXO9-Atlas harmonic constituents [@Egbert2002].

A URI scheme routes through `load_dataset`: `erddap://`, `copernicus://`,
`open_meteo://`, `woa23://`, `tides://`, and `natural_earth://` are registered
when the package loads. An unknown scheme or source is an error listing what is
registered.

# The regional cube

`RegionalCubeConfig` and `assimilate_regional_cube` combine the drivers into a
4D spatiotemporal cube -- longitude, latitude, depth, time -- on standard ocean
depths, with bathymetry, temperature, salinity, oxygen, and velocity fields
harmonized to one grid. The cube is the model-ready product at the top of the
assimilation chain, and the same storage and catalog machinery records it.

# Migration

The split is a move, not a fork. Tethys no longer includes the source tree,
exports its names, or registers its URI providers; TethysClimateData does all
three. Consumers add TethysClimateData to their project and import it.
Projects that only carry arrays, coordinates, geometry, or partitions keep
depending on Tethys alone. `default_storage.toml` moved with the storage code.

# Validation

The TethysClimateData suite covers the storage configuration, the source
registry, the catalog round trip, the regional cube's coordinate axes and
provenance, and reading an asymmetric bathymetry grid from a local Zarr
product, offline. Tethys's own suite was pruned of the moved tests and
passes independently. Downstream suites (TethysBathy, TethysHabitat,
TethysPlots, and the project segments of TethysFlow, TethysDrift, TethysPath,
and TethysBio) run against the new dependency.

# Discussion

The split leaves Tethys a pure geospatial foundation and gives data
provisioning a single owner. Two limitations are worth stating. The manifest
describes sources, not their contents: a stale cache is caught by validating
the recorded request against the cached product, and by checksum verification
where a digest is recorded, not by the registry alone. And the lakehouse
remains a convention enforced by helper functions rather than a database; the
catalog is the authority, and an artefact written outside it is invisible to
the ecosystem.

# References

::: {#refs}
:::
