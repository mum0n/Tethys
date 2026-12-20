# TethysClimateData.jl

Data assimilation and access layer for the Tethys ecosystem.

TethysClimateData owns the acquisition drivers, provenance manifest, lakehouse
layout, catalog, and regional environmental cube that were previously part of
Tethys.jl. It is the single data-provisioning entry point for every Tethys*
project: bathymetry, coastline, winds, hydrography, tides, and Copernicus
physics are resolved here, recorded in the manifest, and stored in the shared
lakehouse.

```
Tethys              data model, storage backends, CRS, geometry, partitioning
TethysClimateData   acquisition, provenance, catalog, lakehouse   <- this package
TethysBathy         bathymetry and coastline repository
TethysHabitat       habitat characterization repository
TethysFlow, TethysDrift, TethysPath, TethysBio, ...
```

## What it provides

- Acquisition drivers for ETOPO/ERDDAP bathymetry, CHS/NW Atlantic soundings,
  Natural Earth coastlines, Open-Meteo winds, WOA23 hydrography, TPXO9 tides,
  Copernicus Marine physics, and CDS atmospheric reanalysis.
- `DATA_SOURCES`: the provenance registry (title, kind, URL, cache path,
  license, keyless access, SHA-256 verified when a digest is recorded) and
  `fetch_input`.
- The medallion lakehouse location (`store_root`, `store_path`,
  `storage_config`) configured by `default_storage.toml`.
- `TethysDataCatalog` and `DatasetEntry`: the shared product registry with
  tiers, lineage, checksums, and query verbs.
- `assimilate_regional_cube` and `RegionalCubeConfig`: a 4D spatiotemporal
  environmental cube on standard ocean depths.

## Installation

```julia
using Pkg
Pkg.develop(path = "Tethys")
Pkg.develop(path = "TethysClimateData")
```

## Access

```julia
using TethysClimateData

# What is available, and where does it live?
available_data()
describe_data_sources()
store_root()

# Resolve a declared input, downloading it when absent.
bathymetry_file = fetch_input(:bathymetry, "inputs")

# Named environmental products.
ds = bathymetry_dataset(; source = :etopo, lon_range = (-64.0, -62.0),
                        lat_range = (43.0, 45.0))
rings = SCOTIAN_SHELF_COASTLINE

# The shared catalog.
catalog = TethysDataCatalog(default_catalog_path())
```

`load_dataset("erddap://...")` and the other provider URIs are registered when
TethysClimateData loads, so a project that depends on it can address sources by
URI anywhere in the ecosystem.

## Storage

`default_storage.toml` declares the shared registry:

```toml
[storage]
store_root = "../lakehouse/Tethys"
verify_checksum = true
```

The root resolves relative to this package, so it is the workspace
`projects/lakehouse/Tethys` regardless of the caller's working directory.

## Testing

```julia
julia --project=TethysClimateData -e 'using Pkg; Pkg.test()'
```

The suite covers storage configuration, the source registry, the catalog
round trip, the regional cube axes and provenance, and bathymetry grid
access; it is offline.
