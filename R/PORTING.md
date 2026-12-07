# Tethys R porting manifest

Source-of-truth: `Tethys.jl` in the parent directory. Each row records the R
target and its status. Statuses are **ported** (implemented), **partial**
(descriptor or subset implemented), and **planned** (not yet ported). Planned
targets are present as comment-only placeholder files that state their purpose
and implementation plan.

The full port is large, so phases are ordered by dependency: core, then storage
drivers, then the functional API, then acquisition sources, then partitioning.

## Core

| Julia source | R target | Status | Notes |
|---|---|---|---|
| `core/types.jl` | `R/types.R` | ported | `Dimension`, `CoordinateSystem`, `TethysArray`, `TethysDataset`, `BackendCapabilities` as S3 classes. |
| `core/backends.jl` | `R/backends.R` | partial | URI scheme handling and capability defaults; concrete drivers pending. |
| `core/config.jl` | `R/config.R` | ported | TOML load/save and typed accessors (`RcppTOML` for parsing). |
| `core/cli.jl` | `R/cli.R` | ported | `parse_cli_args`, `print_cli_help`. |
| `core/coordinates.jl` | `R/coordinates.R` | ported | Axis lookup, depth conventions, slicing, CF time, `variables_like`. |
| `core/crs.jl` | `R/crs.R` | ported | Projection descriptors, rotated frame, vector rotation, UTM helpers, and bilinear reprojection; projected transforms delegate to `sf`/PROJ. |
| `core/operations.jl` | `R/operations.R` | ported | Slicing, point queries, joins, regridding, aggregation, and summary statistics. |
| `core/opengrid.jl` | `R/geometry.R` | ported | 2D/3D field regridding and buffer expansion. |
| `core/landmask.jl` | `R/geometry.R` | ported | Point-in-polygon, coastline loading, land and marine classification via `sf`. |
| `core/bathy.jl` | `R/bathymetry.R` | ported | Bathymetric smoothing, bivariate interpolator, and marine cell extraction/sampling. |

## Storage drivers

| Julia source | R target | Status | Notes |
|---|---|---|---|
| `storage/StorageRegistry.jl` | `R/storage.R` | ported | Backend registry and URI inference. |
| `storage/common.jl` | `R/storage.R` | ported | Axis-name inference, default chunks, and declared-dimension checks. |
| `storage/zarr_backend.jl` | `R/storage_zarr.R` | planned | Requires an R Zarr implementation (for example `pizzarr`) plus codec support for Blosc/Zstd chunks. |
| `storage/ncdatasets_backend.jl` | `R/storage_netcdf.R` | ported | Read/write via `ncdf4`. |
| `storage/geoparquet_backend.jl` | `R/storage.R` | ported | Read/write via `sf` and `arrow`. |
| `storage/arrow_backend.jl` | `R/storage.R` | ported | IPC read/write via `arrow`. |

## Functional API

| Julia source | R target | Status | Notes |
|---|---|---|---|
| `api/utils.jl` | `R/api.R` | ported | Backend resolution and source-provider registry. |
| `api/load.jl`, `api/save.jl` | `R/api.R` | ported | `load_dataset`, `save_dataset`, `close_dataset`. |
| `api/slice.jl`, `api/select.jl`, `api/index.jl` | `R/api.R` | ported | Slicing, bbox/indices selection, nearest lookup, and indexing. |
| `api/values.jl` | `R/api.R` | ported | `sample_dataset`, `sample_profile`, `sample_timeseries`. |
| `api/join.jl`, `api/aggregate.jl` | `R/api.R` | ported | `merge_datasets`, `aggregate_dataset` (`join_datasets` lives in `R/operations.R`). |
| `api/regrid.jl` | `R/api.R` | ported | `regrid_dataset`, `regrid_dataset_regular`. |
| `api/storage.jl` | `R/storage_hierarchical.R` | planned | Hierarchical analytical storage (placeholder). |
| `api/nested.jl` | `R/api_nested.R` | planned | Nested/ragged containers (placeholder). |
| `api/run_state.jl` | `R/run_state.R` | planned | Run-state tracking and purge. |

## Acquisition sources

| Julia source | R target | Status | Notes |
|---|---|---|---|
| `sources/Fetch/Download.jl` | `R/sources_fetch.R` | planned | Map to `httr2` / `curl` (placeholder). |
| `sources/coastline.jl`, `sources/bundled_coastline.jl` | `R/sources_coastline.R` | planned | `sf` reading and bundled data (placeholder). |
| `sources/bathymetry.jl` | `R/sources_bathymetry.R` | planned | ETOPO/CHS ingestion via `terra` (placeholder). |
| `sources/biodata.jl` | `R/sources_biodata.R` | planned | Biological survey readers (placeholder). |
| `sources/winds.jl` | `R/sources_winds.R` | planned | Open-Meteo winds via `httr2` (placeholder). |
| `sources/woa23.jl` | `R/sources_woa23.R` | planned | WOA23 hydrography via `terra`/`ncdf4` (placeholder). |
| `sources/boundary.jl` | `R/sources_boundary.R` | planned | Boundary tracer/velocity interpolators (placeholder). |
| `sources/regrid_utils.jl` | `R/sources_regrid.R` | planned | Shared regridding helpers (placeholder). |
| `sources/Fetch/tides.jl` | `R/sources_fetch.R` | planned | TPXO9 ingestion (placeholder). |
| `sources/Fetch/copernicus.jl` | `R/sources_fetch.R` | planned | Copernicus Marine subsetting via `httr2` (placeholder). |
| `sources/manifest.jl` | `R/sources_manifest.R` | planned | SHA-256 provenance manifest (placeholder). |
| `sources/regional_cube.jl` | `R/sources_regional_cube.R` | planned | Regional cube configuration and assimilation (placeholder). |
| `sources/catalog.jl` | `R/sources_catalog.R` | planned | `TethysDataCatalog` registry (placeholder). |
| `sources/lakehouse.jl` | `R/storage_hierarchical.R` | planned | Lakehouse directory helpers (placeholder). |
| `sources/storage.jl` | `R/storage_hierarchical.R` | planned | Source storage helpers (placeholder). |

## Partitioning

| Julia source | R target | Status | Notes |
|---|---|---|---|
| `partitioning/partitioning.jl` | `R/partitioning.R` | ported | Subsystem includes; the R sources mirror the split across `R/partitioning*.R`. |
| `partitioning/columns.jl` | `R/partitioning.R` | ported | Spatial/temporal column resolvers. |
| `partitioning/spatial_units.jl` | `R/partitioning_spatial_units.R` | planned | Spatial unit assignment (placeholder). |
| `partitioning/temporal.jl` | `R/partitioning.R` | partial | Discretization, time units, block CV, and local KDE; `assign_spatiotemporal_units` awaits `assign_spatial_units`. |
| `partitioning/geometry.jl` | `R/partitioning_geometry.R` | planned | Polygon extraction and centroids via `sf` (placeholder). |
| `partitioning/hexmesh.jl` | `R/partitioning_hex.R` | planned | Hexagonal mesh construction (placeholder). |
| `partitioning/spatial_graphs.jl` | `R/partitioning_graphs.R` | ported | Weights matrices, k-NN/radius graphs, connectivity bridging, BYM2 factor, and edge/degree extraction. |
| `partitioning/tessellation.jl` | `R/partitioning_tessellation.R` | planned | CVT/Lloyd relaxation and K-means (placeholder). |

## Entry point

| Julia source | R target | Status | Notes |
|---|---|---|---|
| `Tethys.jl` | `R/zzz.R` | planned | Package-level exports and default registrations (placeholder). |
