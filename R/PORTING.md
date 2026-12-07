# Tethys R porting manifest

Source-of-truth: `Tethys.jl` in the parent directory. Each row records the R
target and its status. Statuses are **ported** (implemented), **partial**
(descriptor or subset implemented), and **planned** (not yet started).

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
| `core/opengrid.jl` | `R/geometry.R` | planned | Point-in-polygon and grid geometry. |
| `core/landmask.jl` | `R/geometry.R` | planned | Coastline/land masking via `sf`. |
| `core/bathy.jl` | `R/bathymetry.R` | planned | Bathymetric smoothing and interpolators via `terra`. |

## Storage drivers

| Julia source | R target | Status | Notes |
|---|---|---|---|
| `storage/StorageRegistry.jl` | `R/storage.R` | ported | Backend registry and URI inference. |
| `storage/common.jl` | `R/storage.R` | ported | Axis-name inference, default chunks, and declared-dimension checks. |
| `storage/zarr_backend.jl` | `R/storage_zarr.R` | planned | Map to the `pizzarr` package. |
| `storage/ncdatasets_backend.jl` | `R/storage_netcdf.R` | planned | Map to `ncdf4`. |
| `storage/geoparquet_backend.jl` | `R/storage.R` | ported | Read/write via `sf` and `arrow`. |
| `storage/arrow_backend.jl` | `R/storage.R` | ported | IPC read/write via `arrow`. |

## Functional API

| Julia source | R target | Status | Notes |
|---|---|---|---|
| `api/utils.jl` | `R/api.R` | planned | Small shared helpers. |
| `api/load.jl`, `api/save.jl` | `R/api.R` | planned | `load_dataset`, `save_dataset`. |
| `api/slice.jl`, `api/select.jl`, `api/index.jl` | `R/api.R` | planned | Subsetting and indexing. |
| `api/values.jl` | `R/api.R` | planned | Statistics and summaries. |
| `api/join.jl`, `api/aggregate.jl` | `R/api.R` | planned | Merge and aggregation. |
| `api/regrid.jl` | `R/api.R` | planned | Regridding via `terra`. |
| `api/storage.jl` | `R/storage.R` | planned | Hierarchical analytical storage. |
| `api/nested.jl` | `R/api.R` | planned | Nested/ragged containers. |
| `api/run_state.jl` | `R/run_state.R` | planned | Run-state tracking and purge. |

## Acquisition sources

| Julia source | R target | Status | Notes |
|---|---|---|---|
| `sources/Fetch/Download.jl` | `R/fetch.R` | planned | Map to `httr2` / `curl`. |
| `sources/coastline.jl`, `sources/bundled_coastline.jl` | `R/coastline.R` | planned | `sf` reading and bundled data. |
| `sources/bathymetry.jl` | `R/bathymetry.R` | planned | ETOPO/CHS ingestion via `terra`. |
| `sources/biodata.jl` | `R/biodata.R` | planned | Biological survey readers. |
| `sources/winds.jl` | `R/winds.jl` | planned | Open-Meteo winds via `httr2`. |
| `sources/woa23.jl` | `R/woa23.R` | planned | WOA23 hydrography via `terra`/`ncdf4`. |
| `sources/boundary.jl` | `R/boundary.R` | planned | Boundary tracer/velocity interpolators. |
| `sources/regrid_utils.jl` | `R/bathymetry.R` | planned | Shared regridding helpers. |
| `sources/Fetch/tides.jl` | `R/tides.R` | planned | TPXO9 ingestion. |
| `sources/Fetch/copernicus.jl` | `R/copernicus.R` | planned | Copernicus Marine subsetting via `httr2`. |
| `sources/manifest.jl` | `R/manifest.R` | planned | SHA-256 provenance manifest. |
| `sources/regional_cube.jl` | `R/regional_cube.R` | planned | Regional cube configuration and assimilation. |
| `sources/catalog.jl` | `R/catalog.R` | planned | `TethysDataCatalog` registry. |
| `sources/lakehouse.jl` | `R/storage.R` | planned | Lakehouse directory helpers. |
| `sources/storage.jl` | `R/storage.R` | planned | Source storage helpers. |

## Partitioning

| Julia source | R target | Status | Notes |
|---|---|---|---|
| `partitioning/partitioning.jl` | `R/partitioning.R` | planned | Subsystem includes. |
| `partitioning/columns.jl` | `R/partitioning.R` | ported | Spatial/temporal column resolvers. |
| `partitioning/spatial_units.jl` | `R/partitioning.R` | planned | Spatial unit assignment. |
| `partitioning/temporal.jl` | `R/partitioning.R` | partial | Discretization, time units, block CV, and local KDE; `assign_spatiotemporal_units` awaits `assign_spatial_units`. |
| `partitioning/geometry.jl` | `R/partitioning_geometry.R` | planned | Polygon extraction and centroids via `sf`. |
| `partitioning/hexmesh.jl` | `R/partitioning_hex.R` | planned | Hexagonal mesh construction. |
| `partitioning/spatial_graphs.jl` | `R/partitioning_graphs.R` | planned | Weights matrices and k-NN graphs via `spdep`/`Matrix`. |
| `partitioning/tessellation.jl` | `R/partitioning_tessellation.R` | planned | CVT/Lloyd relaxation and K-means. |

## Entry point

| Julia source | R target | Status | Notes |
|---|---|---|---|
| `Tethys.jl` | `R/zzz.R` | planned | Package-level exports and default registrations. |
