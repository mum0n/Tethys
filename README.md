# Tethys

Foundational geospatial data model, coordinate reference systems, hierarchical analytical lakehouse storage, automated spatial and spatiotemporal partitioning, and environmental data ingestion engine for the Tethys ecosystem.

For the complete API specification, mathematical foundations, architectural review, guided walkthrough of core workflows, and reproducible examples, see [Tethys API & User's Manual](Tethys.md).

---

## Subsystem Highlights

- **Core Multidimensional Data Model**: Backend-agnostic `TethysDataset` and `TethysArray` with formal axis `Dimension` metadata and `CoordinateSystem`.
- **Hierarchical Lakehouse Storage**: Medallion architecture (bronze, silver, gold) with pluggable backends for Zarr (`Zarr.jl`), NetCDF/NCZarr (`NCDatasets.jl`), GeoParquet (`Parquet2.jl`), and Apache Arrow IPC (`Arrow.jl`), plus unified `write_data`/`read_data` (automatically selecting optimal backends for `TethysDataset`, nested containers, and ragged arrays) and `TethysStorage`.
- **Geodesy & Projections**: Native integration with `CoordRefSystems.jl` supporting Geographic, Universal Transverse Mercator (UTM), Lambert Conformal Conic, Mercator, and shelf-aligned rotated oceanographic grid frames.
- **Computational Geometry & Marine Masking**: High-resolution shoreline buffering, polygon containment testing via ray-casting, bathymetric smoothing to constrain barotropic gravity wave speed, and hypertidal dampening.
- **Physical Data Ingestion (`TethysClimateData` & `TethysBathy` submodules)**: Automated fetchers and assimilation workflows for ETOPO 2022 bathymetry, CHS soundings, Copernicus Marine GLORYS12V1 physics, WOA23 hydrography, Open-Meteo surface winds, and TPXO9 tidal velocity atlas. `DataSource.sha256` supports SHA-256 verification on download once digests are populated (bundled source definitions do not yet carry recorded digests).
- **Spatial & Spatiotemporal Partitioning**: Hexagonal honeycomb tessellation, Centroidal Voronoi Tessellation (CVT) via Lloyd's relaxation, K-means partitioning, connected spatial graph construction (`spatial_weights_matrix`), island bridging via KD-tree nearest neighbors, and BYM2 spectral scaling factor ($\tau$) computation.
- **Visualization Layer (`TethysPlots` submodule)**: Consolidated plotting and mapping submodule re-exported by `using Tethys`, providing static vector figures (`Plots.jl`) and interactive Leaflet GIS dashboards (`Leaflet.js`), with optional weak-dependency extensions for `Makie` (`TethysPlotsMakieExt`) and `Shapefile` (`TethysShapefileExt`).
- **Catalog & Provenance**: `TethysDataCatalog` registry and deterministic pipeline artifact management (`purge_run_state`).

---

## Installation

```julia
using Pkg
Pkg.activate(".")
Pkg.instantiate()
```

---

## Basic Usage

```julia
using Tethys

# Build hexagonal mesh over study area
mesh = build_hex_mesh((-65.0, -60.0, 42.0, 45.0); cell_size_km = 30.0)

# Build sparse spatial weights matrix
W = spatial_weights_matrix(mesh.centroids_lonlat; method = :knn, k = 6)

# Compute BYM2 scaling factor for spatial priors
tau = scaling_factor_bym2(W)
```

---

## CIOOS Atlantic ERDDAP Observation Ingestion, QC, and Source-Bias Auditing

`TethysClimateData` ingests three open CIOOS Atlantic ERDDAP hydrographic archives via `tabledap` (`src/climatedata/sources/cioos_erddap.jl`) and harmonizes them with the Tier-1 legacy bottom-temperature archive (`scotian_shelf_bottom_temperature_surveys_1970_2025.parquet`) for `TethysFlow` assimilation and groundtruthing:

- **AZMP CTD profiles (`:azmp_ctd`)**: `bio_atlantic_zone_monitoring_program_ctd` (1997 to present; rosette downcasts at ~1 dbar resolution).
- **Ecosystem Survey CTD profiles (`:ecosystem_survey_ctd`)**: `bio_maritimes_region_ecosystem_survey_ctd` (1996 to present; rosette downcasts).
- **AZMP Moored CTD time series (`:azmp_moored_ctd`)**: `bio_atlantic_zone_monitoring_program_moored_ctd` (2000 to 2023; ~30 min fixed moorings).

### Cleaning, Thinning, and Deduplication Method

1. **Incremental Tier-1 caching**: `fetch_cioos_erddap` queries ERDDAP `tabledap` one calendar year at a time with server-side column projection, domain bounds, and `profile_direction="downward"`, caching raw tables to `lakehouse/Tethys/raw/cioos/<dataset_key>/year=YYYY.parquet`. Already-cached past years are skipped on subsequent runs.
2. **SeaDataNet P01 coalescing and QC**: `clean_cioos_observations` coalesces temperature (`TEMPP901` -> `TEMPS901` -> `TEMPPR01` -> `0.99976 * TEMPP681`, with secondary `*02` sensor fallback), salinity (`PSALST01` -> `PSLTZZ01`), and depth (`depth` -> UNESCO 1983 pressure-to-depth from `PRESPR01`). Profile rows require IODE flags `1` (correct) or `5` (modified). All sources pass UNESCO seawater freezing-point bounds ($T \ge T_{\text{freeze}}(S, p) - 0.1^\circ\text{C}$, $T \le 30^\circ\text{C}$) and shelf salinity bounds ($10 \le S \le 38\text{ PSU}$).
3. **Despiking and resolution matching**: Unflagged moored series are despiked per `(station_id, round(depth))` with a 48 h rolling-median MAD filter (`despike_mooring_series`) and aggregated to daily means (`aggregate_mooring_observations`) to suppress internal-tide aliasing. High-resolution 1 dbar CTD profiles are bin-averaged onto 5 m vertical bins (`thin_profile_observations`), with the deepest valid level per cast extracted into the bottom table (`extract_bottom_from_profiles`).
4. **Source-priority deduplication and pairwise bias audit**: `deduplicate_observations` groups overlapping records into `(0.01° lon, 0.01° lat, 1 h, 2 m)` buckets and retains the highest-priority source (`cioos_azmp_ctd` > `cioos_ecosystem_survey_ctd` > `cioos_azmp_moored_ctd` > `legacy_profile` > `legacy_bottom_temperature`). Every retained row preserves `source`, `station_id` (CIOOS station or legacy project name), and `cast_id`. Signed pairwise overlaps (`other - ref`) are summarized in `deduplication_audit.json` (`pairwise_bias_T`, `pairwise_bias_S`, `subsource_bias_T`) so systematic instrument or survey biases can be quantified and removed via `apply_source_bias_correction!` (in `Tethys`) or `[observations.source_bias_T]` / `[observations.source_bias_S]` (in `TethysFlow`).

### Command-Line Sync

```powershell
julia --project=. scripts/sync_cioos_observations.jl --years=1996:2026
```

This writes year-partitioned Parquet stores to `lakehouse/Tethys/ingested/observations/{profiles,bottom,moorings}/year=YYYY.parquet` along with `deduplication_audit.json`.
