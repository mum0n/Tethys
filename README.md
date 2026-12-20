# TethysBathy.jl

Bathymetry and coastline data repository for the Tethys ecosystem.

TethysBathy is the one place the Tethys* projects acquire, store, standardize,
and assimilate sea-floor and shoreline data. It keeps a single local
repository in the shared lakehouse (`lakehouse/TethysBathy`), records
provenance and checksums for every product, and plots through TethysPlots.

```
Tethys        geospatial model, storage backends, CRS, geometry, sources
TethysPlots   static (Plots.jl) and interactive (Leaflet) graphics, Makie extension
TethysBathy   bathymetry + coastline repository and assimilation   <- this package
TethysFlow    hydrodynamics      TethysDrift  Lagrangian transport
TethysPath    movement models    TethysBio    individual-based ecology
```

## What it consolidates

Bathymetry and shoreline handling had grown across the ecosystem: acquisition
drivers and bundled rings in `Tethys`, grid conditioning in `TethysFlow`,
store reading in `TethysDrift`, basemap services in `TethysBio`. TethysBathy
owns that surface instead:

- one source registry with provenance, licence, datum, and priority per product;
- one lakehouse repository with a catalog, SHA-256 checksums, and
  raw / processed / derived tiers;
- one assimilation pipeline (standardize -> regrid -> datum harmonize ->
  merge -> quality control -> smooth -> store);
- one coastline representation (rings <-> GeoParquet tables) and geometry
  toolkit (masking, distance to shore, simplification, deduplication);
- migration helpers that discover legacy artefacts under other projects and
  consolidate duplicates into the repository.

The sister libraries keep their own responsibilities: Tethys stays the
general geospatial foundation, TethysPlots stays the visualization layer.
Bathymetry-specific graphics were added there (`plot_bathymetry`,
`plot_coastline`, `makie_bathymetry`, `makie_coastline`) so this package only
orchestrates.

## Installation

```julia
using Pkg
Pkg.develop(path = "Tethys")
Pkg.develop(path = "TethysPlots")
Pkg.develop(path = "TethysBathy")
```

The package is normally used from the workspace where the sibling projects
live; `[sources]` entries in `Project.toml` resolve Tethys and TethysPlots from
their local paths.

## Quick start

```julia
using TethysBathy

# The repository lives at lakehouse/TethysBathy by default.
repo = BathyRepository()

# Ingest and standardize a source (ETOPO is fetched through Tethys).
raw = ingest_source!(repo, :etopo; region = (-64.0, -62.0, 43.0, 45.0))
standardize_product!(repo, :etopo; region = (-64.0, -62.0, 43.0, 45.0))

# Assimilate several sources onto a 0.1 degree grid.
config = assimilation_config(
    region = (-64.0, -62.0, 43.0, 45.0),
    resolution_deg = 0.1,
    sources = [:etopo, :multibeam],
    blend = :priority,
    datum_offsets = Dict("Chart Datum" => 2.5),
    key = :shelf_bathymetry,
)
product = assimilate_bathymetry(
    repo;
    config = config,
    paths = Dict(:multibeam => "inputs/multibeam_survey.zarr"),
)

# Coastline operations and assimilation.
rings = coastline_bundle(repo; region = (-66.0, -59.0, 42.0, 47.0))
mask = land_mask(product.data.variables["lon"].data,
                 product.data.variables["lat"].data, rings)
coast = assimilate_coastline(repo; region = (-66.0, -59.0, 42.0, 47.0))

# Plotting (TethysPlots methods, extended for products).
plot_bathymetry(product; hillshade = true, contours = true)
plot_coastline(coast)
```

The same workflow from the shell:

```bash
make sources   # print the source registry
make data DATA_FLAGS=--dry-run          # print the acquisition plan
make data                              # acquire, standardize and assimilate
make repo                              # describe the local repository
```

`make data` reads `REGION`, `RESOLUTION_ARCSEC`, `DATA_SOURCES`, `DATA_KEY`,
`COASTLINE_KEY`, `DATA_BLEND`, `DATA_PATHS`, `DATA_DATUM_OFFSETS` and
`DATA_FLAGS` (see the Makefile header). Mixing vertical datums requires an
explicit offset for every datum, for example
`DATA_DATUM_OFFSETS="MSL=0.0,Chart Datum=1.5"`; the script refuses the run
before downloading anything when one is missing.

## Repository layout

The repository follows the medallion tiers of the shared lakehouse, expressed
through `DatasetEntry.tier`:

```
lakehouse/TethysBathy/
├── catalog.toml          registry: key, source, bounds, tier, checksum, lineage
├── raw/                  unaltered acquisition, one artefact per source
├── processed/            standardized elevation fields and ring tables
└── derived/              assimilated, quality-controlled products
```

Tier spellings are normalized (`bronze` -> `raw`, `silver`/`standardized` ->
`processed`, `gold`/`assimilated` -> `derived`) by `resolve_tier`. The location
is configured in `default_storage.toml`:

```toml
[storage]
store_root = "../lakehouse/TethysBathy"
verify_checksum = true
```

## Data conventions

- Elevation is metres, positive up. The sea floor is negative, land is
  non-negative, and mean sea level is zero. Water depth is `-elevation`.
- A region is `(lon_min, lon_max, lat_min, lat_max)` in degrees East/North,
  the same ordering as `DatasetEntry.spatial_bounds`.
- Gridded products are `TethysDataset`s whose `elevation` variable spans
  `:lon`/`:lat` in that order.
- Coastline products are `TethysDataset`s over a `:points` axis with `name`,
  `code`, and `geometry` variables; a ring is `(name, code, lons, lats)`.
- Sources on different vertical datums are never merged silently: the pipeline
  requires an explicit `datum_offsets` entry for each datum or refuses the run.

## Source registry

`BATHY_SOURCES` declares each provider (`bathy_source(:etopo)`,
`describe_bathy_sources()`). Tethys-backed products are fetched through
Tethys; local archives (`:gebco`, `:multibeam`, `:gshhg`) are ingested from a
file path; trackline CSV/XYZ files are parsed and binned by
`read_trackline_table` and `grid_trackline_points`. Unknown sources raise with
the registered keys rather than falling back to a global model.

Resolution is kept native where the source has one: CHS soundings are gridded
at 15 arc seconds ($1/240$ degree). Coverage is explicit. Inside the NW
Atlantic survey box (`lon ∈ [-72, -42]`, `lat ∈ [40, 64]`) the soundings are
the default; outside it ETOPO 2022 is used and the resolver says so. A
regional source requested outside its soundings, or one that fails to
acquire, falls back to ETOPO only with a warning naming both.

To seed the repository from a local sounding archive at native resolution:

```julia
seed_soundings!(BathyRepository();
    path = "../lakehouse/GeoData/raw/northwest_atlantic_chs_15arcsec_soundings.parquet",
    source = :nwa, key = :nwa_15arcsec,
    resolution_deg = NATIVE_NWA_RESOLUTION_DEG)
```

The same call is scripted in `scripts/seed_nwa.jl`.

The script accepts the archive path plus `--key`, `--source`,
`--resolution-arcsec`, `--region` (`lon_min,lon_max,lat_min,lat_max`),
`--datum`, `--store`, `--force`, and `--dry-run`, so a seeding run is
reproducible from its command line. See `scripts/README.md`.

## Assimilation

`assimilate_bathymetry` resolves sources, reuses stored products unless forced,
regrids each source with `Tethys.regrid_dataset_regular`, applies datum
offsets, and blends the layers:

| `blend` | Rule |
| :--- | :--- |
| `:priority` | highest-priority source per cell (default) |
| `:weighted` | weight-normalized mean of available sources |
| `:mean` | unweighted mean |
| `:maximum_depth` | deepest available elevation |
| `:minimum_depth` | shallowest available elevation |

The merged field then passes `qa_bathymetry`: neighbour-median despiking,
physical depth bounds, and optional gap filling. Every corrective count is
stored in the product attributes together with the per-source contribution
counts, datum offsets, and blend method.

## Consumer resolution

Sister projects call `resolve_bathymetry` / `resolve_bathymetry_field` and
`resolve_coastline` instead of choosing products themselves. A request is
answered from the repository when a stored product covers the region (and,
when `resolution_deg` is given, is at least as fine as requested); otherwise
the preferred source is acquired through the registered drivers,
standardized, stored, and returned. Coastline resolution accepts an explicit
`fallback` (`:bundled` or a ring vector) only when the caller asks for one.
TethysFlow and TethysDrift use these entry points, so their run-local
artefacts are caches rather than sources of truth.

## Terrain derivatives

`terrain_derivatives(ds; variables, window)` derives and labels physical
fields from a product's elevation:

| variable | units | definition |
| :--- | :--- | :--- |
| `:depth` | m | `max(0, -elevation)` |
| `:slope` | degrees | gradient magnitude with latitude-corrected metric spacing |
| `:curvature` | 1/m | Laplacian of elevation |
| `:roughness` | m | moving-window standard deviation of depth |
| `:relief` | m | moving-window depth range |
| `:range_km` | km | spatial range where the depth autocovariance asymptotes |
| `:local_variance` | m² | window variance normalizing the range estimate |
| `:local_sd` | m | square root of the local variance |
| `:matern_nu` | -- | fitted Matérn smoothness |

The local range grows the window over increasing radii, bins the semivariogram
by distance, normalizes by the window variance, and accepts the range once it
stabilizes and the sill is reached. It is the expensive field, so it is
computed on request (`variables = [:range_km]`) rather than by default.
Assimilated products carry the standard fields; `ensure_terrain!` adds fields
to a stored product, and `request_terrain(repo, region; variables)` returns
precomputed fields or computes missing ones on the requested subset.

`local_spatial_range` has two estimators: `method = :box` is the exact
sliding-window convolution via summed-area tables, and `method = :tile_fft`
computes each tile's full autocorrelation with one 2D FFT pair,
$\mathcal{F}^{-1}(|\mathcal{F}(z)|^2)$, and spreads the tile estimate from its
centre. The test suite validates the tile estimator against the exact one.
For ranges beyond about 100 km -- several hundred 15-arc-second cells -- the
exact lag set becomes impractical, and `:tile_fft` with a tile at least
`2R + 1` cells wide is the intended route.

Access from another project:

```julia
using TethysBathy

repo = BathyRepository()

# Region request: reads precomputed fields, computes missing ones on the subset.
terrain = request_terrain(repo, (-64.0, -62.0, 43.0, 45.0);
                          variables = [:depth, :slope, :curvature, :range_km],
                          range_options = (method = :tile_fft, tile_size = 401))
terrain.lon, terrain.lat
terrain.fields[:slope]          # (nlon, nlat)
terrain.fields[:range_km]       # km, NaN where no asymptote
terrain.fields[:local_variance] # m^2, stored with the range

# Persist the fields a project uses repeatedly into the stored product.
ensure_terrain!(repo, :nwa_15arcsec; variables = [:slope, :curvature])

# Or inspect a product directly.
product = load_product(repo, :nwa_15arcsec)
haskey(product.data.variables, "slope") && product.data.variables["slope"].data

# Low level, without the repository.
local_spatial_range(depth_matrix, lon, lat; method = :tile_fft)
terrain_derivatives(elevation_matrix, lon, lat; variables = [:range_km])
```

Downstream packages wrap the same calls: TethysHabitat's
`terrain_covariates(ds; names, range_options)` turns them into habitat
predictors.

## Coastline

Rings are the shared Tethys representation. TethysBathy converts them to and
from GeoParquet tables (`coastline_table`, `coastline_dataset`,
`coastline_rings`), filters and simplifies them (`filter_rings_by_region`,
`simplify_rings`), deduplicates them (`merge_rings`), rasterizes containment
with Tethys ray casting (`land_mask`, `land_fraction`), and measures distance
to shore by haversine segment projection (`distance_to_coast`,
`nearest_coast_point`, `coastline_length_km`).

## Consolidation

`discover_legacy_products(roots)` scans directories for bathymetry/coastline
artefacts left by other projects, `migrate_legacy_products!` copies them into
the repository, `consolidate_duplicates!` deactivates byte-identical entries
(keeping the highest priority / tier), and `merge_repository!` folds one
repository into another. Nothing is deleted unless `delete_files = true` is
explicitly passed.

## Testing

```julia
julia --project=TethysBathy -e 'using Pkg; Pkg.test()'
```

The suite is offline: synthetic elevation fields, temporary repositories, and
local trackline files exercise the repository, assimilation, coastline,
migration, and plotting paths. Network fetches are not part of the tests.

## Documentation

- `TethysBathy.md` -- architecture and methods, built to PDF/HTML with pandoc.
- `docs/` -- not used; the manuscript file is the documentation.
