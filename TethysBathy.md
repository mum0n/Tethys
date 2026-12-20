---
title: "TethysBathy.jl: A Bathymetry and Coastline Data Repository for the Tethys Ecosystem"
subtitle: "Source assimilation, lakehouse consolidation, and sea-floor visualization"
author:
  - name: Jae S. Choi
    affiliation: Bedford Institute of Oceanography, Fisheries and Oceans Canada, Dartmouth, Nova Scotia, Canada
    email: choi.jae.seok@gmail.com
    orcid: 0000-0003-3632-5723
date: "December 2026"
abstract: |
  Bathymetry and shoreline data arrive from incompatible providers: global
  relief models on mean sea level, hydrographic soundings on chart datum,
  multibeam swaths in survey-local coordinates, and shoreline databases as
  open line strings. Each Tethys* project previously carried its own copy of
  the acquisition, conditioning, and storage logic, and the same sea floor
  could be found in several stores under different names. TethysBathy.jl
  consolidates that surface into one repository. It declares sources in a
  registry with provenance, licence, vertical datum, and priority; stores
  products in the shared lakehouse across raw, processed, and derived tiers
  with SHA-256 checksums and a catalog; standardizes heterogeneous inputs to
  one elevation convention; harmonizes them onto a common grid and datum; and
  assimilates them by priority, weighting, or depth extrema, followed by
  spike removal, depth bounding, and gap filling. Coastline rings are a
  first-class type with conversion to and from GeoParquet, raster land
  masking, distance-to-shore computation, simplification, and deduplication.
  Migration helpers discover legacy artefacts in other projects and collapse
  byte-identical duplicates. Plotting is delegated to TethysPlots.jl, where
  bathymetry and coastline primitives were added for both the Plots.jl and
  Makie backends. This paper documents the architecture, the numerical
  conventions, and the public API.
keyword: |
  Keywords: Bathymetry, Coastline, Data lakehouse, Data assimilation,
  Provenance, Vertical datum, Julia, Reproducible research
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

Sea-floor data are assembled from products that were never designed to agree
with one another. A global relief model supplies a complete but smoothed
surface on mean sea level [@ETOPO2022]. A hydrographic service supplies
survey soundings on chart datum, precise where a vessel passed but sparse
elsewhere [@CHS]. A multibeam survey supplies dense swaths in a local frame
with an unknown offset. A shoreline database supplies open line strings that
must be closed before they can enclose land [@NaturalEarth]. Using them
together requires deciding which product wins in an overlap, what datum each
is on, which cells are actually covered, and how the result is recorded so
that a later run can reproduce it.

The Tethys ecosystem grew around these questions in separate projects.
Tethys.jl [@Choi2026Tethys] provides the geospatial foundation: a
multidimensional data model, storage backends for Zarr, NetCDF, GeoParquet,
and Arrow [@ZarrSpec; @ApacheParquet; @ApacheArrow], coordinate reference
systems [@CoordRefSystems], computational geometry, and acquisition drivers.
TethysPlots.jl [@Choi2026TethysPlots] provides visualization. Downstream
projects -- TethysFlow for hydrodynamics, TethysDrift for Lagrangian
transport, TethysPath for movement models, TethysBio for individual-based
ecology, TethysBayes and TethysPop for inference -- each needed bathymetry
and each solved the same problems again.

TethysBathy.jl is the consolidation. It owns bathymetry and coastline as a
data domain: one source registry, one lakehouse repository, one assimilation
pipeline, one ring representation, and one set of migration tools. The design
principles match the rest of the ecosystem.

- *One repository.* Every product lives under a single configured root with
  a catalog that records its source, tier, bounds, checksum, priority, and
  lineage.
- *Explicit failure.* Unknown sources, unconfigured datum mixes, checksum
  mismatches, and non-overlapping regions raise informative errors. No
  request silently falls back to a different product.
- *Tethys first.* Storage, regridding, ray casting, masking, and smoothing
  are Tethys functions. TethysBathy adds only bathymetry-specific
  orchestration, and graphics belong to TethysPlots.

The remainder of this paper describes the architecture (Section 2), the data
model (Section 3), the repository (Section 4), the source registry
(Section 5), standardization and harmonization (Section 6), assimilation
(Section 7), quality control (Section 8), coastline operations (Section 9),
consolidation of legacy data (Section 10), visualization (Section 11),
configuration (Section 12), and validation (Section 13).

# Architecture

The package is a Julia module organized by responsibility:

```
TethysBathy/
|-- Project.toml
|-- default_storage.toml        # store_root and checksum policy
|-- src/
|   |-- TethysBathy.jl         # module, includes, exports
|   |-- core/
|   |   |-- types.jl          # BathySource, BathyProduct, AssimilationConfig
|   |   |-- regions.jl        # geographic window algebra
|   |   |-- datasets.jl       # canonical elevation/coastline containers
|   |   `-- config.jl         # validation and TOML persistence
|   |-- derived/
|   |   `-- terrain.jl        # depth, slope, curvature, variability, range
|   |-- storage/
|   |   |-- lakehouse.jl      # store root resolution
|   |   |-- repository.jl     # catalog-backed product store
|   |   `-- migration.jl      # legacy discovery, deduplication
|   |-- sources/
|   |   |-- manifest.jl       # source registry
|   |   `-- drivers.jl        # acquisition and ingestion
|   |-- coastline/
|   |   |-- coastline.jl      # ring <-> dataset conversion
|   |   `-- operations.jl     # mask, distance, simplify, dedup
|   |-- assimilation/
|   |   |-- harmonize.jl      # standardization, regridding, datum offsets
|   |   |-- merge.jl          # overlap resolution with provenance
|   |   |-- quality.jl        # despike, depth bounds, gap filling
|   |   `-- pipeline.jl       # end-to-end runs
|   `-- resolve.jl            # consumer entry points (repo first)
|-- scripts/
|   |-- README.md             # script usage
|   |-- build_data.jl        # acquire and assimilate the registered data sets
|   `-- seed_nwa.jl           # populate the repository from a sounding archive
|-- test/runtests.jl
`-- TethysBathy.md
```

The dependency direction is `TethysBathy -> TethysPlots -> Tethys`. TethysBathy
never re-implements a Tethys primitive: containment is
`Tethys.point_in_polygon`, masking is `Tethys.is_marine_water` and
`Tethys.extract_marine_cells`, regridding is `Tethys.regrid_dataset_regular`,
smoothing is `Tethys.smooth_bathymetry`, storage is `Tethys.save_dataset` and
`Tethys.read_data`, and provenance is `TethysClimateData.TethysDataCatalog`.

# Data model and conventions

## Elevation convention

All bathymetric values are metres, positive up:

$$
z(\lambda, \varphi) =
\begin{cases}
< 0, & \text{water column, depth } h = -z,\\
= 0, & \text{mean sea level / shoreline},\\
> 0, & \text{terrestrial elevation}.
\end{cases}
$$

Keeping the physical sign (elevation, not depth) means the same field can be
used for land masking, smoothing, and interpolation without sign flips, and
that a land cell is represented by the same number in every product.

## Geographic windows

A region is the tuple

$$
R = (\lambda_{\min}, \lambda_{\max}, \varphi_{\min}, \varphi_{\max}),
$$

in degrees East and North, matching `DatasetEntry.spatial_bounds`. The helpers
in `core/regions.jl` normalize inverted bounds, test containment and
intersection, compute unions and areas, and generate regular axes

$$
\lambda_i = \lambda_{\min} + (i - 1)\Delta,\quad
\varphi_j = \varphi_{\min} + (j - 1)\Delta,
$$

rejecting a window narrower than one cell instead of returning a degenerate
grid.

## Product records

`BathySource` declares a provider: key, title, kind
(`:gridded`, `:soundings`, `:multibeam`, `:trackline`, `:points`, `:coastline`),
URLs, licence, nominal resolution, vertical datum, priority, and access
requirements. `BathyProductMeta` is the catalog record of a stored product.
`BathyProduct{D}` pairs that record with its payload `D`, always a
`TethysDataset`: gridded products carry `:lon`/`:lat` axes, coastline tables
carry a `:points` axis with a `geometry` column.

# The repository and lakehouse

## Location

The repository root is read at call time from `default_storage.toml`:

```toml
[storage]
store_root = "../lakehouse/TethysBathy"
verify_checksum = true
```

A relative root resolves against the package directory, so the default names
`projects/lakehouse/TethysBathy` regardless of the caller's working directory.
Nothing is baked into the precompiled image; relocating the repository is a
one-file edit.

## Tiers

Products occupy the medallion tiers of the shared lakehouse, expressed through
`DatasetEntry.tier`:

- *raw* (bronze): unaltered acquisition, one artefact per source;
- *processed* (silver): standardized elevation fields and ring tables;
- *derived* (gold): assimilated, quality-controlled products.

The spellings are normalized by `resolve_tier`, so `:bronze`, `:silver`,
`:gold`, `:standardized`, and `:assimilated` all map onto the canonical
`:raw`, `:processed`, `:derived`.

## Catalog and checksums

`BathyRepository` wraps a `TethysDataCatalog` persisted at
`<root>/catalog.toml`. Each stored product is registered with

- a unique key,
- the contributing source and payload kind,
- spatial bounds and variable names,
- the tier and priority,
- the list of upstream keys (`derived_from`),
- the SHA-256 digest of the artefact.

The digest is computed over the file, or over the sorted constituent files of
a Zarr group with a schema header, by
`TethysClimateData.compute_lakehouse_checksum`. `load_product` recomputes it before the
payload is trusted:

$$
\text{accept} \iff H(\text{artefact}) = H_{\text{catalog}},
\qquad H = \operatorname{SHA256}_{\text{schema-v1}}.
$$

A mismatch is an error, not a warning: the data changed outside the
repository, and returning it would make every downstream product unattributable.

# Source registry and acquisition

`BATHY_SOURCES` declares the known providers, and spellings are resolved
through `SOURCE_ALIASES`:

| key | kind | datum | priority | access |
| :--- | :--- | :--- | ---: | :--- |
| `:etopo` | gridded | MSL | 10 | keyless (Tethys driver) |
| `:gebco` | gridded | MSL | 20 | local archive |
| `:chs` | soundings | Chart Datum | 80 | Tethys driver |
| `:nwa` | soundings | Chart Datum | 70 | Tethys driver |
| `:multibeam` | multibeam | survey-specific | 100 | local archive |
| `:trackline` | trackline | survey-specific | 90 | local CSV/XYZ |
| `:natural_earth` | coastline | n/a | 50 | Tethys driver |
| `:gshhg` | coastline | n/a | 60 | local Shapefile |
| `:bundled` | coastline | n/a | 10 | offline fallback |

Priority encodes preference on overlap: measured soundings and multibeam
outrank global relief models. Access is deliberately heterogeneous. Tethys
already owns ETOPO, NW Atlantic soundings, and Natural Earth acquisition, so
those are delegated; GEBCO and multibeam archives are local files because the
providers require a selection or login, and trackline files are parsed by
`read_trackline_table` (CSV, TSV, or whitespace-delimited XYZ, with columns
resolved by header name or position) and binned onto the region grid by
`grid_trackline_points`.

## Coverage and native resolution

Regional surveys have finite coverage, declared once in
`TethysClimateData.BATHYMETRY_COVERAGE` and reused by `high_resolution_coverage` and
`source_covers`. The CHS soundings are kept at their native 15-arc-second
spacing, $1/240^\circ$. A request inside the NW Atlantic box resolves to the
soundings; a request outside it resolves to ETOPO 2022 global relief with an
explicit message. If a regional source is named outside its coverage, or its
acquisition fails, the fallback to ETOPO is announced by a warning that names
the requested source, the region, and the failure.

The repository is populated from a local sounding archive with
`seed_soundings!`, scripted in `scripts/seed_nwa.jl`. The script takes the
archive path and optional key, source, resolution, region, datum, store, force,
and dry-run settings; it bins the points at the native spacing, stores the
product at the processed tier, and prints the repository summary. A dry run
prints the plan without writing.

`ingest_source!` acquires a source into `<root>/<tier>/<key><extension>`,
registers it, and returns the product. A stored product is reused unless
`force = true`; the artefact is not re-downloaded to rebuild an identical
store.

A whole acquisition-and-assimilation pass is scripted in `scripts/build_data.jl`
and exposed as `make data`: every requested source is ingested and standardized,
the gridded sources are merged into one bathymetry product, and the coastline
sources into one coastline product. The source list, region, resolution, product
keys, local archive paths, and datum offsets are all command-line or Makefile
variables, so a run is reproducible from its invocation. Sources on different
vertical datums are refused before anything is downloaded unless every datum has
an explicit offset.

# Standardization and harmonization

## Standardization

Providers disagree about variable names (`elevation`, `altitude`, `z`,
`topo`, `depth`) and axis order. `standardize_product!` reads the field
through `TethysClimateData.bathymetry_arrays`, which resolves the accepted spellings and
orientation from declared dimensions rather than array shape, and re-writes it
as a single `elevation` variable on `:lon`/`:lat` axes in a `EPSG:4326`
coordinate system. Coastline sources are rewritten as ring tables. The output
is registered at the processed tier under the key `<source>_standardized`.

## Regridding

Harmonization onto a target grid delegates to Tethys bilinear or
nearest-neighbour resampling. For a target cell $(\lambda, \varphi)$ between
source nodes, bilinear interpolation is

$$
z(\lambda, \varphi) =
(1 - f_\lambda)(1 - f_\varphi) z_{i,j}
+ f_\lambda (1 - f_\varphi) z_{i+1,j}
+ (1 - f_\lambda) f_\varphi z_{i,j+1}
+ f_\lambda f_\varphi z_{i+1,j+1},
$$

with fractional indices
$f_\lambda = (\lambda - \lambda_i)/(\lambda_{i+1} - \lambda_i)$ and likewise
for $\varphi$. Nearest-neighbour assigns the closest source node and is the
appropriate method for categorical or sparse sounding fields.

## Datum harmonization

A source on datum $d$ is shifted onto the common reference by an explicit
offset:

$$
z' = z + \delta_d,
$$

where $\delta_d$ comes from `config.datum_offsets`. Offsets default to zero,
which is the identity. When the assembled sources span more than one datum and
any of them has no configured offset, the pipeline refuses the run:

$$
\left|\{\operatorname{datum}(s)\}\right| > 1
\;\wedge\;
\exists d: \delta_d \text{ unset}
\;\Longrightarrow\; \text{error}.
$$

Mixing chart datum and mean sea level without a correction would bias every
depth by the local tidal range, and a plausible-looking product is worse than
a failed run.

## Derived terrain fields

After assimilation, products carry a labelled terrain group computed once and
read by name from sister projects:

$$
h = \max(0, -z), \qquad
\beta = \arctan\sqrt{(\partial_x z)^2 + (\partial_y z)^2}, \qquad
\kappa = \nabla^2 z,
$$

with metric spacing $\Delta x_j = 111\,320\cos\varphi_j\,\Delta\lambda$ and
$\Delta y = 110\,570\,\Delta\varphi$. Local variability over an odd window
$W$ of radius $r$ is

$$
\rho = \operatorname{sd}_{W}(h), \qquad
\varrho = \max_{W} h - \min_{W} h.
$$

The spatial range grows $r$ over a radii list, bins the empirical
semivariogram

$$
\hat\gamma(\ell) = \frac{1}{2N(\ell)}\sum_{|x_i - x_j| \in \ell}(z_i - z_j)^2,
$$

normalizes it by the window variance
$\hat\sigma^2 = \overline{z^2} - \bar z^2$, and fits a Matérn correlation.
The practical range is the distance where the normalized semivariogram reaches
0.95, accepted once it stabilizes across radii and the sill is sampled. The
normalizing variance is stored with the range. Sliding-window averages are box
convolutions evaluated with summed-area tables, so each cell-lag pair costs
constant time; the full lag set still makes the estimate expensive, and it is
computed on request rather than by default.

Two estimators are available. The exact one convolves each lag's squared
difference with the box kernel. The tile-FFT one partitions the grid into
tiles and obtains each tile's full autocorrelation from one 2D transform pair,

$$
C(\mathbf{h}) = \mathcal{F}^{-1}\!\left(|\mathcal{F}(z)|^2\right),
\qquad
\gamma(\mathbf{h}) = C(\mathbf{0}) - C(\mathbf{h}),
$$

with valid-pair counts from the transform of the tile mask. The tile estimate
is assigned to the tile centre and spread to cells by nearest centre, trading
per-cell resolution for two transforms per tile. The field is centred on each
tile's mean before the transform, so the zero-lag term is the variance. The test
suite exercises both estimators on a stationary field and checks the tile
estimator's range bounds.

Fields are requested by name from another project:

```julia
using TethysBathy

repo = BathyRepository()
terrain = request_terrain(repo, (-64.0, -62.0, 43.0, 45.0);
                          variables = [:depth, :slope, :curvature, :range_km],
                          range_options = (method = :tile_fft, tile_size = 401))
terrain.fields[:slope]          # precomputed if stored, else computed on the subset
terrain.fields[:local_variance] # stored with the range estimate

ensure_terrain!(repo, :nwa_15arcsec; variables = [:slope, :curvature])
```

`request_terrain` resolves the best stored product covering the region (or
acquires one), slices it, and reads or computes each requested field;
`ensure_terrain!` persists fields into the product. The low-level entry points
are `terrain_derivatives(...)` and `local_spatial_range(...)`.

# Assimilation

`assimilate_bathymetry` resolves sources, standardizes them, harmonizes each
onto the target grid, and blends the layers. Let $z_i(\mathbf{s})$ be the
elevation of source $i$ at cell $\mathbf{s}$ after harmonization, with
availability indicator $a_i(\mathbf{s}) = \mathbb{1}[z_i(\mathbf{s}) \text{ finite}]$.

## Blend rules

Priority (default):

$$
z(\mathbf{s}) = z_{i^*}(\mathbf{s}), \qquad
i^* = \arg\max_{i : a_i(\mathbf{s}) = 1} p_i,
$$

with ties broken by the earlier layer.

Weighted:

$$
z(\mathbf{s}) =
\frac{\sum_i a_i(\mathbf{s}) w_i z_i(\mathbf{s})}
     {\sum_i a_i(\mathbf{s}) w_i}.
$$

A cell with available sources but zero total weight is an error rather than an
empty result. Mean sets $w_i = 1$. Maximum depth takes the minimum elevation
over available sources, and minimum depth the maximum:

$$
z_{\max\text{-depth}} = \min_i z_i, \qquad
z_{\min\text{-depth}} = \max_i z_i.
$$

The merged product records `source_index`, the layer that determined each
cell (for the priority and extreme-depth blends; the averaging blends have no
single determining layer), and per-source contribution counts. These are
stored with the product, so the provenance of a cell is recoverable from the
artefact itself.

## Consumer resolution

Sister projects do not choose products themselves. `resolve_bathymetry`
(and its array form `resolve_bathymetry_field`) answers from the repository
when a stored gridded product covers the region -- and, when
`resolution_deg` is given, is at least as fine as requested -- slicing the
product to the window. Otherwise it resolves the source with
`TethysClimateData.preferred_bathymetry_source`, ingests and standardizes it, and
returns the fresh product. `resolve_coastline` does the same for rings, with
an explicit `fallback` (`:bundled` or a ring vector) permitted only when the
caller asks for it. TethysFlow and TethysDrift call these functions, so their
run-local artefacts are caches rather than sources of truth.

## Pipeline order

1. Validate the configuration.
2. Resolve sources (explicit list, or ETOPO plus the NW Atlantic soundings
   plus any locally supplied archive).
3. Ingest and standardize, reusing stored products unless forced.
4. Harmonize to the target grid and datum.
5. Reject unconfigured datum mixes.
6. Blend.
7. Quality control.
8. Optionally smooth with `Tethys.smooth_bathymetry`.
9. Store at the configured tier and key.

# Quality control

`qa_bathymetry` applies three operations in order and reports every count.

## Spike removal

For each finite cell with at least one finite neighbour, let
$m(\mathbf{s})$ be the median of the eight-neighbour values. A cell is
replaced when

$$
\left| z(\mathbf{s}) - m(\mathbf{s}) \right| > \tau,
\qquad z(\mathbf{s}) \leftarrow m(\mathbf{s}),
$$

where $\tau$ is `despike_threshold` in metres; $\tau = 0$ disables the test.
Comparisons use the input field throughout, so the result does not depend on
traversal order.

## Depth envelope

Cells above sea level are set to zero. For the rest, the water depth
$h = -z$ must satisfy

$$
h_{\min} \le h \le h_{\max}.
$$

Violations are counted as too shallow or too deep and handled according to
`on_violation`: `:mask` (set to `NaN`, the default), `:keep` (report only), or
`:error` (raise with the counts). The envelope is a statement about the
physical domain, so the caller decides whether a violation is a bad source or
a badly chosen bound.

## Gap filling

Missing cells are filled from the mean of their finite neighbours,
iteratively from the edges of each gap inward. A field with no finite value,
or gaps unreachable from any finite value, raises rather than returning a
partly empty product.

# Coastline operations

## Ring representation

A ring is the Tethys `NamedTuple` `(name, code, lons, lats)`. It is closed when
the first and last points coincide; only closed rings enclose area.
`coastline_dataset` wraps rings as a table over `:points` with `name`, `code`,
and `geometry` columns, and `coastline_rings` converts any stored coastline
product back, reading GeoInterface line strings through their traits.

## Land masking

Containment is Tethys ray casting. `land_mask(lons, lats, rings)` returns a
`BitMatrix` indexed `(lat, lon)` -- the orientation of
`Tethys.extract_marine_cells` -- with

$$
M_{j,i} = \bigvee_{r \in \text{rings}} \mathbb{1}\left[
(\lambda_i, \varphi_j) \in \operatorname{int}(r) \right],
$$

evaluating only the sub-grid inside each ring's bounding box. Open arcs are
skipped rather than implicitly closed.

## Distance to shore

Distance is computed by projecting the query point onto each shoreline segment
in a local equirectangular frame and evaluating the haversine metric

$$
d = 2 R \arcsin\sqrt{
\sin^2\frac{\Delta\varphi}{2}
+ \cos\varphi_1 \cos\varphi_2 \sin^2\frac{\Delta\lambda}{2}},
\qquad R = 6371.0088\ \text{km}.
$$

`nearest_coast_point` returns the closest point and `distance_to_coast` the
distance in kilometres or metres; `coastline_length_km` sums segment lengths.

## Simplification and deduplication

`simplify_ring` applies Douglas-Peucker: a vertex is retained when its
perpendicular distance to the chord of its current span exceeds `tolerance`,
recursively. Endpoints are always kept, so closed rings stay closed.
Duplicates are recognized by a coordinate-rounded signature
$(\text{round}(\lambda, 6), \text{round}(\varphi, 6))$, and `merge_rings`
keeps the first occurrence in source order.

# Consolidation of legacy data

The repository is meant to replace the copies scattered across projects.
`discover_legacy_products(roots)` walks directories to a bounded depth for
Zarr/NCZarr stores and NetCDF/GeoParquet/Arrow files whose names match
bathymetry or coastline vocabulary, classifying them as `:bathymetry`,
`:coastline`, or `:unknown`. `migrate_legacy_product!` reads each artefact
through Tethys backend inference and registers it at the raw tier with
`migrated_from` recorded in its attributes.

Once registered, byte-identical artefacts are collapsed by
`consolidate_duplicates!`: entries sharing a SHA-256 digest are grouped, an
entry whose artefact still exists is preferred, then the highest
`(priority, tier, updated)`, and the rest are deactivated (and optionally
deleted). The report separates `reclaimable_bytes` from `reclaimed_bytes`, and
a file still referenced by an active entry is never deleted. `merge_repository!` folds one
repository into another, skipping keys that already exist. Nothing is deleted
unless `delete_files = true` is passed explicitly.

# Visualization

Plotting is TethysPlots' responsibility. Two primitives were added there:

- `plot_bathymetry(lon, lat, elevation; ...)` and its `TethysDataset`
  method render a heatmap of elevation with an optional hillshade overlay, a
  standard illumination model

  $$
  I = \sin\alpha \cos s + \cos\alpha \sin s \cos(A - a),
  $$

  where $s$ is the slope, $A$ the aspect, $a$ the sun azimuth, and $\alpha$
  the sun altitude; optional isobaths via `contour!`; and an optional
  coastline overlay.

- `plot_coastline(rings; region = nothing, ...)` draws one polyline per ring
  with equal-aspect geographic scaling.

The Makie versions, `makie_bathymetry` and `makie_coastline`, live in the
`TethysPlotsMakieExt` extension and are loaded by `using Makie` (or a backend
such as `CairoMakie`). Without Makie they raise an explanatory error instead
of a bare `MethodError`. TethysBathy adds methods to these same generics for
`BathyProduct` and for `(repo, key)` pairs, plus `plot_repository` for a
collection, rather than defining a parallel plotting API.

![Bathymetry of a synthetic shelf rendered by `plot_bathymetry` with hillshade, isobaths, and a coastline overlay.](media/figures/fig_bathymetry.png){#fig:bathymetry width=85%}

![Coastline rings rendered by `plot_coastline` within a geographic window.](media/figures/fig_coastline.png){#fig:coastline width=70%}

![A product assembled by `assimilate_bathymetry` from two sources at differing resolution, blended by priority and stored in the repository.](media/figures/fig_assimilation.png){#fig:assimilation width=85%}

# Configuration and reproducibility

An assimilation run is fully specified by `AssimilationConfig`, persisted as
TOML:

```toml
[assimilation]
region = { lon_min = -64.0, lon_max = -62.0, lat_min = 43.0, lat_max = 45.0 }
resolution_deg = 0.1
sources = ["etopo", "multibeam"]
blend = "priority"
min_depth = 0.0
max_depth = 6000.0
key = "shelf_bathymetry"
tier = "derived"
datum_offsets = { "Chart Datum" = 2.5 }
```

`load_assimilation_config` rejects unknown keys so a typo is reported rather
than ignored, and `save_assimilation_config` validates before writing.
Reproducibility rests on three records: the configuration (what was asked
for), the catalog entry (which artefact, from which sources, at which tier,
with which digest), and the product attributes (per-source contributions,
datum offsets, quality-control counts, creation time). A derived product can
therefore be traced back through its standardized inputs to the raw
acquisition recorded in the catalog.

# Validation

The test suite is offline and synthetic. It covers the source registry and
its error paths, region algebra, tier normalization, TOML configuration round
trips, canonical dataset construction, repository storage with checksum
verification and corruption detection, trackline parsing and gridding,
harmonization and every blend rule, quality control, coastline conversion and
masking, the end-to-end assimilation pipeline, coastline assimilation and
GeoParquet round trips, legacy migration and duplicate consolidation, and
plot smoke tests for the Plots backend. Network access is not required and no
test downloads data.

# Discussion

The package deliberately stops at data. It does not run hydrodynamics, move
particles, or fit models; it supplies the sea floor and the shoreline to the
projects that do, in one place and in one convention. Three limitations are
worth stating. The global relief products remain models rather than
measurements, so the priority scheme matters most where soundings exist.
Vertical datum offsets are caller-supplied: the package enforces that they are
declared, not that they are correct. And the legacy discovery is vocabulary
based; an artefact with neither a bathymetric name nor a recognizable format
will not be found automatically and must be migrated by path.

# References

::: {#refs}
:::
