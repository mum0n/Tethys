---
title: "Tethys.jl: A Geospatial Data Model, Analytical Lakehouse, and Spatial Partitioning Engine for Oceanographic and Ecological Modelling"
subtitle: "Coordinate reference systems, multidimensional datasets, reproducible data ingestion, and areal discretization"
author: "Jae S. Choi"
date: "December 2026"
abstract: |
  Oceanographic and ecological workflows repeatedly solve the same
  infrastructure problems: they must carry multidimensional arrays with
  explicit coordinate metadata, persist them in open cross-language formats,
  transform between geographic and projected frames, delineate marine from
  terrestrial space, and discretize continuous domains into areal units that a
  statistical model can consume. Tethys.jl consolidates these operations into a
  single foundational package for the Tethys ecosystem. Its data model couples
  N-dimensional arrays to named axes with units, CF-style metadata, and a
  coordinate reference system. Its storage layer is a medallion lakehouse built
  on Zarr, NetCDF/NCZarr, GeoParquet, and Apache Arrow, with a unified
  `write_data`/`read_data` interface for datasets, nested containers, tables,
  and ragged arrays. Its geodesy layer wraps CoordRefSystems.jl to provide
  geographic, UTM, Lambert conformal conic, Mercator, and shelf-aligned rotated
  frames together with vector rotation. Its geometry layer supplies ray-casting
  containment, coastline masking, bathymetric smoothing, and gravity-wave speed
  bounds. Its partitioning subsystem implements hexagonal, centroidal Voronoi,
  K-means, quadtree, binary, hierarchical, agglomerative, and lattice
  discretizations, builds connected spatial graphs, computes BYM2 spectral
  scaling factors, synchronizes space-time indices, performs spatial block
  cross-validation, and constructs cross-mesh linear transfer operators.
  Consolidated submodules provide bathymetry assimilation (`TethysBathy`),
  environmental data acquisition with provenance tracking (`TethysClimateData`),
  and dual-backend static and interactive visualization (`TethysPlots`), with
  optional package extensions for Makie and Shapefile. This paper documents
  the architecture, mathematical foundations, and public API of the package,
  consolidating the earlier Tethys.jl method reference into a single
  reproducible manuscript with demonstration figures and a Pandoc build.
keyword: |
  Keywords: Geospatial data model, Lakehouse storage, Coordinate reference
  systems, Voronoi tessellation, BYM2, Spatial graphs, Oceanography, Julia,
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

Spatial analysis in the ocean and in ecology is rarely a single computation. A typical study acquires bathymetry, hydrography, winds, and tides; reconciles their coordinate systems; masks land and shallow water; discretizes the domain into management or modelling units; builds an adjacency graph; and fits a model whose output must be stored in a form that another process can read. Each step has an established literature and a mature library. The difficulty is that the steps share state: the coordinate system chosen during acquisition constrains the geometry used for masking, the masking constrains the partition, the partition determines the graph, and the graph determines the identifiability of the model. Stitching together unrelated packages at every boundary creates repeated metadata translation and version conflicts.

Tethys.jl is a consolidated geospatial foundation layer for the Tethys ecosystem [@Choi2026Tethys]. It combines a multidimensional data model, cloud-native storage drivers, coordinate reference systems, computational geometry, physical data acquisition, and spatial partitioning in one Julia package [@Bezanson2017]. The design principle is verb-object consistency: `load_dataset`, `save_dataset`, `slice_dataset`, `sample_dataset`, `regrid_dataset`, `build_projection`, `project_forward`, `project_inverse`, `assign_spatial_units`, and their relatives form a small vocabulary that downstream packages can compose without re-implementing the plumbing. It has benefitted from issues faced in its previous incarnation as a loose set of "data plumbing" methods in R [aegis.* projects](https://github.com/jae0/aegis).

This paper introduces the package and consolidates the material previously distributed across the Tethys method reference. It proceeds from the architectural overview and core data model through storage and the analytical lakehouse, coordinate reference systems and rotated frames, computational geometry and marine masking, data ingestion, bathymetry assimilation, and provenance. It then documents the spatial and spatiotemporal partitioning subsystem (covering tessellation algorithms, graph topology, BYM2 scaling, temporal discretization, cross-validation, and cross-mesh transfer operators), the dataset query API, the catalog and run-state layer, end-to-end examples, a guided walkthrough, configuration and command-line helpers, and the reproducibility workflow. All demonstration figures are generated by scripts checked into the repository and assembled by a Makefile.

# Architectural overview

The library is organized into operational subsystems under `src/`, including the consolidated `TethysBathy`, `TethysClimateData`, and `TethysPlots` submodules re-exported directly by `using Tethys`:

```
Tethys
|-- Core
|   |-- Types           # TethysDataset, TethysArray, Dimension, CoordinateSystem
|   |-- Coordinates     # Axis matching, monotonic checks, coordinate helpers
|   |-- Backends        # Shared backend dispatch and schema utilities
|   |-- Operations      # Slicing, sampling, joining, aggregation, permutation
|   |-- CRS             # CoordRefSystems integration, UTM, LCC, Mercator, rotated frames
|   |-- Landmask        # Ray-casting, polygon clipping, buffer zones, marine masking
|   |-- Bathymetry      # Topographic floors, interpolators, wave-speed constraints
|   |-- OpenGrid        # Staggered Arakawa C-grid operators and convergence
|   `-- Config & CLI    # TOML validation, path resolution, CLI parsing
|-- Storage
|   |-- StorageRegistry # Format registration, scheme parsing, backend lookup
|   |-- ZarrBackend     # Chunked, compressed N-dimensional arrays (Zarr.jl)
|   |-- NCDatasets      # NetCDF-4 / HDF5 interface (NCDatasets.jl)
|   |-- GeoParquet      # Columnar partitioned tables (Parquet2.jl)
|   `-- Arrow           # Arrow IPC and nested containers (Arrow.jl)
|-- API
|   |-- Unified Dataset # load, save, slice, sample, regrid, join, aggregate, index
|   |-- TethysStorage   # Hierarchical group and variable lakehouse engine
|   `-- RunState        # Deterministic cache invalidation
|-- Partitioning
|   |-- SpatialUnits    # Hexagonal, CVT, KVT, QVT, BVT, AVT, HVT, lattice
|   |-- Tessellation    # Voronoi diagrams, Delaunay triangulation, relaxation
|   |-- HexMesh         # Planar and geographic hexagonal packing
|   |-- SpatialGraphs   # Adjacency, KNN, radius graphs, island bridging, BYM2
|   |-- Temporal        # Quantile, regular, Jenks, k-means, provided breaks
|   |-- CrossValidation # Spatial block folds
|   `-- Resharding      # Linear cross-mesh transfer operators
|-- Bathy               # TethysBathy: BathyRepository, assimilation, terrain derivatives
|-- ClimateData         # TethysClimateData: acquisition drivers, provenance, regional cubes
`-- Plots               # TethysPlots: static & Leaflet visualization (Makie ext optional)
```

All three domain submodules (`TethysBathy`, `TethysClimateData`, and `TethysPlots`) reside inside `Tethys.jl` under `src/bathy/`, `src/climatedata/`, and `src/plots/` and are re-exported by `using Tethys`, providing a single data-provisioning and visualization entry point for every `Tethys*` project. Optional weak-dependency extensions (`TethysPlotsMakieExt` for `Makie` and `TethysShapefileExt` for `Shapefile`) activate automatically when the user loads those packages.

The visualization layer of the ecosystem, `TethysPlots` [@Choi2026TethysPlots], is consolidated inside `Tethys` and consumes the containers and geometry defined here directly. 

The package has three design principles in its module documentation. 
  - a streamlined architecture: a cohesive single-package deployment that removes inter-package version pinning locks and redundant metadata translations. 
  - consistent verb-object semantics, so that the same operation name means the same thing across data types and backends. 
  - explicit failure and strict checking: missing coordinate metadata or unsupported schemes raise informative exceptions rather than silent fallbacks or invented coordinates. The third principle is visible throughout the code. A coordinate transformer refuses to infer a CRS from numeric ranges, a depth index outside the available levels raises `BoundsError`, and a dimension mismatch names both lengths.

# Core multidimensional data model

The data abstraction decouples physical array layouts from geospatial coordinates and storage formats. Four types carry the model.

## `Dimension`

A `Dimension` defines one axis of an N-dimensional array:

- `name::Symbol`: axis identifier, such as `:lon`, `:lat`, `:time`, or `:depth`;
- `size::Union{Int, Nothing}`: number of elements along the axis;
- `coords::Union{AbstractVector, Nothing}`: ordered coordinate tick vector or range;
- `units::Union{String, Nothing}`: CF-compliant unit string [@CFConventions];
- `standard_name::Union{String, Nothing}`: CF-compliant standard name;
- `dim_type::DimensionType`: one of `DIM_SPATIAL`, `DIM_TEMPORAL`, `DIM_PARAMETRIC`, or `DIM_GENERIC`;
- `calendar::Union{String, Nothing}`: calendar designation for temporal axes;
- `is_unlimited::Bool`: whether the dimension is a record or unlimited dimension.

The `DimensionType` classification lets operations distinguish a spatial axis, which carries a coordinate reference system, from a parametric axis such as a species index, which does not.

## `CoordinateSystem`

A `CoordinateSystem` carries the CRS metadata for the spatial axes:

- `crs::String`: EPSG code or identifier, such as `"EPSG:4326"` or `"EPSG:32620"`;
- `proj4::Union{String, Nothing}`: PROJ4 definition string;
- `wkt::Union{String, Nothing}`: Well-Known Text CRS string.

## `TethysArray`

`TethysArray{T, N, A <: AbstractArray{T, N}} <: AbstractArray{T, N}` wraps an N-dimensional array with metadata and implements the standard `AbstractArray` interface:

- `data::A`: the numerical tensor;
- `dims::NTuple{N, Dimension}`: axis definitions matching `size(data)`;
- `crs::CoordinateSystem`: CRS of the spatial axes;
- `attrs::Dict{String, Any}`: variable-level attributes such as long name, units, and missing values.

## `TethysDataset`

`TethysDataset` is the multi-variable container corresponding to an oceanographic state:

- `variables::Dict{String, TethysArray}`: named arrays sharing or spanning coordinate subsets;
- `coords::Dict{Symbol, TethysArray}`: one-dimensional coordinate vectors;
- `dims::Dict{Symbol, Dimension}`: master dimension specifications;
- `crs::CoordinateSystem`: global CRS;
- `attrs::Dict{String, Any}`: global attributes such as source URL, processing history, and conventions;
- `backend::Any`: underlying persistence driver;
- `source::String`: storage location, as a URI or filesystem path.

```julia
using Tethys

d_lon = Dimension(name = :lon, size = 100,
                  coords = range(-65.0, -60.0, length = 100))
d_lat = Dimension(name = :lat, size = 80,
                  coords = range(42.0, 46.0, length = 80))
d_time = Dimension(name = :time, size = 12, coords = 1:12, dim_type = DIM_TEMPORAL)

temp_data = rand(Float32, 100, 80, 12)
temp_arr = TethysArray(
    temp_data;
    dims = [d_lon, d_lat, d_time],
    crs = CoordinateSystem(crs = "EPSG:4326"),
    attrs = Dict("units" => "degC", "long_name" => "Potential Temperature")
)

ds = TethysDataset(;
    variables = Dict("temperature" => temp_arr),
    coords = Dict(
        :lon => TethysArray(collect(d_lon.coords); dims = [d_lon]),
        :lat => TethysArray(collect(d_lat.coords); dims = [d_lat]),
        :time => TethysArray(collect(1:12); dims = [d_time])
    ),
    dims = Dict(:lon => d_lon, :lat => d_lat, :time => d_time),
    crs = CoordinateSystem(crs = "EPSG:4326")
)
```

# Storage backends and the analytical lakehouse

Tethys persists spatial cubes, tabular point data, and nested scientific containers using chunked and columnar storage technologies. All formats are open and cross-language; none requires a Julia-specific serializer.

## Backend registry

Four backend implementations are registered under five symbols at module initialization (`:nczarr` aliases `:zarr`):

- `:zarr`: a compressed chunked N-dimensional directory store, suited to 3D and 4D hydrodynamic simulations, raster data, and hierarchical nested containers [@ZarrSpec]. `:nczarr` is routed through the same backend.
- `:ncdatasets`: NetCDF-4 and HDF5 through NCDatasets.jl [@Rew1990; @CFConventions].
- `:geoparquet`: columnar tables through Parquet2.jl for point observations, biological survey tows, and Lagrangian particle trajectories [@ApacheParquet; @GeoParquet].
- `:arrow`: Apache Arrow IPC through Arrow.jl for zero-copy tabular data, ragged-list columns, and self-contained nested containers [@ApacheArrow].

The `StorageRegistry` maps URI schemes and file extensions to backends, so `infer_backend` can select a driver from a path such as `lakehouse/gold/ocean.zarr` or `tracks.arrow`. `register_backend`, `get_backend`, and `list_backends` expose the registry to downstream packages.

## Unified persistence

`write_data` and `read_data` persist and reconstruct `TethysDataset`, `Dict`, `NamedTuple`, `DataFrame`, N-dimensional `Array`, and ragged `Vector{Vector{<:Real}}` structures without `JLD2` or `RData`/`RDS`. When the backend and extension are omitted, the optimal backend is selected from the value type: Zarr for datasets, trees, and N-dimensional arrays; Arrow for data frames.

```julia
nested = Dict(
    "metadata" => Dict("model" => "GLORYS", "version" => 2),
    "tracks" => [[1.0, 2.5], [3.1, 4.2, 5.0]],
    "grid" => rand(Float32, 10, 10)
)

write_data("lakehouse/silver/nested", nested; overwrite = true)
loaded = read_data("lakehouse/silver/nested")

write_data("lakehouse/silver/nested.arrow", nested; overwrite = true)
loaded_arrow = read_data("lakehouse/silver/nested.arrow")
```

The round trip preserves nested dictionaries, named tuples, dates, data frames, and ragged vectors because each backend stores a schema alongside the payload rather than relying on a language-specific type tag.

## Medallion lakehouse hierarchy

Data assets are organized across three analytical tiers:

- bronze (`lakehouse/bronze/`): unaltered raw downloads, preserving exact external provenance;
- silver (`lakehouse/silver/`): standardized, validated, quality-controlled datasets reprojected to a standard CRS and cleaned of non-finite values;
- gold (`lakehouse/gold/`): integrated model-ready cubes, assimilated state spaces, and spatial graph discretization tables.

The hierarchy is a convention enforced by the helper functions (`lakehouse_dir`, `project_lakehouse_path`, `store_root`, `store_path`, `storage_file_path`) rather than a database constraint. Its purpose is to make the provenance of a model input auditable: a gold artifact can be traced through silver to the bronze download recorded in the manifest.

## `TethysStorage`

`TethysStorage` provides group-based variable and dataset reading and writing into lakehouse stores across the registered backends. A store is opened once and then addressed by group and variable name:

```julia
gs = open_tethys_storage("lakehouse/gold/ocean_model.zarr";
                         backend = :zarr, create = true)

create_storage_group(gs, "step_001")

write_storage_variable!(gs, "step_001", "salinity", rand(Float32, 50, 50, 20))

groups = list_storage_groups(gs)
sal = read_storage_variable(gs, "step_001", "salinity")
ds = read_data(gs, "step_001")

close_tethys_storage(gs)
```

`has_storage_group`, `list_storage_variables`, and `backend_capabilities` support introspection before a read or write. The group tree mirrors the directory hierarchy of a Zarr store, so an external reader can inspect the archive with any Zarr implementation.

# Coordinate reference systems and projections

Geographic computations and numerical ocean models operate in metric Cartesian space. Tethys wraps CoordRefSystems.jl [@CoordRefSystems] to provide geodesy, projections, and coordinate transformations with explicit CRS declarations [@Snyder1987].

## Supported projections

- Geographic (`GeographicProjection`): angular longitude/latitude on the WGS84 ellipsoid ($a = 6378137.0$ m, $f = 1/298.257223563$).
- Universal Transverse Mercator (`UTMProjection`): conformal transverse cylindrical projection across $6^\circ$ zones.
- Lambert conformal conic (`LambertProjection`): secant conical projection with two standard parallels, standard for regional mid-latitude oceanography.
- Mercator (`MercatorProjection`): conformal cylindrical projection preserving rhumb lines.
- Rotated numerical grid (`RotatedFrame`): planar rotation for shelf-aligned simulation domains.

## Lambert conformal conic

Given central meridian $\lambda_0$, origin latitude $\phi_0$, and standard parallels $\phi_1, \phi_2$:

$$
n = \frac{\ln(\cos\phi_1) - \ln(\cos\phi_2)}
{\ln\!\left(\tan\!\left(\frac{\pi}{4} + \frac{\phi_2}{2}\right)\right)
 - \ln\!\left(\tan\!\left(\frac{\pi}{4} + \frac{\phi_1}{2}\right)\right)},
$$

$$
F = \frac{\cos\phi_1 \left(\tan\!\left(\frac{\pi}{4} + \frac{\phi_1}{2}\right)\right)^n}{n},
$$

$$
\rho(\phi) = \frac{a F}{\left(\tan\!\left(\frac{\pi}{4} + \frac{\phi}{2}\right)\right)^n},
\qquad \theta = n(\lambda - \lambda_0),
$$

$$
x = \rho \sin\theta + x_0, \qquad y = \rho_0 - \rho \cos\theta + y_0,
$$

where $a$ is the ellipsoid semi-major axis, $(x_0, y_0)$ is the false origin, and $\rho_0 = \rho(\phi_0)$.

## Vector rotation between geographic and grid frames

Let $\theta_{\mathrm{rot}}$ be the grid alignment angle and $\gamma$ the local grid convergence angle. For zonal and meridional velocities $(u_{\mathrm{geo}}, v_{\mathrm{geo}})$:

$$
\alpha = \theta_{\mathrm{rot}} + \gamma,
\qquad
\begin{bmatrix} u_{\mathrm{grid}} \\ v_{\mathrm{grid}} \end{bmatrix}
=
\begin{bmatrix} \cos\alpha & \sin\alpha \\ -\sin\alpha & \cos\alpha \end{bmatrix}
\begin{bmatrix} u_{\mathrm{geo}} \\ v_{\mathrm{geo}} \end{bmatrix}.
$$

The rotation is used when a model grid is aligned with the shelf break rather than with true east and north. `rotate_vector` applies the angle directly, `rotate_vector_to_grid` and `rotate_vector_to_geo` account for the projection's convergence, and `grid_convergence_angle` returns $\gamma$ for a projection at a given point. `optimal_shelf_rotation_angle` estimates the alignment angle from coastline geometry.

![Velocity vectors at four stations in the geographic frame (left) and in a shelf-aligned rotated frame (right) for an alignment angle of $-25.8^\circ$. The rotation preserves vector magnitude while changing the components.](media/fig_rotated_vectors.png){#fig_rotated width=85%}

## Transformation API

`build_projection` resolves an EPSG string or a projection specification into a projection object. `project_forward` and `project_inverse` move between longitude/latitude and projected coordinates. `reproject_to_geographic` handles a dataset as a whole, `transform_coordinates` handles coordinate arrays, and `transform_vector_dataset` rotates vector components in place while transforming their positions. `projection_signature` summarizes a projection for caching and provenance.

The strict coordinate transformer used by downstream mapping code is built on the same machinery:

```julia
proj_utm = build_projection("EPSG:32620")

x, y = project_forward(proj_utm, -63.57, 44.65)
lon, lat = project_inverse(proj_utm, x, y)

u_shelf, v_shelf = rotate_vector(1.2, -0.4, -30.0)
```

A `CoordinateTransformer` requires a declared source CRS. It raises an `ArgumentError` when none is supplied and rejects contradictory declarations such as `is_geo = true` with a projected CRS. Coordinates are never classified by their numeric ranges.

# Computational geometry and marine masking

Numerical hydrodynamic solvers and spatial assessment tools require an accurate boundary between terrestrial topography and ocean cells.

## Containment and buffering

- `point_in_polygon(x, y, poly_x, poly_y)` implements the Jordan curve ray-casting test for arbitrary non-convex coastal polygons.
- `polygons_intersect(poly1, poly2)` handles ring collections and LibGEOS geometries [@GEOS].
- `is_marine_water(lon, lat; coastline)` returns `false` when the point lies on land and, when bathymetry is supplied, requires the seabed to be deeper than a minimum threshold.
- `buffer_distance_to_degrees(dist_km, lat)` converts a planar buffer distance in kilometres to local angular degrees, $\Delta \lambda = \Delta x / (111.32 \cos\phi)$.

```julia
marine = is_marine_water(-63.5, 44.2; coastline = SCOTIAN_SHELF_COASTLINE)

ring_xy = (ring.lons, ring.lats)  # for each bundled coastline ring
inside = point_in_polygon(-63.5, 44.2, ring_xy[1], ring_xy[2])
```

![Marine masking on the Scotian Shelf. Coastline rings are drawn as outlines; gridded points are coloured by the boolean result of `is_marine_water`, with terrestrial points in orange and marine points in blue.](media/fig_landmask.png){#fig_landmask width=80%}

## Bathymetric smoothing and wave-speed bounds

`smooth_bathymetry(field; passes = 4, alpha = 0.5, h_min = 0.0, h_max = 0.0)` performs topographic relaxation and depth bounding. Constraining maximum water depth bounds the barotropic gravity wave speed,

$$
c_{\mathrm{grav}} = \sqrt{g H_{\max}},
$$

so that $H_{\max} \le 1500$ m gives $c_{\mathrm{grav}} \le 121.3$ m/s. This keeps split-explicit free-surface subcycling inside its barotropic CFL bound [@Gill1982]. Hypertidal dampening masks shallow dynamic estuaries, such as the upper Bay of Fundy, where non-linear tidal resonance would otherwise produce vertical velocity spikes in a regional shelf model.

The `OpenGrid` subsystem adds staggered Arakawa C-grid geometric operators and convergence diagnostics [@Arakawa1977], which are used when a model's velocity and scalar fields live on different grid locations.

## Spatial surface reconstruction

`build_spatial_domain_grid(coords; grid_res, ext_factor, domain_bbox)` returns a uniform grid spanning a padded bounding box, and `reconstruct_spatial_surface(coords, values; grid_res, ext_factor, length_scale, nugget, domain_bbox)` reconstructs a continuous field from scattered observations on that grid. The field is represented as a regularized Matérn-3/2 expansion [@Matern1960; @Rasmussen2006]:

$$
z(\mathbf{x}_0) = \bar{z} + \sum_{i=1}^{N} \alpha_i \, k(\lVert \mathbf{x}_0 - \mathbf{x}_i \rVert),
\qquad
k(r) = \left(1 + \frac{\sqrt{3}\,r}{\ell}\right) \exp\!\left(-\frac{\sqrt{3}\,r}{\ell}\right),
$$

with dual coefficients $\boldsymbol{\alpha} = (\mathbf{K} + \lambda \mathbf{I})^{-1}(\mathbf{z} - \bar{z}\mathbf{1})$ and $\lambda = \max(\tau \operatorname{Var}(\mathbf{z}), 10^{-8})$. When no length scale is supplied, $\ell = \max(1.5\sqrt{\Delta x \Delta y / (\pi N)}, 0.05 \max(\Delta x, \Delta y))$. The system is solved by Cholesky factorization for $N \le 2000$; larger samples fall back to a normalized kernel-weighted average. The function returns `(grid_x, grid_y, surface)`.

# Environmental data ingestion and provenance

The `Manifest` module enforces reproducible acquisition with strict metadata, URLs, and cryptographic hash verification.

## Sources

Bathymetry:

- ETOPO 2022, the 15 arc-second global relief model, through `fetch_erddap_bathymetry` [@ETOPO2022];
- Canadian Hydrographic Service non-navigational digital elevation models [@CHS];
- a unified loader, `load_bathymetry_grid(; lon_range, lat_range, source = nothing, varname = "elevation")`, across `BATHYMETRY_SOURCES`.

Ocean hydrodynamics and climatology:

- GLORYS12V1, the Copernicus Marine $1/12^\circ$ daily reanalysis carrying 3D velocities, temperature, and salinity, through `fetch_copernicus_physics_subset` [@JeanMichel2021];
- WOA23, the World Ocean Atlas 2023 hydrographic climatology, through `fetch_woa23` and `load_woa23_interpolators` [@WOA2023].

Atmospheric forcing:

- Open-Meteo hourly 10 m wind components $(u_{10}, v_{10})$, converted to kinematic surface wind stress with the Large and Pond drag formulation, through `fetch_open_meteo_winds` [@OpenMeteo2023; @Large1981].

Tidal forcing:

- TPXO9-Atlas complex harmonic velocity constituents ($M_2, S_2, N_2, K_1, O_1$) for open-boundary conditions, through `fetch_tpxo9_velocity` [@Egbert2002].

Coastline geography:

- Natural Earth global vector shorelines through `fetch_natural_earth_coastline` [@NaturalEarth];
- bundled, validated Scotian Shelf rings (`SCOTIAN_SHELF_COASTLINE`) for offline runs.

## Manifest and verification

Every download is indexed in `DATA_SOURCES` and tracked through a provenance record. The record includes the source title, licence, URL, retrieval date, and SHA-256 digest.

```julia
bathymetry_file = fetch_input(:bathymetry, "lakehouse/bronze"; strict = true)

manifest_entry = data_source(:bathymetry)
println("Source Title: ", manifest_entry.title)
println("License:      ", manifest_entry.license)
```

`data_provenance`, `available_data`, `data_summary`, and `buildable_sources` expose the registry. The `DataSource.sha256` field supports SHA-256 verification on download (a `strict = true` fetch recomputes the digest and raises an error on mismatch rather than accepting a corrupted file); however, recorded digests are not yet populated for the currently bundled source definitions. `RegionalCubeConfig` and `assimilate_regional_cube` combine the drivers into a 4D spatiotemporal cube on standard ocean depths.

## Consolidated bathymetry and visualization submodules

Bathymetric acquisition, caching, standardization, and terrain-derivative workflows are provided by the consolidated `TethysBathy` submodule (`src/bathy/`). `BathyRepository` and `BathySource` organize raw and standardized elevation products (such as ETOPO 2022 and regional hydrographic DEMs) inside the lakehouse, while `assimilate_bathymetry`, `resolve_bathymetry`, and `terrain_derivatives` expose unified retrieval, harmonization, and slope/aspect calculations. Visualization is provided by the consolidated `TethysPlots` submodule (`src/plots/`), supporting Plots.jl static diagnostics and self-contained interactive Leaflet HTML dashboards; loading `Makie` or `Shapefile` activates the corresponding weak-dependency extensions (`TethysPlotsMakieExt` and `TethysShapefileExt`).

# Spatial and spatiotemporal partitioning

## Why partition

In Bayesian spatiotemporal modelling, a continuous Gaussian process scales as $\mathcal{O}(N^3)$ in the number of observations $N$. Areal Gaussian Markov random field models, such as BYM2 and ICAR, scale as $\mathcal{O}(S^{1.5})$ to $\mathcal{O}(S)$ in the number of discrete units $S$ [@Besag1974; @Besag1991; @Riebler2016]. Discretizing a continuous domain is therefore both a statistical and a computational act: it reduces the problem to a graph, at the cost of imposing a particular scale and zoning on the data.

The `Tethys.Partitioning` subsystem discretizes a continuous 2D domain into areal units $\Omega = \bigcup_{i=1}^{S} A_i$, constructs adjacency matrices $W \in \mathbb{R}^{S \times S}$, enforces graph connectivity, scales precision matrices for BYM2, discretizes time, performs spatial cross-validation, and provides cross-mesh transfer operators.

## Voronoi and Delaunay foundations

Given a bounded domain $\Omega \subset \mathbb{R}^2$ and $S$ generator seeds $C = \{c_1, \dots, c_S\} \subset \Omega$, the Voronoi cell of $c_i$ is [@Voronoi1908; @Okabe2000]

$$
V_i = \left\{ x \in \Omega \;\middle|\; \lVert x - c_i \rVert_2 \le \lVert x - c_j \rVert_2, \quad \forall j \ne i \right\}.
$$

The collection $\mathcal{V}(C) = \{V_1, \dots, V_S\}$ is a convex polygonal partition of $\Omega$. The Delaunay triangulation $\mathcal{D}(C)$ is its planar dual: two seeds share an edge in $\mathcal{D}(C)$ exactly when their Voronoi cells share a boundary segment [@Delaunay1934]. Tethys computes Voronoi polygons from the Delaunay triangulation and clips them against the domain hull with LibGEOS.

## Tessellation algorithms

`assign_spatial_units` selects an algorithm through `area_method`.

### Centroidal Voronoi tessellation (`:cvt`)

A CVT is a Voronoi diagram in which each seed coincides with the centroid of its region [@Du1999]:

$$
c_i^* = \frac{\int_{V_i} x \, \rho(x) \, dx}{\int_{V_i} \rho(x) \, dx},
$$

where $\rho$ is a sampling density over the domain. For uniform density $\rho(x) \equiv 1$ this is the geometric centroid. CVTs minimize the quantization energy

$$
\mathcal{E}(C, \mathcal{V}) = \sum_{i=1}^S \int_{V_i} \lVert x - c_i \rVert^2 \, dx,
$$

and Lloyd's relaxation [@Lloyd1982] alternates between constructing the Voronoi diagram and moving each seed to its region centroid. The implementation starts from density-weighted KD-tree samples [@Bentley1975], clips to the domain boundary, computes centroids, and terminates when the mean displacement

$$
\delta = \frac{1}{S} \sum_{i=1}^S \lVert c_i^{(t+1)} - c_i^{(t)} \rVert
$$

falls below `tolerance` or `max_iter` is reached.

### K-means density-balanced Voronoi (`:kvt`)

KVT moves seeds toward the empirical mean of the observations in each cell rather than toward the geometric centroid:

$$
c_i^{(t+1)} = (1 - \gamma) c_i^{(t)} + \gamma \left( \frac{1}{|N_i|} \sum_{x_j \in N_i} x_j \right),
$$

where $N_i = \{x_j \in \text{Data} \mid \arg\min_k \lVert x_j - c_k \rVert = i\}$ and $\gamma \in (0,1]$ is a damping factor (initial $0.7$, decaying by $0.99$ per iteration). The result is smaller cells where observations are dense and larger cells where they are sparse, keeping point counts per cell balanced.

### Quadtree Voronoi (`:qvt`)

A hierarchical space-partitioning method that recursively subdivides a region into four quadrants at the bivariate medians

$$
\tilde{x} = \operatorname{median}(\{x_j \mid x_j \in R\}), \qquad
\tilde{y} = \operatorname{median}(\{y_j \mid y_j \in R\}),
$$

continuing on regions exceeding `min_points` until `target_units` or a coefficient-of-variation threshold is reached.

### Binary Voronoi (`:bvt`)

Recursive bisection along the principal axis of maximum variance:

$$
d^* = \arg\max_{d \in \{x, y\}} \operatorname{Var}(p_d \mid p \in R),
$$

$$
R_{\mathrm{left}} = \{p \in R \mid p_{d^*} \le \operatorname{median}(p_{d^*})\},
\qquad
R_{\mathrm{right}} = \{p \in R \mid p_{d^*} > \operatorname{median}(p_{d^*})\}.
$$

The method is fast, insensitive to anisotropic coordinate scaling, and adapts to elongated features such as river networks or shelf breaks.

### Hierarchical Voronoi (`:hvt`)

Combines $k$-means initialization, Lloyd refinement, and adaptive splitting. A cell holding more than `max_points` observations after stabilization is split into two child seeds along its local dispersion axis:

$$
c_{\mathrm{new},1} = \bar{x}_{\mathrm{cluster}} \times 0.99, \qquad
c_{\mathrm{new},2} = \bar{x}_{\mathrm{cluster}} \times 1.01.
$$

### Agglomerative Voronoi (`:avt`)

A bottom-up method that starts over-partitioned at $S_{\mathrm{init}} = 2 \cdot \text{target\_units}$ and merges the smallest, underpopulated, or constraint-violating polygon into its nearest neighbour:

$$
c_{\mathrm{merged}} = \frac{n_i c_i + n_j c_j}{n_i + n_j},
\qquad j = \arg\min_{k \ne i} \lVert c_i - c_k \rVert^2.
$$

Merging continues until every unit satisfies `min_points`, `min_time_slices`, and `min_area`. This is the default method.

### Hexagonal grid (`:hexagonal` / `:hexbin`)

Hexagonal tessellations partition the plane into regular honeycombs [@Sahr2003]. Interior hexagons have six equidistant neighbours, eliminating the diagonal-versus-orthogonal asymmetry of square grids, and the honeycomb maximizes area-to-perimeter ratio. For circumradius $R$ (centre to vertex):

- area $A_{\mathrm{hex}} = \frac{3\sqrt{3}}{2} R^2$;
- target radius from target area $R = \sqrt{2 A_{\mathrm{target}} / (3\sqrt{3})}$;
- column spacing $\Delta x = \sqrt{3} R$;
- row spacing $\Delta y = \frac{3}{2} R$;
- odd rows offset by $\frac{\sqrt{3}}{2} R$;
- vertices $v_k = \left(x_c + R\cos\left(\frac{\pi}{6} + \frac{k\pi}{3}\right), \; y_c + R\sin\left(\frac{\pi}{6} + \frac{k\pi}{3}\right)\right)$, $k = 0, \dots, 5$.

`build_hex_mesh` extends the construction to geographic coordinates: it projects observations to a local tangent plane in kilometres, lays out a pointy-topped hex grid with adjacency threshold $\sqrt{3} r \times 1.05$, symmetrizes $W$, and back-projects vertices and centroids to longitude/latitude. The returned named tuple contains `centroids_km`, `centroids_lonlat`, `polygons_km`, `polygons_lonlat`, `n_units`, `W`, `radius_km`, `areas_km2`, and the projection origin.

![A regular hexagonal mesh constructed over a $1^\circ \times 1.5^\circ$ window with a 22 km cell size, showing the areal units and the six-neighbour adjacency graph.](media/fig_hex_mesh.png){#fig_hexmesh width=75%}

### Regular lattice (`:lattice`)

Square or rectangular raster partitioning. For a bounding box $[x_{\min}, x_{\max}] \times [y_{\min}, y_{\max}]$:

- cell width $L_x = (x_{\max} - x_{\min}) / \mathrm{cols}$;
- cell height $L_y = L_x \times \mathrm{aspect\_ratio}$.

Adjacency is generated analytically in $\mathcal{O}(N)$ from the stencil, with no geometric intersection.

### Force-directed inferred layout

When data provide an adjacency matrix $W$ but no coordinates, `assign_spatial_units_inferred` reconstructs a layout by spring relaxation:

$$
c_i^{(t+1)} = c_i^{(t)} + \eta \left( \frac{1}{|N(i)|} \sum_{j \in N(i)} c_j^{(t)} - c_i^{(t)} \right),
$$

where $\eta$ is the learning rate. Voronoi boundaries and a hull are constructed once the coordinates stabilize.

![Comparison of three tessellation strategies on a clustered survey of 160 synthetic stations: hexagonal cells, centroidal Voronoi cells after Lloyd relaxation, and K-means density-balanced Voronoi cells. Red markers are unit centroids.](media/fig_tessellations.png){#fig_tess width=100%}

## Graph topology and BYM2 scaling

### Contiguity

For an adjacency matrix $W \in \{0,1\}^{S \times S}$:

- queen contiguity sets $W_{ij} = 1$ when areas $A_i$ and $A_j$ share at least one boundary point;
- rook contiguity requires a shared boundary edge of non-zero length.

### Connectivity and island bridging

ICAR and BYM2 models require a connected graph so that the precision matrix has a single rank deficiency. When geography creates $K > 1$ components, `ensure_connected!` computes each component's centre, searches for the closest pair with a 2D KD-tree, and adds a mutual edge:

$$
(u^*, v^*) = \arg\min_{u \in C_a, \, v \in C_b} \lVert c_u - c_v \rVert_2^2.
$$

### BYM2 scaling

The BYM2 model decomposes a spatial random effect into unstructured noise $v$ and a structured intrinsic GMRF $u$ [@Riebler2016]:

$$
\theta_s = \sigma_s \left( \sqrt{1 - \rho} \, v_s + \sqrt{\rho / \tau} \, u_s \right),
$$

where $\sigma_s$ is the marginal standard deviation of the total effect, $\rho \in [0,1]$ is the proportion of that variance assigned to spatial structure, and $u \sim \mathrm{ICAR}(W)$ has singular precision $Q = \operatorname{diag}(W \mathbf{1}) - W$. To place the structured component on a comparable variance scale so that $\rho \in [0,1]$ reflects the proportion of variance attributable to spatial structure, the scaling factor is computed as the geometric mean of the *inverse* non-zero eigenvalues $1/\lambda_i$ of $Q$ (equivalently $\det^*(Q)^{-1/(S-1)}$, approximating the marginal-variance scaling factor of @Riebler2016 and agreeing with it exactly when marginal variances are uniform across nodes):

$$
\tau = \exp\left( -\frac{1}{S-1} \sum_{i=1}^{S-1} \ln \lambda_i \right).
$$

```julia
tau = scaling_factor_bym2(W)
```

The implementation constructs $Q$, computes its symmetric eigenvalues, discards values at or below the relative threshold $\max(10^{-12}, 10^{-10}\lambda_{\max})$, and returns $\exp(-\text{mean}(\log \lambda))$, with a fallback of $1.0$ when no non-zero eigenvalue remains.

![The ICAR precision spectrum for the kNN graph of the synthetic survey, with the BYM2 scaling factor shown as the geometric mean. The single zero eigenvalue corresponds to the constant null space of the intrinsic GMRF.](media/fig_bym2_spectrum.png){#fig_bym2 width=75%}

### Weighting schemes

`spatial_weights_matrix(W; style = ...)` provides standard spatial econometric schemes:

- `:binary`: unweighted symmetric adjacency, $W_{ij} \in \{0,1\}$, for ICAR and BYM2;
- `:row_standardized`: $W_{ij}^* = W_{ij} / \sum_k W_{ik}$, a spatial moving average for SAR and SEM models;
- `:variance_stabilized`: $W_{ij}^* = W_{ij} / \sqrt{\sum_k W_{ik}}$, equalizing variance across units with unequal neighbour counts.

The same function has a coordinate method that constructs $W$ from a kNN or radius graph before applying the style.

![Areal units, centroids, and a four-nearest-neighbour adjacency graph for the synthetic survey. The title reports the BYM2 scaling factor of the graph.](media/fig_spatial_graph.png){#fig_graph width=75%}

## Options and return values

`assign_spatial_units` controls polygon dimensions, unit counts, and convergence thresholds.

```{=latex}
\begingroup
\scriptsize
\setlength{\tabcolsep}{3pt}
```

| Option | Type | Default | Methods | Implication |
| :--- | :--- | :--- | :--- | :--- |
| `area_method` | `Symbol` | `:avt` | all | Algorithm selection; geometric, density-adaptive, or regular grid. |
| `target_units` | `Union{Nothing,Integer}` | `nothing` (falls back to `10`) | all | Desired number of partitions $S$; falls back to `10` when `target_area` is also `nothing`. |
| `exact_units` | `Bool` | `false` | all | Enforce exactly `target_units` by bisection or merging. |
| `target_area` | `Real` | `nothing` | all | Mean area per polygon; derives `target_units` and cell scale. |
| `min_area` | `Real` | `0.0` | all | Minimum polygon area, suppressing boundary slivers. |
| `max_area` | `Real` | `Inf` | all | Maximum polygon area. |
| `min_points` | `Integer` | `1` | `:avt`, `:kvt`, `:qvt`, `:bvt`, `:hvt` | Minimum observations per polygon. |
| `max_points` | `Union{Nothing,Integer}` | `nothing` (resolves to `n_pts`) | `:qvt`, `:bvt`, `:hvt` | Split threshold for tree methods. |
| `min_time_slices` | `Integer` | `1` | `:avt`, `:kvt`, `:bvt` | Minimum unique time points per unit. |
| `t_idx` | `Vector{Int}` | ones | `:avt`, `:kvt`, `:bvt` | Time stamps used to evaluate `min_time_slices`. |
| `tolerance` | `Real` | `0.1` | `:cvt`, `:kvt`, `:avt`, `:hvt` | Centroid displacement tolerance. |
| `buffer_dist` | `Real` | `0.5` | Voronoi | Hull expansion so peripheral points remain inside. |
| `merge_small_polygons` | `Bool` | `false` | all | Merge polygons below `min_area` into the longest-boundary neighbour. |
| `prune_empty` | `Bool` | `false` | all | Drop units with zero points and update $W$. |
| `radius` | `Real` | `nothing` | `:hexagonal` | Explicit hexagon circumradius. |
| `length_scale` | `Real` | `nothing` | `:lattice` | Explicit square side length. |
| `grid_resolution` | `Int` or `(Int, Int)` | `nothing` | `:lattice` | Explicit tiling. |
| `aspect_ratio` | `Real` | `1.0` | `:lattice` | Cell aspect ratio $L_y / L_x$. |
| `input_polygons` | `Vector` | `nothing` | custom | User-supplied geometries; bypasses tessellation. |
| `geom_hull` | `LibGEOS.Geometry` | `nothing` | all | Custom clipping boundary. |

```{=latex}
\endgroup
```

The returned `NamedTuple` contains `centroids`, `polygons`, `adjacency_edges`, `graph`, `W`, `hull_coords`, `s_idx` (observation-to-unit map), `s_x`, `s_y`, `s_vals`, `areas`, `point_counts`, `n_units`, `metrics` (density and area summaries), and `termination_reason`.

## Temporal discretization

`discretize_data` partitions a continuous 1D variable into $K$ intervals:

- `"quantile"`: breaks at empirical quantiles $q_k = F_X^{-1}(k/K)$, balancing counts and resisting heavy tails;
- `"regular"`: equal-width bins $\Delta x = (\max X - \min X)/K$;
- `"quantile_regular"`: equal-width bins between quantiles $[\alpha, 1-\alpha]$, default $[0.025, 0.975]$, so outliers do not stretch the outer bins;
- `"kmeans"`: 1D $k$-means, minimizing within-bin variance;
- `"jenks"`: Jenks natural breaks, maximizing goodness of variance fit [@Jenks1967];
- `"provided"`: explicit break points.

The function returns `(idx, brks, mids, N_cat)` and raises a `DomainError` when a value lies outside the break range rather than silently assigning it to an endpoint. Time-slice intensity diagnostics further use Gaussian kernel density estimation with Silverman bandwidths [@Silverman1986] through `estimate_local_kde_with_extrapolation`.

![Temporal discretization of a bimodal sample into five categories by quantile, Jenks natural breaks, and one-dimensional k-means. Dashed lines mark interior breaks; the three methods differ in how they allocate width to the dense and sparse regions.](media/fig_temporal_bins.png){#fig_temporal width=70%}

## Spatiotemporal indexing

`assign_spatiotemporal_units` synchronizes spatial unit indices $s \in \{1,\dots,S\}$ and temporal intervals $t \in \{1,\dots,T\}$ into a joint index for space-time interaction models such as the Knorr-Held types [@KnorrHeld2000]:

$$
st = (t - 1) \cdot S + s.
$$

```julia
st_res = assign_spatiotemporal_units(df;
    space_x = :lon,
    space_y = :lat,
    time_var = :year,
    area_method = :hexagonal,
    target_units = 20,
    time_method = "unique"
)
```

The result carries `au_spatial`, `au_temporal`, `s_idx`, `t_idx`, `st_idx`, `S`, `T`, `ST`, `W_spatial`, and `scaling_factor_spatial`.

## Spatial block cross-validation

Random $k$-fold cross-validation overestimates predictive performance on spatial data because adjacent training and test points are autocorrelated [@Roberts2017]. `spatial_block_cv` assigns folds that are spatially disjoint:

- `:kmeans`: $k$-means clustering of coordinates into compact folds;
- `:grid`: a regular grid over the bounding box with checkerboard fold assignment.

```julia
folds = spatial_block_cv(df.lon, df.lat; n_folds = 5, method = :kmeans)
```

## Cross-mesh transfer operators

Multi-tiered workflows often compare sources at different resolutions: a sediment grab network with $N_{\mathrm{src}} = 25$ units and a management mesh with $N_{\mathrm{dest}} = 80$ units, for example. `compute_network_transfer_matrix` constructs a linear operator $P \in \mathbb{R}^{N_{\mathrm{dest}} \times N_{\mathrm{src}}}$ between irregular tessellations.

For destination polygon $B_j$ and source polygon $A_i$, the area-weighted transfer weight is

$$
P_{j,i} = \frac{\operatorname{Area}(B_j \cap A_i)}{\operatorname{Area}(B_j)},
\qquad \sum_{i=1}^{N_{\mathrm{src}}} P_{j,i} = 1,
$$

computed with `LibGEOS.intersection` over all intersecting polygon pairs. When polygons are unavailable, or when the method is requested explicitly, inverse-distance weighting is used:

$$
\tilde{P}_{j,i} = \frac{1}{(\lVert c_{\mathrm{dest},j} - c_{\mathrm{src},i} \rVert + \epsilon)^p},
\qquad
P_{j,i} = \frac{\tilde{P}_{j,i}}{\sum_{k=1}^{N_{\mathrm{src}}} \tilde{P}_{j,k}}.
$$

A Gaussian kernel variant with bandwidth $h$ has the same normalization:

$$
\tilde{P}_{j,i} = \exp\left(-\frac{\lVert c_{\mathrm{dest},j} - c_{\mathrm{src},i} \rVert^2}{2h^2}\right).
$$

Two resharding modes are supported. The full Monte Carlo mode applies the operator to an $N_{\mathrm{src}} \times M$ posterior sample matrix,

$$
\mathbf{U}_{\mathrm{dest}} = \mathbf{P} \mathbf{U}_{\mathrm{src}} \in \mathbb{R}^{N_{\mathrm{dest}} \times M},
$$

which preserves skewness and multimodality for non-Gaussian likelihoods. The moments mode transfers the mean and variance vectors directly:

$$
\mathbf{u}_{\mathrm{dest}} = \mathbf{P} \mathbf{u}_{\mathrm{src}},
\qquad
\boldsymbol{\sigma}^2_{\mathrm{dest}} = \operatorname{diag}\!\bigl(\mathbf{P}\operatorname{Diag}(\boldsymbol{\sigma}^2_{\mathrm{src}})\mathbf{P}^\top\bigr),
$$

so that $\sigma^2_{\mathrm{dest}, j} = \sum_i P_{ji}^2 \sigma^2_{\mathrm{src}, i}$. This is exact under independent source cells (diagonal covariance); when spatial cross-covariances are non-negligible, `mode = :samples` propagates the full posterior draw matrix directly.

![Transfer of a smooth latent field from a six-unit centroidal Voronoi source mesh to a 32-unit hexagonal destination mesh using the area-weighted operator.](media/fig_transfer_operator.png){#fig_transfer width=95%}

## Modelling considerations

- Projected CRS: Euclidean distance and shoelace area assume planar coordinates. Longitude/latitude degrees should be projected to UTM or local metres/kilometres before partitioning to avoid high-latitude distortion.
- Modifiable areal unit problem: aggregating points into polygons introduces scale and zoning effects [@Openshaw1984; @Fotheringham1991]. Sensitivity should be checked across several `target_units` values or between `:hexagonal` and `:cvt`.
- Graph connectivity: BYM2 and ICAR require connected graphs; `ensure_connected!` bridges islands.
- Computational complexity: point assignment and Lloyd relaxation use KD-trees and scale as $\mathcal{O}(N \log S)$ per iteration, making large-sample point-to-unit assignment practical without dense pairwise distance matrices.

# Dataset manipulation and query API

Tethys exposes functional verbs over geospatial cubes:

- `load_dataset(uri; backend, cache_dir, bounds)`: open a local dataset or acquire it through a registered source provider.
- `save_dataset(path, ds; backend, overwrite)`: persist a `TethysDataset`.
- `write_data(uri_or_storage, [group,] data; backend, overwrite)` and `read_data(...)`: persist and reconstruct datasets, nested containers, tables, N-D arrays, and ragged vectors.
- `slice_dataset(ds; lon, lat, time, depth)`: extract orthogonal hyperslabs bounded by coordinate intervals.
- `sample_dataset(ds, variables; lon, lat, time)`: sample values at point coordinates with bilinear spatial interpolation.
- `sample_profile(ds, variables; lon, lat)`: extract a vertical profile at a station.
- `sample_timeseries(ds, variables; lon, lat)`: extract a time series at a station.
- `regrid_dataset(ds, target_grid)` and `regrid_dataset_regular(...)`: remap fields onto target coordinates with bilinear or conservative remapping.
- `join_datasets(datasets; on)` and `merge_datasets(...)`: join along shared coordinate dimensions.
- `aggregate_dataset(ds, dim; func)`: reduce along an axis with `mean`, `sum`, `maximum`, and related functions.
- `index_dataset(...)`: boolean or integer indexing.
- `dataset_stats`, `variable_stats`, `dataset_summary`: summary metadata.

```julia
ds = load_dataset("lakehouse/silver/regional_cube.zarr"; backend = :zarr)

shelf_subset = slice_dataset(ds; lon = (-64.0, -58.0), lat = (43.0, 47.0))

obs = sample_dataset(shelf_subset, ["temperature", "salinity"];
                     lon = -62.5, lat = 44.2)
```

The operations preserve dimension metadata: a sliced dataset retains the coordinate ticks of the retained axes, and a sampled point carries the CRS of its source.

# Catalog, provenance, and run state

`TethysDataCatalog` is a queryable registry for spatial assets:

- `register_dataset!(catalog, entry)` records spatial bounds, timestamps, and schema;
- `find_datasets(catalog; name, bbox, time_range)` searches by spatial and temporal criteria;
- `get_dataset`, `update_dataset!`, `unregister_dataset!`, and `publish_dataset!` manage entries;
- `save_catalog` and `load_catalog!` serialize the registry;
- `export_catalog_to_csv` supports external reporting.

`DatasetEntry` is the record type, and `dataset_location` resolves an entry to a URI.

`purge_run_state` provides deterministic cache invalidation for modelling pipelines. Targets include `:ocean`, `:larval`, `:mesh`, `:bathymetry`, `:cube`, and `:all`. The function identifies intermediate artifacts through `run_state_targets`, asks for confirmation with `confirm_run_state_purge`, and removes only derived artifacts, never raw bronze inputs. `apply_run_state_purge` performs the removal after confirmation.

# End-to-end examples

## Example 1: mesh construction and lakehouse persistence

The following script loads bathymetric observations, builds an adaptive hexagonal mesh, generates the neighbourhood topology, computes the BYM2 scaling factor, packages the result as a `TethysDataset`, and writes it to the silver tier.

```julia
using Tethys
using DataFrames

study_bbox = (-65.5, -59.5, 42.0, 46.5)

println("Constructing hexagonal spatial mesh...")
mesh = build_hex_mesh(study_bbox; cell_size_km = 30.0)
n_units = length(mesh.centroids_lonlat)
println("Generated $(n_units) hexagonal areal units.")

W_sparse = spatial_weights_matrix(mesh.centroids_lonlat; method = :knn, k = 6)
tau_scale = scaling_factor_bym2(W_sparse)
println("Computed BYM2 spectral scaling factor tau = $(round(tau_scale, digits=4))")

d_units = Dimension(name = :unit, size = n_units, coords = 1:n_units,
                    dim_type = DIM_SPATIAL)
centroids_x = [pt[1] for pt in mesh.centroids_lonlat]
centroids_y = [pt[2] for pt in mesh.centroids_lonlat]

ds_mesh = TethysDataset(;
    variables = Dict(
        "centroid_x" => TethysArray(centroids_x; dims = [d_units]),
        "centroid_y" => TethysArray(centroids_y; dims = [d_units])
    ),
    coords = Dict(:unit => TethysArray(collect(1:n_units); dims = [d_units])),
    dims = Dict(:unit => d_units),
    crs = CoordinateSystem(crs = "EPSG:4326"),
    attrs = Dict{String, Any}("tau" => tau_scale, "cell_size_km" => 30.0)
)

output_path = "lakehouse/silver/spatial_mesh_30km.zarr"
save_dataset(output_path, ds_mesh; backend = :zarr, overwrite = true)
println("Successfully persisted spatial mesh to $(output_path)")
```

## Example 2: cross-mesh transfer of latent fields

This example maps posterior simulations from a coarse sampling mesh to a fine assessment mesh.

```julia
using Tethys

au_coarse = assign_spatial_units(df_coarse.lon, df_coarse.lat;
    area_method = :cvt,
    target_units = 20
)

au_fine = assign_spatial_units(df_fine.lon, df_fine.lat;
    area_method = :hexagonal,
    target_units = 60
)

P = compute_network_transfer_matrix(au_coarse, au_fine; method = :area_weighted)

coarse_draws = randn(20, 500)
fine_draws = P * coarse_draws

println("Resharded posterior dimensions: ", size(fine_draws))
```

## Example 3: visualization through the consolidated TethysPlots submodule

Publication-grade static maps and interactive Leaflet dashboards are provided directly by the consolidated `TethysPlots` submodule inside `Tethys` [@Choi2026TethysPlots].

```julia
using Tethys

au = assign_spatial_units(obs_df;
    x = :lon, y = :lat,
    area_method = :hexagonal,
    target_units = 25,
    exact_units = true
)

p_static = plot_partition(au; title = "Scotian Shelf Hexagonal Lattice")

W = spatial_weights_matrix(au.centroids; method = :knn, k = 4)
p_graph = spatial_graph_plot(au.centroids, W;
    polygons = au.polygons,
    title = "Topological Neighbor Network"
)

m_interactive = leaflet_choropleth(
    au.polygons, [c[1] for c in au.centroids];
    title = "Interactive Hexagonal Dashboard",
    colorbar_label = "Longitude Centroid",
    cmap = :viridis
)
save_html(m_interactive, "shelf_interactive.html")
```

# Guided walkthrough

The following walkthrough exercises the core workflows on synthetic data. The full script is reproduced in the repository's `media/` examples and the figures in this paper are drawn from it.

## Environment

```julia
using Pkg
Pkg.activate(".")

using Tethys
using DataFrames
using Dates
using Random
using Statistics
using LinearAlgebra
using SparseArrays
using Plots

default(size = (750, 480), palette = :viridis, legend = false)
```

## Dataset construction and a 2D heatmap

A synthetic bottom-temperature field is generated over the Scotian Shelf, $\mathrm{lon} \in [-66^\circ, -58^\circ]$, $\mathrm{lat} \in [42^\circ, 47^\circ]$.

```julia
lons = collect(range(-66.0, -58.0, length = 50))
lats = collect(range(42.0, 47.0, length = 40))
d_lon = Dimension(name = :lon, size = length(lons), coords = lons, dim_type = DIM_SPATIAL)
d_lat = Dimension(name = :lat, size = length(lats), coords = lats, dim_type = DIM_SPATIAL)

temp_field = [
    Float32(4.0 + 3.0 * sin((x + 66.0) / 8.0 * π)
            - 2.5 * ((y - 42.0) / 5.0) + 0.3 * randn())
    for x in lons, y in lats
]

crs_wgs84 = CoordinateSystem(crs = "EPSG:4326")
ga_temp = TethysArray(temp_field; dims = [d_lon, d_lat], crs = crs_wgs84)
ds_ocean = TethysDataset(
    Dict("temperature" => ga_temp),
    Dict(:lon => TethysArray(lons; dims = [d_lon]),
         :lat => TethysArray(lats; dims = [d_lat])),
    Dict(:lon => d_lon, :lat => d_lat);
    crs = crs_wgs84
)

heatmap(lons, lats, temp_field',
    title = "Bottom Temperature Field (°C)",
    xlabel = "Longitude (°E)", ylabel = "Latitude (°N)", colorbar = true)
```

## Slicing and vertical profiles

`slice_dataset` extracts coordinate hyperslabs, while `sample_dataset` and `sample_profile` query continuous fields at station points.

```julia
depths = [0.0, 10.0, 25.0, 50.0, 100.0, 200.0, 400.0, 800.0]
d_depth = Dimension(name = :depth, size = length(depths), coords = depths,
                    dim_type = DIM_SPATIAL)

temp_3d = zeros(Float32, length(lons), length(lats), length(depths))
for (k, z) in enumerate(depths)
    decay = exp(-z / 120.0)
    temp_3d[:, :, k] = temp_field .* Float32(decay) .+ Float32(2.0 * (1.0 - decay))
end

ga_3d = TethysArray(temp_3d; dims = [d_lon, d_lat, d_depth], crs = crs_wgs84)
ds_cube = TethysDataset(
    Dict("temperature" => ga_3d),
    Dict(:lon => TethysArray(lons; dims = [d_lon]),
         :lat => TethysArray(lats; dims = [d_lat]),
         :depth => TethysArray(depths; dims = [d_depth])),
    Dict(:lon => d_lon, :lat => d_lat, :depth => d_depth);
    crs = crs_wgs84
)

profile = sample_profile(ds_cube, ["temperature"]; lon = -63.5, lat = 44.2)

plot(profile["temperature"], profile[:depth],
    yflip = true,
    title = "Water Column Temperature Profile at (-63.5°E, 44.2°N)",
    xlabel = "Temperature (°C)", ylabel = "Depth (m)",
    lw = 2.5, marker = :circle, color = :crimson)
```

## Geodesy and rotated velocity frames

Ocean circulation models align numerical grids along regional isobaths. Eastward and northward velocities rotate into along-shore and cross-shore components through the angle $\theta$:

$$
\begin{pmatrix} u_{\mathrm{grid}} \\ v_{\mathrm{grid}} \end{pmatrix}
=
\begin{pmatrix} \cos\theta & \sin\theta \\ -\sin\theta & \cos\theta \end{pmatrix}
\begin{pmatrix} u_{\mathrm{east}} \\ v_{\mathrm{north}} \end{pmatrix}.
$$

```julia
stn_coords = [(-64.0, 43.5), (-63.0, 44.0), (-62.0, 44.5)]
theta_shelf_deg = -25.8

u_east = [0.25, 0.18, 0.30]
v_north = [-0.10, -0.05, -0.15]

u_grid = zeros(Float64, length(stn_coords))
v_grid = zeros(Float64, length(stn_coords))
for i in eachindex(stn_coords)
    u_grid[i], v_grid[i] = rotate_vector(u_east[i], v_north[i], theta_shelf_deg)
end
```

## Coastal masking and wave speeds

`SCOTIAN_SHELF_COASTLINE` supplies validated coastal rings for offline runs, and `is_marine_water` classifies points against them.

```julia
rng_mask = MersenneTwister(101)
pts_lon = rand(rng_mask, 150) .* 4.0 .- 66.0
pts_lat = rand(rng_mask, 150) .* 3.0 .+ 43.5

marine_status = [
    is_marine_water(pts_lon[i], pts_lat[i]; coastline = SCOTIAN_SHELF_COASTLINE)
    for i in 1:150
]
```

Restricting maximum water depth $H_{\max}$ constrains the barotropic gravity wave speed, $c_{\mathrm{grav}} = \sqrt{g H_{\max}} \le 121.3$ m/s for $H_{\max} = 1500$ m.

## Tessellation comparison

```julia
rng_tess = MersenneTwister(2024)
c1_x = randn(rng_tess, 200) .* 0.8 .- 63.5
c1_y = randn(rng_tess, 200) .* 0.6 .+ 44.2
c2_x = randn(rng_tess, 150) .* 1.2 .- 61.0
c2_y = randn(rng_tess, 150) .* 0.8 .+ 45.0
obs_df = DataFrame(lon = vcat(c1_x, c2_x), lat = vcat(c1_y, c2_y))

au_hex = assign_spatial_units(obs_df; x = :lon, y = :lat,
    area_method = :hexagonal, target_units = 14, exact_units = true)
au_cvt = assign_spatial_units(obs_df; x = :lon, y = :lat,
    area_method = :cvt, target_units = 14)
au_kvt = assign_spatial_units(obs_df; x = :lon, y = :lat,
    area_method = :kvt, target_units = 14)
```

The comparison is plotted in Figure 4. The hexagonal partition has uniform cell area; the CVT equalizes geometric quantization error; the KVT follows observation density.

## Graph topology and BYM2 scaling

```julia
centroids = au_hex.centroids
W_sparse = spatial_weights_matrix(centroids; method = :knn, k = 4)
tau_scale = scaling_factor_bym2(W_sparse)

spatial_graph_plot(au_hex.centroids, W_sparse;
    polygons = au_hex.polygons,
    title = "Spatial Adjacency Network (τ = $(round(tau_scale, digits=4)))",
    edge_color = :steelblue,
    edge_lw = 1.3,
    poly_linecolor = :gray80
)
```

## Spatiotemporal synchronization

```julia
obs_df.year = rand(MersenneTwister(999), 2020:2024, nrow(obs_df))

st_results = assign_spatiotemporal_units(
    obs_df;
    space_x = :lon, space_y = :lat, time_var = :year,
    area_method = :hexagonal, target_units = 12,
    exact_units = true, time_method = "unique"
)

S_count = length(st_results.au_spatial.centroids)
T_count = st_results.au_temporal.N_cat

st_matrix = zeros(Int, S_count, T_count)
for i in 1:nrow(obs_df)
    st_matrix[st_results.s_idx[i], st_results.t_idx[i]] += 1
end
```

The joint index satisfies $st = (t-1)S + s$, so the matrix `st_matrix[s, t]` is a direct reshape of the joint index.

## Cross-mesh resharding

```julia
au_coarse = assign_spatial_units(obs_df.lon, obs_df.lat; area_method = :cvt, target_units = 10)
au_fine = assign_spatial_units(obs_df.lon, obs_df.lat; area_method = :hexagonal, target_units = 30)

P_transfer = compute_network_transfer_matrix(au_coarse, au_fine; method = :area_weighted)
u_coarse = [Float64(sin(c[1] * 0.5) + cos(c[2] * 0.5)) for c in au_coarse.centroids]
u_fine = P_transfer * u_coarse
```

## Hierarchical persistence

```julia
mktempdir() do tmp_dir
    store_file = joinpath(tmp_dir, "lakehouse_demo.zarr")
    gs = open_tethys_storage(store_file; backend = :zarr, create = true)
    create_storage_group(gs, "simulation_2024")
    payload = [Float32(i * 1.5 + j) for i in 1:20, j in 1:15]
    write_storage_variable!(gs, "simulation_2024", "hydrography_temp", payload)
    read_back = read_storage_variable(gs, "simulation_2024", "hydrography_temp")
    close_tethys_storage(gs)

    nested_payload = Dict(
        "metadata" => (region = "Scotian Shelf", date = Date(2025, 6, 15)),
        "grid" => payload,
        "ragged_neighbors" => [[2, 3], [1, 3], [1, 2]],
        "summary" => obs_df[1:5, :]
    )
    write_data(joinpath(tmp_dir, "archive.zarr"), nested_payload; overwrite = true)
    write_data(joinpath(tmp_dir, "archive.arrow"), nested_payload; overwrite = true)

    from_zarr = read_data(joinpath(tmp_dir, "archive.zarr"))
    from_arrow = read_data(joinpath(tmp_dir, "archive.arrow"))
    (zarr_ok = from_zarr["grid"] == payload,
     arrow_ok = from_arrow["ragged_neighbors"] == [[2, 3], [1, 3], [1, 2]])
end
```

## Interactive GIS mapping

The same partition can be exported as a standalone Leaflet document through the visualization layer:

```julia
m_leaf = leaflet_choropleth(
    au_hex.polygons, [c[1] for c in au_hex.centroids];
    title = "Scotian Shelf Hexagonal Lattice",
    colorbar_label = "Longitude Centroid (°E)",
    cmap = :viridis,
    line_weight = 1.0,
    fill_opacity = 0.65
)
save_html(m_leaf, "shelf_interactive.html")
```

## Hydrodynamic sections

```julia
stn_lons = collect(range(-65.0, -61.0, length = 5))
depth_layers = collect(range(0.0, 300.0, length = 10))
temp_sec = [Float64(15.0 * exp(-z / 80.0) + 2.0 * sin(x))
            for x in stn_lons, z in depth_layers]
bathy = [120.0, 180.0, 250.0, 220.0, 150.0]
hydro_obj = (temperature = temp_sec, seafloor = bathy)
au_stns = (centroids = [[x, 44.0] for x in stn_lons],)

p_sec = plot_hydrodynamic_section(
    hydro_obj, au_stns;
    var = :temperature,
    along = :lon,
    z_coords = depth_layers,
    cmap = :thermal,
    title = "Hydrodynamic Temperature Section across Scotian Shelf"
)
```

# Configuration and command line

`Tethys.Config` provides strict TOML parsing and validation shared across downstream packages: `parse_file`, `require_section`, `require_key`, and typed extractors `load_float`, `load_int`, `load_bool`, `load_reals`, and `load_ints`, with domain validators such as `positive`, `non_negative`, and `unit_range_ok`. `load_config`, `save_config`, `get_config_value`, `resolve_config_path`, and `validate_config` form the public configuration API.

`Tethys.CLI` parses `--key=value`, `--flag`, and positional actions into a normalized dictionary through `parse_cli_args(args; allowed_flags = nothing)`, rejecting unknown flags when an allow-list is supplied. `print_cli_help` renders usage summaries.

Call-time biodata directory accessors (`raw_data_dir`, `ingested_data_dir`, `discretized_data_dir`) resolve lakehouse paths dynamically rather than caching module-load-time constants, so a process can switch project roots without restarting.

# Reproducibility

The manuscript and figures are generated from source by a Makefile in the project directory:

- `make figures` runs `julia --project=. media/generate_figures.jl` and rewrites the core demonstration figures (supplemental scripts `media/generate_bathy_figures.jl` and `media/generate_plots_figures.jl` cover the consolidated bathymetry and plotting submodules);
- `make pdf` runs pandoc on `Tethys.md` with `--citeproc` and `--bibliography=references.bib`, using `lualatex` as the PDF engine;
- `make html`, `make docx`, and `make epub` produce alternative formats through pandoc;
- `make clean` removes LaTeX intermediates;
- `make view` opens the generated PDF.

Because `TethysPlots`, `TethysBathy`, and `TethysClimateData` are consolidated inside `Tethys`, both the figure target and the package tests execute in the root project environment (`.`). The PDF target requires pandoc and a LaTeX installation providing `lualatex`; the figure target requires only Julia and the repository environment.

Reproducibility here means that the numerical content of every figure is determined by a short script in the repository and that the manuscript consumes the outputs by relative path. It does not imply bitwise determinism across Julia versions, since the plotting backend and font stack can alter raster output even when the underlying data are identical.

# Discussion

Tethys is deliberately broad, and the breadth is the point: it occupies the layer between raw environmental data and the statistical models that consume it. The package does not attempt to be a general-purpose GIS. It provides the operations that the Tethys ecosystem repeatedly needs, with strict metadata handling at the boundaries. Three consequences follow.

First, the storage layer is format-first rather than language-first. Every persisted object is readable by an external Zarr, NetCDF, Parquet, or Arrow implementation. This makes the lakehouse auditable outside Julia and avoids the long-term dependency risk of a language-specific serializer.

Second, the partitioning subsystem treats discretization as a modelling decision rather than a preprocessing detail. The choice of `area_method`, `target_units`, and graph construction changes the effective sample size, the interpretability of the BYM2 mixing parameter, and the spatial cross-validation folds. Exposing the algorithms and their diagnostics in one API makes those choices explicit and comparable.

Third, coordinate and geometry handling is explicit about failure. A CRS must be declared, a depth index must exist, and a polygon count must match a value count. The cost is additional argument passing; the benefit is that a silent misprojection or a recycled vector does not propagate into a model fit.

Several limitations are worth stating. Tessellation in geographic degrees is subject to distortion unless the caller projects first; the package documents the requirement but does not enforce it. The BYM2 scaling factor is computed from a dense symmetric eigendecomposition, which is appropriate for hundreds to a few thousand units but not for very large graphs. The medallion hierarchy is a convention, not a transactional catalog. The acquisition drivers depend on external services and are subject to their availability and licensing. Each of these is a boundary of the current scope rather than a hidden assumption.

To assist users working outside Julia, an experimental R port resides under `R/` to mirror these data structures and methods. The port has not yet undergone parity or performance benchmarking and should be treated as a structural reference rather than an equivalent implementation.

# Conclusion

Tethys.jl provides shared geospatial, storage, acquisition, and partitioning infrastructure across the Tethys modelling ecosystem. Consolidating these operations behind explicit metadata contracts, open cross-language formats, and documented failure modes reduces duplicated glue code, limits ad hoc format translation between coupled projects, and ensures that intermediate products from one modelling stage can be ingested systematically by another. 


