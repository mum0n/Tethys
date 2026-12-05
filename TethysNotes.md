# Tethys — Multidimensional Oceanographic Data, Geodesy, and Spatial Partitioning

This walkthrough demonstrates the foundational workflows of `Tethys.jl` and its visualization library `TethysPlots.jl`:

- **Multidimensional TethysDataset Architecture**: Axis definitions (`Dimension`), coordinate metadata (`CoordinateSystem`), and dataset wrapping (`TethysArray`, `TethysDataset`).
- **Spatial Slicing & Vertical Water-Column Profiling**: Bounding-box subsets and point sampling through continuous coordinate fields.
- **Geodesy & Rotated Oceanographic Velocity Frames**: Forward/inverse map projections (`CoordRefSystems.jl`) and vector transformations to shelf-aligned numerical grid orientations.
- **Coastal Geometry & Marine Domain Masking**: Topographic ray-casting, coastline containment, and barotropic wave speed capping.
- **Spatial Partitioning & Tessellation Algorithms**: Comparative analysis of hexagonal honeycombs (`:hexagonal`), Centroidal Voronoi (`:cvt`), and K-Means density balancing (`:kvt`).
- **Spatial Graph Topology & BYM2 Spectral Scaling**: Neighborhood adjacency matrices, island bridging via KD-tree links (`ensure_connected!`), and spectral scaling factor ($\tau$).
- **Spatiotemporal Synchronization**: Synchronizing space and time intervals into a unified index ($st = (t - 1) S + s$).
- **Cross-Mesh Topological Transfer Operators**: Linear transfer matrices ($P_{ji}$) for mapping latent fields between irregular polygonal meshes.
- **Hierarchical Lakehouse Persistence & Open Nested Formats**: Low-level chunked variable reading/writing with `TethysStorage`, plus unified `write_data` / `read_data` via Hierarchical Zarr and Apache Arrow IPC.
- **Ecosystem Visualization (`TethysPlots.jl`)**: Static vector choropleths, spatial graph topologies, hydrodynamic flow vectors, and standalone interactive Leaflet GIS dashboards.

## Environment Setup

```julia
using Pkg
Pkg.activate(".")

using Tethys
using TethysPlots
using DataFrames
using Dates
using Random
using Statistics
using LinearAlgebra
using SparseArrays
using Plots

default(size = (750, 480), palette = :viridis, legend = false)
```

---

## Multidimensional TethysDataset and 2D Spatial Heatmaps

`TethysDataset` couples numerical tensors with named coordinate axes (`Dimension`) and coordinate reference systems (`CoordinateSystem`). Below, a synthetic 2D bottom temperature field is generated over the Scotian Shelf ($\text{lon} \in [-66^\circ, -58^\circ]$, $\text{lat} \in [42^\circ, 47^\circ]$).

```julia
lons = collect(range(-66.0, -58.0, length = 50))
lats = collect(range(42.0, 47.0, length = 40))
d_lon = Dimension(name = :lon, size = length(lons), coords = lons, dim_type = DIM_SPATIAL)
d_lat = Dimension(name = :lat, size = length(lats), coords = lats, dim_type = DIM_SPATIAL)

temp_field = [
    Float32(4.0 + 3.0 * sin((x + 66.0) / 8.0 * π) - 2.5 * ((y - 42.0) / 5.0) + 0.3 * randn())
    for x in lons, y in lats
]

crs_wgs84 = CoordinateSystem(crs = "EPSG:4326")
ga_temp = TethysArray(temp_field; dims = [d_lon, d_lat], crs = crs_wgs84)
ds_ocean = TethysDataset(
    Dict("temperature" => ga_temp),
    Dict(:lon => TethysArray(lons; dims = [d_lon]), :lat => TethysArray(lats; dims = [d_lat])),
    Dict(:lon => d_lon, :lat => d_lat);
    crs = crs_wgs84
)

heatmap(
    lons, lats, temp_field',
    title = "Bottom Temperature Field (°C)",
    xlabel = "Longitude (°E)",
    ylabel = "Latitude (°N)",
    colorbar = true
)
```

---

## Spatial Slicing and Vertical Water-Column Profiling

`slice_dataset` extracts coordinate hyperslabs, while `sample_dataset` and `sample_profile` query continuous fields at arbitrary station points.

```julia
depths = [0.0, 10.0, 25.0, 50.0, 100.0, 200.0, 400.0, 800.0]
d_depth = Dimension(name = :depth, size = length(depths), coords = depths, dim_type = DIM_SPATIAL)

temp_3d = zeros(Float32, length(lons), length(lats), length(depths))
for (k, z) in enumerate(depths)
    decay = exp(-z / 120.0)
    temp_3d[:, :, k] = temp_field .* Float32(decay) .+ Float32(2.0 * (1.0 - decay))
end

ga_3d = TethysArray(temp_3d; dims = [d_lon, d_lat, d_depth], crs = crs_wgs84)
ds_cube = TethysDataset(
    Dict("temperature" => ga_3d),
    Dict(
        :lon => TethysArray(lons; dims = [d_lon]),
        :lat => TethysArray(lats; dims = [d_lat]),
        :depth => TethysArray(depths; dims = [d_depth])
    ),
    Dict(:lon => d_lon, :lat => d_lat, :depth => d_depth);
    crs = crs_wgs84
)

stn_lon, stn_lat = -63.5, 44.2
profile = sample_profile(ds_cube, ["temperature"]; lon = stn_lon, lat = stn_lat)

plot(
    profile["temperature"], profile[:depth],
    yflip = true,
    title = "Water Column Temperature Profile at (-63.5°E, 44.2°N)",
    xlabel = "Temperature (°C)",
    ylabel = "Depth (m)",
    lw = 2.5,
    marker = :circle,
    color = :crimson
)
```

---

## Geodesy and Rotated Oceanographic Velocity Frames

Ocean circulation models (e.g., FVCOM, NEMO) align numerical grids along regional bathymetric isobaths. Eastward and northward velocities $(u_{\text{east}}, v_{\text{north}})$ rotate into along-shore and cross-shore grid velocities via:

$$\begin{pmatrix} u_{\text{grid}} \\ v_{\text{grid}} \end{pmatrix} = \begin{pmatrix} \cos\theta & -\sin\theta \\ \sin\theta & \cos\theta \end{pmatrix} \begin{pmatrix} u_{\text{east}} \\ v_{\text{north}} \end{pmatrix}$$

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

p_geo = quiver(
    [c[1] for c in stn_coords], [c[2] for c in stn_coords],
    quiver = (u_east .* 1.5, v_north .* 1.5),
    title = "Geographic Frame (East / North)",
    xlabel = "Longitude (°E)", ylabel = "Latitude (°N)",
    color = :blue, lw = 2.0
)
p_rot = quiver(
    [c[1] for c in stn_coords], [c[2] for c in stn_coords],
    quiver = (u_grid .* 1.5, v_grid .* 1.5),
    title = "Rotated Frame (Along / Cross Shelf)",
    xlabel = "Longitude (°E)", ylabel = "Latitude (°N)",
    color = :darkgreen, lw = 2.0
)
plot(p_geo, p_rot, layout = (1, 2), size = (850, 360))
```

---

## Coastal Boundaries, Marine Masking, and Wave Speeds

`Tethys` bundles validated coastal contours (`SCOTIAN_SHELF_COASTLINE`) and provides polygon containment checks (`is_marine_water`). Restricting maximum water depth $H_{\max}$ constrains the barotropic gravity wave speed:

$$c_{\text{grav}} = \sqrt{g H_{\max}} \le 121.3\,\text{m/s}$$

```julia
rng_mask = MersenneTwister(101)
pts_lon = rand(rng_mask, 150) .* 4.0 .- 66.0
pts_lat = rand(rng_mask, 150) .* 3.0 .+ 43.5

marine_status = [
    is_marine_water(pts_lon[i], pts_lat[i]; coastline = SCOTIAN_SHELF_COASTLINE)
    for i in 1:150
]

p_coast = plot(
    title = "Coastline Delineation & Marine Water Classification",
    xlabel = "Longitude (°E)",
    ylabel = "Latitude (°N)"
)

for ring in SCOTIAN_SHELF_COASTLINE
    plot!(p_coast, ring.lons, ring.lats, color = :gray30, lw = 1.2, fill = (0, 0.25, :gray70))
end

scatter!(p_coast, pts_lon[marine_status], pts_lat[marine_status], color = :dodgerblue, ms = 4, label = "Marine Water")
scatter!(p_coast, pts_lon[.!marine_status], pts_lat[.!marine_status], color = :darkorange, ms = 5, marker = :square, label = "Terrestrial Land")
p_coast
```

---

## Spatial Discretization and Tessellation Algorithms

Comparing three tessellation strategies in `Tethys.Partitioning`:

- **`:hexagonal`**: Honeycomb cells maximizing area-to-perimeter ratios with uniform 6-neighbor topology.
- **`:cvt`**: Centroidal Voronoi Tessellation via Lloyd's relaxation, minimizing geometric quantization energy.
- **`:kvt`**: K-Means density-balanced Voronoi, concentrating units in high-density survey areas.

```julia
rng_tess = MersenneTwister(2024)
c1_x = randn(rng_tess, 200) .* 0.8 .- 63.5; c1_y = randn(rng_tess, 200) .* 0.6 .+ 44.2
c2_x = randn(rng_tess, 150) .* 1.2 .- 61.0; c2_y = randn(rng_tess, 150) .* 0.8 .+ 45.0
obs_df = DataFrame(lon = vcat(c1_x, c2_x), lat = vcat(c1_y, c2_y))

au_hex = assign_spatial_units(obs_df; x = :lon, y = :lat, area_method = :hexagonal, target_units = 14, exact_units = true)
au_cvt = assign_spatial_units(obs_df; x = :lon, y = :lat, area_method = :cvt, target_units = 14)
au_kvt = assign_spatial_units(obs_df; x = :lon, y = :lat, area_method = :kvt, target_units = 14)

p_hex = plot_partition(au_hex; data = obs_df, x = :lon, y = :lat, title = "Hexagonal (:hexagonal)")
p_cvt = plot_partition(au_cvt; data = obs_df, x = :lon, y = :lat, title = "Centroidal Voronoi (:cvt)")
p_kvt = plot_partition(au_kvt; data = obs_df, x = :lon, y = :lat, title = "K-Means Density (:kvt)")

plot(p_hex, p_cvt, p_kvt, layout = (1, 3), size = (1000, 340))
```

---

## Spatial Graph Topology, Island Bridging, and BYM2 Scaling

Intrinsic Autoregressive (ICAR) and Besag-York-Mollié (BYM2) models require a connected spatial graph $\mathcal{G}$ with a single rank deficiency. `scaling_factor_bym2` computes the geometric mean scaling factor:

$$\tau = \exp\left( -\frac{1}{S-1} \sum_{i=1}^{S-1} \ln \lambda_i \right)$$

```julia
centroids = au_hex.centroids
W_sparse = spatial_weights_matrix(centroids; method = :knn, k = 4)
tau_scale = scaling_factor_bym2(W_sparse)

spatial_graph_plot(
    au_hex.polygons, W_sparse;
    centroids = centroids,
    title = "Spatial Adjacency Network (τ = $(round(tau_scale, digits=4)))",
    edge_color = :steelblue,
    edge_lw = 1.3,
    poly_linecolor = :gray80
)
```

---

## Spatiotemporal Synchronization

`assign_spatiotemporal_units` maps multi-year observational data into discrete space-time cells using:

$$st = (t - 1) \cdot S + s$$

```julia
obs_df.year = rand(MersenneTwister(999), 2020:2024, nrow(obs_df))

st_results = assign_spatiotemporal_units(
    obs_df;
    space_x = :lon,
    space_y = :lat,
    time_var = :year,
    area_method = :hexagonal,
    target_units = 12,
    exact_units = true,
    time_method = "unique"
)

S_count = length(st_results.au_spatial.centroids)
T_count = st_results.au_temporal.N_cat

st_matrix = zeros(Int, S_count, T_count)
for i in 1:nrow(obs_df)
    st_matrix[st_results.s_idx[i], st_results.t_idx[i]] += 1
end

p_st_heat = heatmap(
    2020:2024, 1:S_count, st_matrix,
    title = "Observation Counts by Space-Time Unit",
    xlabel = "Year (t)",
    ylabel = "Spatial Unit Index (s)",
    colorbar = true
)

spatial_totals = vec(sum(st_matrix, dims = 2))
p_st_choro = choropleth(
    st_results.au_spatial.polygons, spatial_totals;
    title = "Marginal Spatial Intensity (Total Obs)",
    cmap = :plasma,
    colorbar_label = "Observations",
    show_colorbar = true
)

plot(p_st_heat, p_st_choro, layout = (1, 2), size = (900, 380))
```

---

## Cross-Mesh Topological Transfer Operators (Resharding)

`compute_network_transfer_matrix` constructs a linear transfer operator $P \in \mathbb{R}^{N_{\text{dest}} \times N_{\text{src}}}$ via geometric area-weighted intersection:

$$P_{j, i} = \frac{\text{Area}(B_j \cap A_i)}{\text{Area}(B_j)}, \quad \sum_{i=1}^{N_{\text{src}}} P_{j, i} = 1$$

```julia
au_coarse = assign_spatial_units(obs_df.lon, obs_df.lat; area_method = :cvt, target_units = 10)
au_fine = assign_spatial_units(obs_df.lon, obs_df.lat; area_method = :hexagonal, target_units = 30)

P_transfer = compute_network_transfer_matrix(au_coarse, au_fine; method = :area_weighted)
u_coarse = [Float64(sin(c[1] * 0.5) + cos(c[2] * 0.5)) for c in au_coarse.centroids]
u_fine = P_transfer * u_coarse

p_c = choropleth(au_coarse.polygons, u_coarse; title = "Coarse Mesh (10 units)", cmap = :viridis, show_colorbar = false)
p_f = choropleth(au_fine.polygons, u_fine; title = "Resharded Fine Mesh (30 units)", cmap = :viridis, show_colorbar = true, colorbar_label = "Field Value")
plot(p_c, p_f, layout = (1, 2), size = (850, 380))
```

---

## Hierarchical Lakehouse Persistence & Open Nested Formats

`TethysStorage` manages multi-group Zarr/NCZarr, NetCDF-4, Arrow, and Parquet archives, while `write_data` / `read_data` persist `TethysDataset` and arbitrary nested `Dict`, `NamedTuple`, `DataFrame`, $N$-D array, and ragged `Vector{Vector{T}}` structures to open, cross-language formats (Hierarchical Zarr and Apache Arrow IPC) instead of `.jld2` or `.rds`/`.rdata`.

```julia
mktempdir() do tmp_dir
    # 1. TethysStorage multi-group archive
    store_file = joinpath(tmp_dir, "lakehouse_demo.zarr")
    gs = open_tethys_storage(store_file; backend = :zarr, create = true)
    create_storage_group(gs, "simulation_2024")
    test_payload = [Float32(i * 1.5 + j) for i in 1:20, j in 1:15]
    write_storage_variable!(gs, "simulation_2024", "hydrography_temp", test_payload)
    read_back = read_storage_variable(gs, "simulation_2024", "hydrography_temp")
    close_tethys_storage(gs)

    # 2. Complex nested lists via Hierarchical Zarr and Arrow IPC
    nested_payload = Dict(
        "metadata" => (region = "Scotian Shelf", date = Date(2025, 6, 15)),
        "grid" => test_payload,
        "ragged_neighbors" => [[2, 3], [1, 3], [1, 2]],
        "summary" => obs_df[1:5, :]
    )
    write_data(joinpath(tmp_dir, "archive.zarr"), nested_payload; overwrite = true)
    write_data(joinpath(tmp_dir, "archive.arrow"), nested_payload; overwrite = true)

    from_zarr = read_data(joinpath(tmp_dir, "archive.zarr"))
    from_arrow = read_data(joinpath(tmp_dir, "archive.arrow"))
    (zarr_ok = from_zarr["grid"] == test_payload, arrow_ok = from_arrow["ragged_neighbors"] == [[2, 3], [1, 3], [1, 2]])
end
```

---

## Interactive GIS Mapping with Leaflet.js

```julia
m_leaf = leaflet_choropleth(
    au_hex.polygons, [c[1] for c in au_hex.centroids];
    title = "Scotian Shelf Hexagonal Lattice",
    colorbar_label = "Longitude Centroid (°E)",
    cmap = :viridis,
    line_weight = 1.0,
    fill_opacity = 0.65
)
```

---

## Hydrodynamic Velocity Fields and Oceanographic Sections

```julia
cents = au_hex.centroids
vx = [0.15 * cos(c[2] * 2π / 5.0) for c in cents]
vy = [0.10 * sin(c[1] * 2π / 5.0) for c in cents]
p_arrows = plot_advection_arrows(
    au_hex.polygons, vx, vy;
    centroids = cents,
    title = "Surface Advection Velocity Field",
    arrow_color = :navy,
    scale = 0.8
)

stn_lons = collect(range(-65.0, -61.0, length = 5))
depth_layers = collect(range(0.0, 300.0, length = 10))
temp_sec = [Float64(15.0 * exp(-z / 80.0) + 2.0 * sin(x)) for x in stn_lons, z in depth_layers]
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

plot(p_arrows, p_sec, layout = (1, 2), size = (1000, 420))
```
