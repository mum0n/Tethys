# =============================================================================
# generate_figures.jl
#
# Demonstration figures for the Tethys manuscript. The script exercises the
# spatial partitioning, graph, CRS, masking, temporal discretization, and
# cross-mesh transfer subsystems on synthetic data and renders the results
# through TethysPlots. All outputs are written next to this file.
#
# Usage (from the Tethys project root):
#     julia --project=../TethysPlots media/generate_figures.jl
# =============================================================================

ENV["GKSwstype"] = "100"  # Headless GR backend

using Tethys
using TethysPlots
using TethysClimateData
using Plots
using DataFrames
using Graphs
using SparseArrays
using LinearAlgebra
using Random
using Statistics

const OUTDIR = @__DIR__
const RNG = MersenneTwister(20261207)

# -----------------------------------------------------------------------------
# Shared synthetic survey: two clustered patches on the Scotian Shelf
# -----------------------------------------------------------------------------

n1, n2 = 90, 70
lon = vcat(randn(RNG, n1) .* 0.55 .- 63.6, randn(RNG, n2) .* 0.75 .- 61.2)
lat = vcat(randn(RNG, n1) .* 0.40 .+ 44.1, randn(RNG, n2) .* 0.50 .+ 45.0)
survey = DataFrame(lon = lon, lat = lat)

# -----------------------------------------------------------------------------
# Figure 1: regular hexagonal mesh and adjacency
# -----------------------------------------------------------------------------

mesh = build_hex_mesh((-64.5, -62.0, 43.5, 45.0); cell_size_km = 22.0)
rows, cols, _ = findnz(mesh.W)

p1 = plot(
    aspect_ratio = :equal,
    title = "Hexagonal Mesh and Adjacency (S = $(mesh.n_units))",
    xlabel = "Longitude (°E)",
    ylabel = "Latitude (°N)",
    legend = false,
)
for poly in mesh.polygons_lonlat
    xs = [v[1] for v in poly]
    ys = [v[2] for v in poly]
    plot!(p1, xs, ys, seriestype = :shape, fillcolor = :steelblue,
          fillalpha = 0.10, linecolor = :steelblue, lw = 0.3, label = nothing)
end
for k in eachindex(rows)
    i, j = rows[k], cols[k]
    i < j || continue
    ci, cj = mesh.centroids_lonlat[i], mesh.centroids_lonlat[j]
    plot!(p1, [ci[1], cj[1]], [ci[2], cj[2]], color = :gray35, lw = 0.4,
          alpha = 0.6, label = nothing)
end
scatter!(p1, [c[1] for c in mesh.centroids_lonlat], [c[2] for c in mesh.centroids_lonlat],
         markersize = 1.6, color = :black, label = nothing)
save_plot(p1, joinpath(OUTDIR, "fig_hex_mesh.png"))

# -----------------------------------------------------------------------------
# Figure 2: tessellation comparison
# -----------------------------------------------------------------------------

panels = [
    (:hexagonal, "Hexagonal"),
    (:cvt, "Centroidal Voronoi (CVT)"),
    (:kvt, "K-Means Voronoi (KVT)"),
]
figs = Plots.Plot[]
for (method, label) in panels
    au = assign_spatial_units(
        survey; x = :lon, y = :lat, area_method = method,
        target_units = 9, exact_units = true, tolerance = 0.02
    )
    p = plot(
        aspect_ratio = :equal, title = label, legend = false,
        xlabel = "Longitude (°E)", ylabel = "Latitude (°N)",
    )
    for poly in au.polygons
        xs = [v[1] for v in poly]
        ys = [v[2] for v in poly]
        plot!(p, xs, ys, seriestype = :shape, fillcolor = :goldenrod,
              fillalpha = 0.18, linecolor = :black, lw = 0.6, label = nothing)
    end
    scatter!(p, survey.lon, survey.lat, markersize = 1.5, color = :gray20,
             alpha = 0.55, label = nothing)
    scatter!(p, [c[1] for c in au.centroids], [c[2] for c in au.centroids],
             markersize = 3.0, color = :crimson, label = nothing)
    push!(figs, p)
end
save_plot(plot(figs..., layout = (1, 3), size = (1200, 420)),
          joinpath(OUTDIR, "fig_tessellations.png"))

# -----------------------------------------------------------------------------
# Figure 3: adjacency graph and BYM2 scaling factor
# -----------------------------------------------------------------------------

au_graph = assign_spatial_units(
    survey; x = :lon, y = :lat, area_method = :hexagonal,
    target_units = 16, exact_units = true
)
W_graph = spatial_weights_matrix(au_graph.centroids; method = :knn, k = 4)
tau = scaling_factor_bym2(W_graph)

p3 = spatial_graph_plot(
    au_graph.centroids, W_graph;
    polygons = au_graph.polygons,
    hull_coords = au_graph.hull_coords,
    title = "kNN Adjacency Graph (τ = $(round(tau, digits = 4)))",
    edge_color = :steelblue,
    node_color = :black,
)
save_plot(p3, joinpath(OUTDIR, "fig_spatial_graph.png"))

# -----------------------------------------------------------------------------
# Figure 4: ICAR spectrum and BYM2 geometric mean
# -----------------------------------------------------------------------------

Q = Matrix(Diagonal(vec(sum(W_graph, dims = 2))) - W_graph)
ev = sort(eigvals(Symmetric(Q)))
ev_nz = ev[ev .> 1e-12]

p4 = plot(
    ev_nz, marker = :circle, markersize = 2.5, color = :navy, lw = 1.5,
    title = "ICAR Precision Spectrum (geometric mean = $(round(tau, digits = 4)))",
    xlabel = "Index", ylabel = "Eigenvalue λ", legend = false,
    yscale = :log10,
)
hline!(p4, [exp(mean(log.(ev_nz)))], color = :crimson, ls = :dash, lw = 1.5)
save_plot(p4, joinpath(OUTDIR, "fig_bym2_spectrum.png"))

# -----------------------------------------------------------------------------
# Figure 5: temporal discretization methods
# -----------------------------------------------------------------------------

time_like = vcat(randn(RNG, 260) .* 0.6 .+ 2.0, randn(RNG, 140) .* 1.8 .+ 9.0)
methods = [("quantile", "Quantile"), ("jenks", "Jenks"), ("kmeans", "K-means")]
tfigs = Plots.Plot[]
for (method, label) in methods
    disc = discretize_data(time_like; method = method, N_cat = 5)
    p = histogram(time_like, bins = 40, normalize = :pdf, color = :lightsteelblue,
                  linecolor = :white, legend = false, title = label,
                  xlabel = "Value", ylabel = "Density")
    for b in disc.brks[2:end-1]
        vline!(p, [b], color = :crimson, lw = 1.4, ls = :dash)
    end
    push!(tfigs, p)
end
save_plot(plot(tfigs..., layout = (3, 1), size = (700, 700)),
          joinpath(OUTDIR, "fig_temporal_bins.png"))

# -----------------------------------------------------------------------------
# Figure 6: cross-mesh transfer operator
# -----------------------------------------------------------------------------

au_coarse = assign_spatial_units(
    survey; x = :lon, y = :lat, area_method = :cvt,
    target_units = 6, exact_units = true, tolerance = 0.02
)
au_fine = assign_spatial_units(
    survey; x = :lon, y = :lat, area_method = :hexagonal,
    target_units = 32, exact_units = true
)
P = compute_network_transfer_matrix(au_coarse, au_fine; method = :area_weighted)
u_coarse = [sin(3.0 * (c[1] + 64.0)) + cos(3.0 * (c[2] - 44.0)) for c in au_coarse.centroids]
u_fine = P * u_coarse

p6a = choropleth(au_coarse.polygons, u_coarse; cmap = :viridis,
                 title = "Source Mesh (S = $(length(u_coarse)))",
                 show_colorbar = false)
p6b = choropleth(au_fine.polygons, u_fine; cmap = :viridis,
                 title = "Transferred Field (S = $(length(u_fine)))",
                 colorbar_label = "u")
save_plot(plot(p6a, p6b, layout = (1, 2), size = (1000, 420)),
          joinpath(OUTDIR, "fig_transfer_operator.png"))

# -----------------------------------------------------------------------------
# Figure 7: coastline and marine masking
# -----------------------------------------------------------------------------

glon = range(-66.2, -59.8, length = 46)
glat = range(43.2, 45.8, length = 34)
mask = [is_marine_water(x, y; coastline = SCOTIAN_SHELF_COASTLINE)
        for y in glat, x in glon]

p7 = plot(aspect_ratio = :equal, title = "Marine Masking on the Scotian Shelf",
          xlabel = "Longitude (°E)", ylabel = "Latitude (°N)", legend = :bottomleft)
for ring in SCOTIAN_SHELF_COASTLINE
    plot!(p7, ring.lons, ring.lats, seriestype = :path, color = :gray20,
          lw = 0.9, label = nothing)
end
scatter!(p7, [x for x in glon for _ in glat], [y for _ in glon for y in glat],
         marker_z = vec(mask), color = cgrad([:orange, :dodgerblue]),
         markersize = 2.2, markerstrokewidth = 0, label = nothing,
         colorbar = true, colorbar_title = "marine")
save_plot(p7, joinpath(OUTDIR, "fig_landmask.png"))

# -----------------------------------------------------------------------------
# Figure 8: geographic and shelf-rotated velocity frames
# -----------------------------------------------------------------------------

stations = [(-64.0, 43.5), (-63.0, 44.0), (-62.0, 44.5), (-61.0, 45.0)]
u_east = [0.25, 0.18, 0.30, 0.12]
v_north = [-0.10, -0.05, -0.15, 0.08]
theta = -25.8
u_grid = Float64[]
v_grid = Float64[]
for k in eachindex(stations)
    ug, vg = rotate_vector(u_east[k], v_north[k], theta)
    push!(u_grid, ug)
    push!(v_grid, vg)
end
sx = [s[1] for s in stations]
sy = [s[2] for s in stations]
p8a = quiver(sx, sy, quiver = (u_east, v_north), title = "Geographic (East/North)",
             xlabel = "Longitude (°E)", ylabel = "Latitude (°N)", color = :blue, lw = 2.0)
p8b = quiver(sx, sy, quiver = (u_grid, v_grid), title = "Shelf-Rotated (Along/Cross)",
             xlabel = "Longitude (°E)", ylabel = "Latitude (°N)", color = :darkgreen, lw = 2.0)
save_plot(plot(p8a, p8b, layout = (1, 2), size = (900, 380)),
          joinpath(OUTDIR, "fig_rotated_vectors.png"))

println("Wrote Tethys demonstration figures to ", OUTDIR)
