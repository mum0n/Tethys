# =============================================================================
# generate_figures.jl
#
# Reproducible demonstration figures for TethysPlots.md.
# A synthetic 4 x 3 areal tessellation on a small geographic window is used as
# the common spatial domain. Figures are written to the media/ directory.
#
# Usage (from the TethysPlots project root):
#     julia --project=. media/generate_figures.jl
# =============================================================================

ENV["GKSwstype"] = "100"  # Headless GR backend

using TethysPlots
using Plots
using Graphs
using SparseArrays
using LinearAlgebra
using Statistics

const OUTDIR = joinpath(@__DIR__)
const NX = 4
const NY = 3
const LON0 = -64.0
const LAT0 = 44.0
const CELL = 0.2

# -----------------------------------------------------------------------------
# Synthetic tessellation
# -----------------------------------------------------------------------------

unit_index(i, j) = (j - 1) * NX + i

polygons = Vector{Vector{Tuple{Float64, Float64}}}()
centroids = Tuple{Float64, Float64}[]

for j in 1:NY
    for i in 1:NX
        x = LON0 + (i - 1) * CELL
        y = LAT0 + (j - 1) * CELL
        push!(polygons, [(x, y), (x + CELL, y), (x + CELL, y + CELL), (x, y + CELL)])
        push!(centroids, (x + CELL / 2, y + CELL / 2))
    end
end

S = length(polygons)
g = SimpleGraph(S)
for j in 1:NY
    for i in 1:NX
        u = unit_index(i, j)
        i < NX && add_edge!(g, u, unit_index(i + 1, j))
        j < NY && add_edge!(g, u, unit_index(i, j + 1))
    end
end

W = spzeros(Float64, S, S)
for e in edges(g)
    W[src(e), dst(e)] = 1.0
    W[dst(e), src(e)] = 1.0
end

hull_coords = [
    (LON0, LAT0),
    (LON0 + NX * CELL, LAT0),
    (LON0 + NX * CELL, LAT0 + NY * CELL),
    (LON0, LAT0 + NY * CELL),
]

au = (
    polygons = polygons,
    centroids = centroids,
    graph = g,
    W = W,
    hull_coords = hull_coords,
)

# Habitat suitability: smooth unimodal field over the tessellation
hsi = Float64[]
for (x, y) in centroids
    push!(hsi, exp(-((x - (LON0 + 0.45))^2 + (y - (LAT0 + 0.30))^2) / (2 * 0.035^2)))
end
hsi ./= maximum(hsi)

# Row-stochastic movement kernel biased toward higher suitability
Gamma = zeros(Float64, S, S)
for i in 1:S
    nbrs = neighbors(g, i)
    w = exp.(2.0 .* (hsi[nbrs] .- hsi[i]))
    Gamma[i, i] = 0.6
    Gamma[i, nbrs] = 0.4 .* w ./ sum(w)
end

# Hydrographic fields: units x depth levels
depth_levels = [5.0, 25.0, 50.0]
N2 = [1e-4 * (1 + 0.5 * k) * (0.5 + hsi[s]) for s in 1:S, k in 1:3]
salinity = [31.0 + 2.0 * hsi[s] - 0.03 * depth_levels[k] for s in 1:S, k in 1:3]
temperature = [14.0 - 0.15 * depth_levels[k] + 1.5 * hsi[s] for s in 1:S, k in 1:3]
kappa_v = [1e-3 * exp(-0.04 * depth_levels[k]) * (0.5 + hsi[s]) for s in 1:S, k in 1:3]
nu_v = [1e-2 * exp(-0.04 * depth_levels[k]) * (0.5 + hsi[s]) for s in 1:S, k in 1:3]
depths = [80.0 + 10.0 * sin(2 * pi * (s - 1) / S) for s in 1:S]

hydro = (
    N2 = N2,
    salinity = salinity,
    temperature = temperature,
    kappa_v = kappa_v,
    nu_v = nu_v,
    depth_levels = depth_levels,
    depths = depths,
)

# -----------------------------------------------------------------------------
# Figure 1: spatial partition and adjacency graph
# -----------------------------------------------------------------------------

p1 = plot_partition(au; title = "Areal Units and Spatial Adjacency W")
save_plot(p1, joinpath(OUTDIR, "fig_partition.png"))

# -----------------------------------------------------------------------------
# Figure 2: habitat suitability choropleth
# -----------------------------------------------------------------------------

p2 = choropleth(
    polygons,
    hsi;
    cmap = :viridis,
    title = "Habitat Suitability Index",
    colorbar_label = "HSI",
)
save_plot(p2, joinpath(OUTDIR, "fig_hsi_choropleth.png"))

# -----------------------------------------------------------------------------
# Figure 3: continuous Matérn-3/2 surface reconstruction
# -----------------------------------------------------------------------------

scatter_coords = hcat(
    [c[1] + 0.08 * sin(1.7 * k) for (k, c) in enumerate(centroids)],
    [c[2] + 0.08 * cos(1.3 * k) for (k, c) in enumerate(centroids)],
)
surface_values = [2.0 * sin(6.0 * (c[1] - LON0)) + cos(5.0 * (c[2] - LAT0)) for c in centroids]

p3 = plot_spatial_surface(
    scatter_coords,
    surface_values;
    grid_res = 120,
    cmap = :balance,
    show_contours = true,
    polygons = polygons,
    title = "Matérn-3/2 Surface Reconstruction",
    colorbar_title = "z(x)",
)
save_plot(p3, joinpath(OUTDIR, "fig_matern_surface.png"))

# -----------------------------------------------------------------------------
# Figure 4: advective drift field over suitability
# -----------------------------------------------------------------------------

p4 = plot_advection_arrows(
    au;
    hsi = hsi,
    velocity = 1.0,
    arrow_color = :white,
    title = "Advective Drift on the Suitability Gradient",
)
save_plot(p4, joinpath(OUTDIR, "fig_advection.png"))

# -----------------------------------------------------------------------------
# Figure 5: stationary residence distribution
# -----------------------------------------------------------------------------

p5 = plot_residence_time_map(Gamma, au; title = "Stationary Residence Distribution π")
save_plot(p5, joinpath(OUTDIR, "fig_residence.png"))

# -----------------------------------------------------------------------------
# Figure 6: hydrodynamic stratification diagnostics
# -----------------------------------------------------------------------------

p6 = plot_hydrodynamic_stratification(hydro, au; depth_level = 2)
save_plot(p6, joinpath(OUTDIR, "fig_stratification.png"))

# -----------------------------------------------------------------------------
# Figure 7: vertical transect section with seafloor masking
# -----------------------------------------------------------------------------

p7 = plot_hydrodynamic_section(
    hydro,
    au;
    var = :temperature,
    coordinate = :lat,
    slice_val = LAT0 + CELL,
    title = "Temperature Transect with Seafloor Bedrock",
)
save_plot(p7, joinpath(OUTDIR, "fig_section.png"))

# -----------------------------------------------------------------------------
# Figure 8: timeseries with credible interval ribbon
# -----------------------------------------------------------------------------

t = collect(1:60)
mu = sin.(t ./ 8) .+ 0.03 .* t
lo = mu .- 0.35 .- 0.05 .* cos.(t ./ 5)
hi = mu .+ 0.35 .+ 0.05 .* cos.(t ./ 5)

p8 = timeseries_ci(
    t,
    mu,
    lo,
    hi;
    color = :royalblue,
    title = "Posterior Mean with Credible Interval",
    xlabel = "Time step",
    ylabel = "Effect",
)
save_plot(p8, joinpath(OUTDIR, "fig_timeseries_ci.png"))

# -----------------------------------------------------------------------------
# Interactive HTML export
# -----------------------------------------------------------------------------

m = choropleth(
    polygons,
    hsi;
    mode = :leaflet,
    cmap = :viridis,
    title = "Interactive Habitat Suitability Map",
    colorbar_label = "HSI",
    tooltip_prefix = "Unit",
)
save_html(m, joinpath(OUTDIR, "fig_interactive_map.html"))

println("Wrote demonstration figures to ", OUTDIR)
