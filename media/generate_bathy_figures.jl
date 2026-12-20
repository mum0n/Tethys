# =============================================================================
#  media/generate_figures.jl -- demonstration figures for TethysBathy.md
#
#  Run from the Tethys project root:
#      julia --project=. media/generate_bathy_figures.jl
#
#  The script is offline: it builds a synthetic shelf elevation, stores it in a
#  temporary repository, assimilates it with a second synthetic source, and
#  renders the results through TethysPlots.
# =============================================================================

ENV["GKSwstype"] = "100"  # headless GR

using Tethys
using TethysPlots
using TethysBathy
using Statistics

const FIGDIR = joinpath(@__DIR__, "figures")
mkpath(FIGDIR)

# -----------------------------------------------------------------------------
# A synthetic shelf: a deep basin offshore and a shallow bank near the coast.
# -----------------------------------------------------------------------------
lon = collect(range(-66.0, -58.0, length = 160))
lat = collect(range(42.0, 47.0, length = 120))

function shelf_elevation(lon, lat)
    return [
        -(40.0
          + 1800.0 * exp(-((x + 63.0) / 1.8)^2) * exp(-((y - 44.2) / 1.2)^2)
          + 25.0 * sin(2π * (x + 66.0) / 0.9)
          + 10.0 * cos(2π * (y - 42.0) / 0.6))
        for x in lon, y in lat
    ]
end

elevation = shelf_elevation(lon, lat)
bathy = elevation_dataset(
    elevation, lon, lat;
    attrs = Dict{String, Any}("title" => "Synthetic Scotian Shelf"),
)

# A coarse second source, as a sounding product would be.
coarse_lon = collect(range(-66.0, -58.0, length = 33))
coarse_lat = collect(range(42.0, 47.0, length = 25))
coarse = [
    mean(elevation[max(1, 5i - 4):min(160, 5i), max(1, 5j - 4):min(120, 5j)])
    for i in eachindex(coarse_lon), j in eachindex(coarse_lat)
]
coarse_ds = elevation_dataset(coarse, coarse_lon, coarse_lat;
                              attrs = Dict{String, Any}("source" => "coarse"))

# -----------------------------------------------------------------------------
# A representative coastline ring (closed polygon around a headland).
# -----------------------------------------------------------------------------
headland = coastline_ring(
    [-64.6, -64.2, -63.9, -64.1, -64.5, -64.6],
    [44.0, 43.9, 44.2, 44.5, 44.4, 44.0];
    name = "Headland", code = :headland,
)
rings = [headland]

# -----------------------------------------------------------------------------
# Figure 1: bathymetry with hillshade, isobaths, and coastline.
# -----------------------------------------------------------------------------
p_bathy = plot_bathymetry(
    bathy;
    hillshade = true,
    contours = true,
    contour_levels = 12,
    coastline = rings,
    cmap = :viridis,
    title = "Assimilated shelf bathymetry",
    colorbar_title = "Elevation (m)",
)
save_plot(p_bathy, joinpath(FIGDIR, "fig_bathymetry.png"))

# -----------------------------------------------------------------------------
# Figure 2: coastline.
# -----------------------------------------------------------------------------
p_coast = plot_coastline(
    rings;
    region = (-65.0, -63.5, 43.6, 44.8),
    title = "Coastline rings",
    linewidth = 1.6,
)
save_plot(p_coast, joinpath(FIGDIR, "fig_coastline.png"))

# -----------------------------------------------------------------------------
# Figure 3: repository assimilation of two sources at 0.05 degrees.
# -----------------------------------------------------------------------------
repo = BathyRepository(root = mktempdir())

# The demonstration registers the coarse and synthetic grids as local sources
# instead of downloading ETOPO.
register_bathy_source!(BathySource(key = :demo_coarse, title = "Coarse demo",
                                   kind = :gridded, priority = 20,
                                   vertical_datum = "MSL"))
register_bathy_source!(BathySource(key = :demo_fine, title = "Fine demo",
                                   kind = :multibeam, priority = 80,
                                   vertical_datum = "MSL"))

coarse_path = joinpath(repo.root, "coarse_demo.zarr")
fine_path = joinpath(repo.root, "fine_demo.zarr")
save_dataset(coarse_path, coarse_ds; backend = :zarr, overwrite = true)
save_dataset(fine_path, bathy; backend = :zarr, overwrite = true)

demo_config = assimilation_config(
    region = (-64.0, -62.0, 43.0, 45.0),
    resolution_deg = 0.05,
    sources = [:demo_coarse, :demo_fine],
    blend = :priority,
    datum_offsets = Dict("MSL" => 0.0),
    key = :demo_assimilation,
)
product = assimilate_bathymetry(
    repo;
    config = demo_config,
    paths = Dict(:demo_coarse => coarse_path, :demo_fine => fine_path),
    verbose = false,
)

p_assim = plot_bathymetry(
    product;
    hillshade = true,
    title = "Assimilated product (priority blend)",
    colorbar_title = "Elevation (m)",
)
save_plot(p_assim, joinpath(FIGDIR, "fig_assimilation.png"))

println("Wrote figures to ", FIGDIR)
