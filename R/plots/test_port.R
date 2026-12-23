# Smoke test for the R port of TethysPlots.
# Run from the Tethys project root:
#     Rscript R/plots/test_port.R

source("R/plots/TethysPlots.R")

# Base graphics draw on the default device. Use a null PDF device so the
# smoke test does not leave Rplots.pdf in the project root.
pdf(NULL)

## Synthetic areal units
polys = list(
  rbind(c(0, 0), c(1, 0), c(1, 1), c(0, 1)),
  rbind(c(1, 0), c(2, 0), c(2, 1), c(1, 1)),
  rbind(c(0, 1), c(1, 1), c(1, 2), c(0, 2)),
  rbind(c(1, 1), c(2, 1), c(2, 2), c(1, 2))
)
cents = list(c(0.5, 0.5), c(1.5, 0.5), c(0.5, 1.5), c(1.5, 1.5))
W = matrix(0, 4, 4)
W[1, 2] = W[2, 1] = 1
W[1, 3] = W[3, 1] = 1
W[2, 4] = W[4, 2] = 1
W[3, 4] = W[4, 3] = 1
au = list(polygons = polys, centroids = cents, graph = W, W = W,
          hull_coords = rbind(c(0, 0), c(2, 0), c(2, 2), c(0, 2)),
          wkt = "EPSG:4326")

## Geometry helpers
xy = poly_xy(polys[[1]])
stopifnot(length(xy$x) == 4L, length(xy$y) == 4L)
cc = centroids_xy(cents)
stopifnot(length(cc$x) == 4L)
grid = build_spatial_domain_grid(cents, grid_res = 20)
stopifnot(length(grid$grid_x) == 20L)
surf = reconstruct_spatial_surface(cents, c(1, 2, 3, 4), grid_res = 15)
stopifnot(all(dim(surf$surface) == c(15, 15)))
einfo = extract_graph_edges_and_degrees(W)
stopifnot(nrow(einfo$edges) == 4L, sum(einfo$degrees) == 8L)

## Colour helpers
cols = get_cscheme("viridis")
stopifnot(length(cols) == 256L)
stopifnot(map_color_from_range(cols, NaN, 0, 1) == "#64748b")
stopifnot(map_color_from_range(cols, 0, 0, 1) == cols[1])
stopifnot(map_color_from_range(cols, 1, 0, 1) == cols[256])
rgb = hex_to_rgb("#ff0000")
stopifnot(abs(rgb[1, 1] - 1) < 1e-12, rgb_to_hex(rgb[1, 1], 0, 0) == "#FF0000")
err = tryCatch({ rgb_to_hex(1.5, 0, 0); FALSE }, error = function(e) TRUE)
stopifnot(err)
err = tryCatch({ rgb_to_hex(c(0, 0.5), 0, 0); FALSE }, error = function(e) TRUE)
stopifnot(err)
stopifnot(length(get_cscheme("#ff0000")) == 256L)
stopifnot(identical(get_cscheme(c("#ff0000", "#00ff00")),
                    c("#ff0000", "#00ff00")))

## JSON / HTML escaping
stopifnot(.to_json(1) == "1", .to_json(c(1, 2)) == "[1,2]",
          .to_json_array(1) == "[1]")
esc = .json_escape("<script>&")
stopifnot(grepl("\\u003c", esc, fixed = TRUE),
          grepl("\\u003e", esc, fixed = TRUE),
          grepl("\\u0026", esc, fixed = TRUE))
stopifnot(.html_escape("<b>") == "&lt;b&gt;")

## Theme
theme = create_theme(fontsize = 11)
stopifnot(theme$legendfontsize == 11)

## Static plots
tmp = tempfile(fileext = ".png")
p = choropleth(polys, c(1, 2, 3, 4), title = "Test", colorbar_label = "Value")
stopifnot(inherits(p, "tethys_plot"))
save_plot(p, tmp)
stopifnot(file.exists(tmp), file.info(tmp)$size > 0)
unlink(tmp)

p_graph = plot_partition(au, title = "Partition")
stopifnot(inherits(p_graph, "tethys_plot"))
p_hsi = plot_hsi_choropleth(c(0.3, 0.8, 0.5, 0.9), au, show_centroids = TRUE)
stopifnot(inherits(p_hsi, "tethys_plot"))
p_diff = plot_diffusion_map(c(0.5, 1.2, 0.8, 1.5), au)
stopifnot(inherits(p_diff, "tethys_plot"))
Gamma = matrix(c(0.7, 0.1, 0.1, 0.1,
                 0.1, 0.7, 0.1, 0.1,
                 0.1, 0.1, 0.7, 0.1,
                 0.1, 0.1, 0.1, 0.7), 4, 4, byrow = TRUE)
p_res = plot_residence_time_map(Gamma, au)
stopifnot(inherits(p_res, "tethys_plot"))
p_adv = plot_advection_arrows(au, hsi = c(0.3, 0.8, 0.5, 0.9))
stopifnot(inherits(p_adv, "tethys_plot"))
p_kde = plot_kde_simple(cents, grid_res = 25)
stopifnot(inherits(p_kde, "tethys_plot"))
p_surf = plot_spatial_surface(cents, c(1, 2, 3, 4), grid_res = 15)
stopifnot(inherits(p_surf, "tethys_plot"))
p_ci = timeseries_ci(1:10, sin(1:10), sin(1:10) - 0.3, sin(1:10) + 0.3,
                     title = "CI")
stopifnot(inherits(p_ci, "tethys_plot"))
p_paths = render_paths(p, list(c(1, 2, 4), c(1, 3, 4)), au = au)
stopifnot(inherits(p_paths, "tethys_plot"))
p_occ = map_point_occupancy(polys, cents, 2L, 3L)
stopifnot(inherits(p_occ, "tethys_plot"))
p_ind = map_individual_occupancy(matrix(c(1, 3, 2, 4), nrow = 2, byrow = TRUE),
                                 1L, 2L, au)
stopifnot(inherits(p_ind, "tethys_plot"))
p_hex = plot_hexagonal_field(c(1, 2, 3, 4), au, show_colorbar = FALSE)
stopifnot(inherits(p_hex, "tethys_plot"))
msg = tryCatch(map_point_occupancy(polys, cents, NA), error = function(e)
  conditionMessage(e))
stopifnot(grepl("id must be", msg))
err = tryCatch({ map_point_occupancy(polys, cents, 2.5); FALSE },
               error = function(e) TRUE)
stopifnot(err)

hydro = list(
  N2 = cbind(c(1e-4, 2e-4, 1.5e-4, 2.5e-4), c(0.8e-4, 1.6e-4, 1.2e-4, 2.0e-4)),
  salinity = cbind(c(31.5, 32.8, 31.8, 33.1), c(31.0, 32.2, 31.4, 32.6)),
  temperature = cbind(c(14, 6, 13.5, 5.5), c(9, 4, 8.5, 3.5)),
  kappa_v = cbind(c(1e-3, 1e-5, 2e-3, 1.2e-5), c(5e-4, 5e-6, 1e-3, 6e-6)),
  nu_v = cbind(c(1e-2, 1e-4, 1.5e-2, 1.1e-4), c(5e-3, 5e-5, 7e-3, 6e-5)),
  depth_levels = c(5, 50),
  depths = c(80, 90, 100, 110)
)
p_strat = plot_hydrodynamic_stratification(hydro, au, depth_level = 1)
stopifnot(inherits(p_strat, "tethys_plot"))
p_hdiff = plot_hydrodynamic_diffusion(hydro, au, depth_level = 1)
stopifnot(inherits(p_hdiff, "tethys_plot"))
p_sec = plot_hydrodynamic_section(hydro, au, var = "temperature",
                                  coordinate = "lon", slice_val = 0.5,
                                  tolerance = 2.0)
stopifnot(inherits(p_sec, "tethys_plot"))
p_sec2 = plot_hydrodynamic_section(hydro, au, var = "temperature",
                                   z_coords = c(-5, -50))
stopifnot(inherits(p_sec2, "tethys_plot"))
err = tryCatch({ plot_hydrodynamic_section(hydro, au, var = "temperature",
                                          z_coords = c(5, 50, 100)); FALSE },
               error = function(e) TRUE)
stopifnot(err)
p_ci_na = timeseries_ci(1:4, c(1, NA, 3, 4), c(0.5, NA, 2.5, 3.5),
                        c(1.5, NA, 3.5, 4.5))
stopifnot(inherits(p_ci_na, "tethys_plot"))
err = tryCatch({ timeseries_ci(1:3, 1:3, 1:2, 1:3); FALSE },
               error = function(e) TRUE)
stopifnot(err)
err = tryCatch({ timeseries_ci(1:3, 1:3, c(2, 2, 2), 1:3); FALSE },
               error = function(e) TRUE)
stopifnot(err)
pi_hat = .stationary_distribution(Gamma)
stopifnot(abs(sum(pi_hat) - 1) < 1e-8, all(pi_hat >= 0))

## Leaflet maps
m_ch = leaflet_choropleth(polys, c(1, 2, 3, 4), title = "Leaflet test")
stopifnot(inherits(m_ch, "leaflet_map"), grepl("<html", m_ch$html, fixed = TRUE))
# RFC 7946 rings are closed in the emitted GeoJSON.
stopifnot(grepl("[[0,0],[1,0],[1,1],[0,1],[0,0]]", m_ch$html, fixed = TRUE))
m_graph = leaflet_spatial_graph(cents, W, polygons = polys,
                               hull_coords = au$hull_coords, pts = cents)
stopifnot(inherits(m_graph, "leaflet_map"))
m_hsi = leaflet_hsi_map(c(0.3, 0.8, 0.5, 0.9), au)
stopifnot(inherits(m_hsi, "leaflet_map"))
m_diff = leaflet_diffusion_map(c(0.5, 1.2, 0.8, 1.5), au)
stopifnot(inherits(m_diff, "leaflet_map"))
m_res = leaflet_residence_time_map(Gamma, au)
stopifnot(inherits(m_res, "leaflet_map"))
m_adv = leaflet_advection_arrows(au, hsi = c(0.3, 0.8, 0.5, 0.9))
stopifnot(inherits(m_adv, "leaflet_map"))
m_adv0 = leaflet_advection_arrows(au, hsi = rep(0.5, 4))
stopifnot(inherits(m_adv0, "leaflet_map"), m_adv0$metadata$n_arrows == 0L)
m_st = leaflet_spacetime_map(2020:2022,
  list("2020" = c(1, 2, 3, 4), "2021" = c(2, 3, 4, 5), "2022" = c(3, 4, 5, 6)),
  au)
stopifnot(inherits(m_st, "leaflet_map"))
m_cd = leaflet_current_density_map(au, c(1, 2, 3, 4),
                                  pinch_mask = c(FALSE, TRUE, FALSE, TRUE))
stopifnot(inherits(m_cd, "leaflet_map"))
m_hd = leaflet_hydrodynamic_dashboard(hydro, au)
stopifnot(inherits(m_hd, "leaflet_map"))
m_tr = leaflet_particle_tracks(list(rbind(c(0.1, 0.1), c(0.5, 0.5)),
                                   rbind(c(1.1, 1.1), c(1.5, 1.5))),
                              times = list(c(0, 1), c(0, 2)), is_geo = TRUE)
stopifnot(inherits(m_tr, "leaflet_map"))
m_tr2 = leaflet_particle_tracks(rbind(c(0.1, 0.1), c(0.5, 0.5)),
                               times = list(c(0, 1)))
stopifnot(inherits(m_tr2, "leaflet_map"))

tmp_html = tempfile(fileext = ".html")
out = save_html(m_ch, tmp_html)
stopifnot(file.exists(out), file.info(out)$size > 0)
unlink(out)

## CRS round trip
utm = lonlat_to_utm(-63.5, 44.2, zone = 20)
ll = utm_to_lonlat(utm$x, utm$y, zone = 20)
stopifnot(abs(ll$lon - (-63.5)) < 1e-6, abs(ll$lat - 44.2) < 1e-6)
# Defaults are kilometres and zone 20, as in Julia.
utm_def = lonlat_to_utm(-63.5, 44.2)
ll_def = utm_to_lonlat(utm_def$x, utm_def$y)
stopifnot(abs(utm_def$x - utm$x) < 1e-8, abs(ll_def$lat - 44.2) < 1e-6)
tf = build_coordinate_transformer(crs = "EPSG:32620")
pt = transform_point(tf, c(500000, 4900000))
stopifnot(length(pt) == 2L, is.finite(pt[1]), is.finite(pt[2]))
err = tryCatch({
  build_coordinate_transformer()
  FALSE
}, error = function(e) TRUE)
stopifnot(err)
err = tryCatch({
  build_coordinate_transformer(crs = "EPSG:32620", is_geo = TRUE)
  FALSE
}, error = function(e) TRUE)
stopifnot(err)
stopifnot(is_wgs84_wkt("EPSG:4326"), !is_wgs84_wkt("EPSG:32620"))
proj_wkt = paste0('PROJCS["WGS 84 / UTM zone 20N",GEOGCS["WGS 84",',
                  'DATUM["WGS_1984",SPHEROID["WGS 84",6378137,298.257223563]],',
                  'PRIMEM["Greenwich",0],UNIT["degree",0.0174532925199433]],',
                  'PROJECTION["Transverse_Mercator"],UNIT["metre",1]]')
stopifnot(!is_wgs84_wkt(proj_wkt))
stopifnot(extract_wkt(au) == "EPSG:4326")
tf_geo = build_coordinate_transformer(crs = "EPSG:4326")
tp = transform_polygon(tf_geo, polys[[1]])
stopifnot(nrow(tp) == 4L)

## Saving semantics
outdir = tempfile()
dir.create(outdir)
pdf_path = save_plot(p, file.path(outdir, "fig.png"), fmt = "pdf")
stopifnot(basename(pdf_path) == "fig.pdf",
          file.exists(file.path(outdir, "fig.pdf")),
          !file.exists(file.path(outdir, "fig.png.pdf")))
save_plot(p, file.path(outdir, "fig"), fmt = "eps")
stopifnot(file.exists(file.path(outdir, "fig.eps")))
nested = save_plots(list(group = list(a = p_ci, b = m_ch)), outdir,
                   prefix = "pre")
stopifnot(any(grepl("^pre_group_a", basename(nested))),
          any(grepl("^pre_group_b", basename(nested))),
          all(file.exists(nested)))
unlink(outdir, recursive = TRUE)

## Batch saving
outdir = tempfile()
written = save_plots(list(ch = m_ch, ts = p_ci), outdir)
stopifnot(length(written) == 2L, all(file.exists(written)))
unlink(outdir, recursive = TRUE)

dev.off()
cat("TethysPlots R port smoke test passed\n")
