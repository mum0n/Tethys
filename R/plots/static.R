# static.R
# Static plotting backend built on base R graphics.
#
# Every plotting function draws immediately on the active device and returns a
# `tethys_plot` object whose `draw` function can reproduce the figure on a new
# device. save_plot() uses that function to write PNG, PDF, SVG, EPS, PS, or
# JPEG files.

# ------------------------------------------------------------------
# Plot objects and themes
# ------------------------------------------------------------------

.new_tethys_plot = function(draw, data, title = "", width = 900, height = 600) {
  structure(list(draw = draw, data = data, title = title,
                 width = width, height = height),
            class = "tethys_plot")
}

#' Print a tethys plot object by redrawing it.
#' @export
print.tethys_plot = function(x, ...) {
  x$draw()
  invisible(x)
}

#' Standard plotting attributes.
#'
#' @param fontsize Base font size.
#' @param titlefontsize Title font size.
#' @param font Font family name (recorded; base R device support varies).
#' @param size Figure size in pixels.
#' @return Named list of attributes.
#' @export
create_theme = function(fontsize = 10, titlefontsize = 12, font = "DejaVu Sans",
                        size = c(900, 600)) {
  list(
    legendfontsize = fontsize,
    guidefontsize = fontsize,
    tickfontsize = max(8, fontsize - 1),
    titlefontsize = titlefontsize,
    fontfamily = font,
    size = as.integer(size)
  )
}

.theme = function(theme_kwargs) {
  base = create_theme()
  if (length(theme_kwargs) == 0) return(base)
  for (nm in names(theme_kwargs)) base[[nm]] = theme_kwargs[[nm]]
  base
}

# ------------------------------------------------------------------
# Drawing helpers
# ------------------------------------------------------------------

.draw_polygons = function(polygons, fills = NULL, border = "black",
                          lwd = 0.4, xlim = NULL, ylim = NULL,
                          title = "", xlab = "", ylab = "", asp = 1,
                          cex.main = 1.0) {
  polygons = .as_polygon_list(polygons)
  if (!is.null(fills) && length(fills) != length(polygons)) {
    stop(sprintf("length(fills) (%d) must equal length(polygons) (%d)",
                 length(fills), length(polygons)))
  }
  all_xy = lapply(polygons, function(p) poly_xy(p))
  xs_all = unlist(lapply(all_xy, `[[`, "x"))
  ys_all = unlist(lapply(all_xy, `[[`, "y"))
  if (length(xs_all) == 0 || length(ys_all) == 0) {
    stop("no polygon coordinates to draw")
  }
  if (is.null(xlim)) xlim = range(xs_all, finite = TRUE)
  if (is.null(ylim)) ylim = range(ys_all, finite = TRUE)
  if (!all(is.finite(c(xlim, ylim)))) {
    stop("polygon coordinates do not define a finite plotting window")
  }
  graphics::plot(NA, xlim = xlim, ylim = ylim, xlab = xlab, ylab = ylab,
                 main = title, asp = asp, cex.main = cex.main)
  for (i in seq_along(polygons)) {
    xy = all_xy[[i]]
    if (length(xy$x) < 3) next
    fill = if (is.null(fills)) NA else fills[i]
    graphics::polygon(xy$x, xy$y, col = fill, border = border, lwd = lwd)
  }
  invisible(list(xlim = xlim, ylim = ylim))
}

.draw_colorbar = function(zlim, cols, label = NULL) {
  # A constant field has a zero-width legend range; expand it for display only.
  if (diff(zlim) <= 0) {
    pad = max(1e-6, abs(zlim[1]) * 0.01)
    zlim = zlim + c(-pad, pad)
  }
  # A one-colour palette still needs a two-stop gradient to draw.
  if (length(cols) < 2) cols = rep(cols[1], 2)
  old = graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old))
  graphics::par(fig = c(0.87, 0.91, 0.15, 0.85), mar = c(0, 0, 0, 0),
                new = TRUE)
  z = seq(zlim[1], zlim[2], length.out = length(cols))
  graphics::image(c(1, 2), z, rbind(z, z), col = cols, axes = FALSE,
                  xlab = "", ylab = "")
  graphics::box()
  graphics::axis(4, cex.axis = 0.65)
  if (!is.null(label)) {
    graphics::mtext(label, side = 3, line = 0.3, cex = 0.7)
  }
  invisible(NULL)
}

.resolve_limits = function(values, clims = NULL, vmin = NULL, vmax = NULL,
                           center_zero = FALSE) {
  vals = as.numeric(values)
  valid = vals[is.finite(vals)]
  if (!is.null(clims)) {
    if (!is.numeric(clims) || length(clims) != 2 || any(!is.finite(clims))) {
      stop("clims must be a finite numeric vector of length 2")
    }
    vmin = clims[1]; vmax = clims[2]
  }
  if (length(valid) == 0) {
    stop("could not determine colour limits: no finite values")
  }
  if (is.null(vmin)) vmin = if (length(valid) > 1) stats::quantile(valid, 0.02) else min(valid)
  if (is.null(vmax)) vmax = if (length(valid) > 1) stats::quantile(valid, 0.98) else max(valid)
  if (!is.finite(vmin) || !is.finite(vmax)) {
    stop("could not determine finite colour limits from the data")
  }
  if (center_zero) {
    lim = max(abs(vmin), abs(vmax))
    vmin = -lim; vmax = lim
  }
  if (vmin > vmax) stop(sprintf("invalid colour limits: vmin (%g) > vmax (%g)",
                               vmin, vmax))
  c(vmin, vmax)
}

.field_colours = function(values, cols, clims) {
  vapply(values, function(v) map_color_from_range(cols, v, clims[1], clims[2]),
         character(1))
}

# ------------------------------------------------------------------
# Choropleth
# ------------------------------------------------------------------

#' Choropleth of a polygon geometry.
#'
#' @param polygons List of polygon vertex sequences.
#' @param values Scalar vector aligned with `polygons`.
#' @param mode `"plots"` for a static figure or `"leaflet"` for HTML.
#' @param cmap Palette name or colour vector.
#' @param vmin,vmax Value limits.
#' @param clims Explicit `(vmin, vmax)`.
#' @param center_zero Centre the palette on zero; switches viridis to RdBu.
#' @param show_colorbar Draw a colour legend.
#' @param title Plot title.
#' @param border_color Polygon border colour.
#' @param border_alpha Border alpha (ignored by base R graphics).
#' @param lw Border line width.
#' @param closed Close polygon rings before drawing.
#' @param theme_kwargs Theme overrides.
#' @param colorbar_label Colour legend label.
#' @param ... Passed to the backend.
#' @return A `tethys_plot` or `leaflet_map`.
#' @export
choropleth = function(polygons, values, mode = "plots", cmap = "viridis",
                      vmin = NULL, vmax = NULL, clims = NULL,
                      center_zero = FALSE, show_colorbar = TRUE, title = "",
                      border_color = "black", border_alpha = 0.6, lw = 0.4,
                      closed = TRUE, theme_kwargs = list(),
                      colorbar_label = NULL, ...) {
  polygons = .as_polygon_list(polygons)
  if (mode %in% c("leaflet", "html")) {
    return(leaflet_choropleth(polygons, values, cmap = cmap, vmin = vmin,
                              vmax = vmax, clims = clims,
                              center_zero = center_zero, title = title,
                              colorbar_label = if (is.null(colorbar_label)) "Value" else colorbar_label,
                              ...))
  }
  n = length(polygons)
  if (length(values) != n) {
    stop(sprintf("length(values) (%d) must equal length(polygons) (%d)",
                 length(values), n))
  }
  if (!is.numeric(values)) stop("values must be numeric")
  vals = as.numeric(values)
  if (closed) {
    polygons = lapply(polygons, function(p) {
      xy = poly_xy(p)
      if (length(xy$x) > 0 && (xy$x[1] != xy$x[length(xy$x)] ||
                              xy$y[1] != xy$y[length(xy$y)])) {
        xy$x = c(xy$x, xy$x[1]); xy$y = c(xy$y, xy$y[1])
      }
      cbind(xy$x, xy$y)
    })
  }
  scheme_name = if (center_zero && identical(cmap, "viridis")) "RdBu" else cmap
  cols = get_cscheme(scheme_name)
  if (all(!is.finite(vals))) {
    lims = c(0, 1)
    fills = rep("#64748b", n)
  } else {
    lims = .resolve_limits(vals, clims, vmin, vmax, center_zero)
    fills = .field_colours(vals, cols, lims)
  }
  theme = .theme(theme_kwargs)
  draw = function() {
    graphics::par(mar = c(4, 4, 3, 5))
    .draw_polygons(polygons, fills, border = border_color, lwd = lw,
                   title = title, xlab = "Coordinate X", ylab = "Coordinate Y")
    if (show_colorbar) .draw_colorbar(lims, cols, colorbar_label)
  }
  draw()
  .new_tethys_plot(draw, list(polygons = polygons, values = vals, clims = lims),
                   title = title, width = theme$size[1], height = theme$size[2])
}

# ------------------------------------------------------------------
# Continuous surface
# ------------------------------------------------------------------

#' Continuous spatial surface reconstructed from scattered observations.
#'
#' The surface is clamped to the colour limits for display only, as in the
#' Julia heatmap; the stored surface is unchanged. Vector palettes and
#' `length_scale` are honoured.
#' @export
plot_spatial_surface = function(coords, values, grid_res = 150,
                                ext_factor = 0.05, length_scale = NULL,
                                cmap = "viridis",
                                show_points = TRUE, show_contours = FALSE,
                                title = "Continuous Spatial Random Field",
                                colorbar_title = NULL, polygons = NULL,
                                point_color = "white", point_size = 2.5,
                                point_alpha = 0.6, clims = NULL,
                                theme_kwargs = list(), ...) {
  m = .as_coord_matrix(coords)
  recon = reconstruct_spatial_surface(m, values, grid_res = grid_res,
                                      ext_factor = ext_factor,
                                      length_scale = length_scale)
  Z = recon$surface
  lims = if (!is.null(clims)) {
    if (!is.numeric(clims) || length(clims) != 2 || any(!is.finite(clims))) {
      stop("clims must be a finite numeric vector of length 2")
    }
    as.numeric(clims)
  } else {
    .finite_range(Z, "surface values")
  }
  cols = get_cscheme(cmap)
  if (lims[1] > lims[2]) {
    stop(sprintf("invalid colour limits: vmin (%g) > vmax (%g)", lims[1], lims[2]))
  }
  zlim = if (diff(lims) <= 0) {
    pad = max(1e-6, abs(lims[1]) * 0.01)
    lims + c(-pad, pad)
  } else {
    lims
  }
  Z_display = Z
  finite = is.finite(Z)
  Z_display[!finite] = NA_real_
  Z_display[finite] = pmin(pmax(Z[finite], zlim[1]), zlim[2])
  poly_list = if (is.null(polygons)) NULL else if (is.list(polygons)) polygons else list(polygons)
  draw = function() {
    graphics::par(mar = c(4, 4, 3, 5))
    graphics::image(recon$grid_x, recon$grid_y, Z_display, col = cols,
                    zlim = zlim, xlab = "Coordinate X", ylab = "Coordinate Y",
                    main = title, useRaster = TRUE)
    if (show_contours) {
      graphics::contour(recon$grid_x, recon$grid_y, Z_display, add = TRUE,
                        col = "black", lwd = 0.6, drawlabels = FALSE)
    }
    if (!is.null(poly_list)) {
      for (p in poly_list) {
        xy = poly_xy(p)
        if (length(xy$x) > 0) graphics::lines(xy$x, xy$y, col = "black", lwd = 0.8)
      }
    }
    if (show_points && nrow(m) > 0) {
      graphics::points(m[, 1], m[, 2], pch = 21, cex = point_size / 2.5,
                       bg = grDevices::adjustcolor(point_color, point_alpha),
                       col = "black", lwd = 0.4)
    }
    .draw_colorbar(lims, cols, colorbar_title)
  }
  draw()
  .new_tethys_plot(draw, list(coords = m, values = values, surface = recon),
                   title = title)
}

# ------------------------------------------------------------------
# Spatial graph and partition
# ------------------------------------------------------------------

#' Spatial partitioning graph.
#' @export
spatial_graph_plot = function(centroids = NULL, g = NULL, polygons = NULL,
                              hull_coords = NULL, pts = NULL, node_size = 3,
                              node_color = "black", edge_color = "red",
                              edge_alpha = 0.6, title = "Spatial Partitioning",
                              theme_kwargs = list(), mode = "plots", ...) {
  if (!is.null(polygons)) polygons = .as_polygon_list(polygons)
  if (mode %in% c("leaflet", "html")) {
    return(leaflet_spatial_graph(centroids, g, polygons = polygons,
                                 hull_coords = hull_coords, pts = pts,
                                 title = title, ...))
  }
  cm = .as_coord_matrix(centroids)
  if (nrow(cm) == 0 && is.null(polygons)) {
    stop("centroids are required when polygons are not supplied")
  }
  edge_info = extract_graph_edges_and_degrees(g, nrow(cm))
  draw = function() {
    graphics::par(mar = c(4, 4, 3, 2))
    if (!is.null(polygons)) {
      .draw_polygons(polygons,
                     fills = rep(grDevices::adjustcolor("white", 0.1),
                                 length(polygons)),
                     border = "black", lwd = 0.5, title = title,
                     xlab = "Coordinate X", ylab = "Coordinate Y")
    } else {
      graphics::plot(cm[, 1], cm[, 2], type = "n", main = title,
                     xlab = "Coordinate X", ylab = "Coordinate Y", asp = 1)
    }
    e = edge_info$edges
    if (nrow(e) > 0) {
      for (i in seq_len(nrow(e))) {
        u = e[i, 1]; v = e[i, 2]
        if (u <= nrow(cm) && v <= nrow(cm)) {
          graphics::segments(cm[u, 1], cm[u, 2], cm[v, 1], cm[v, 2],
                             col = grDevices::adjustcolor(edge_color, edge_alpha),
                             lwd = 1.5)
        }
      }
    }
    if (!is.null(pts)) {
      pm = .as_coord_matrix(pts)
      graphics::points(pm[, 1], pm[, 2], pch = 16, cex = 0.3,
                       col = grDevices::adjustcolor("gray", 0.3))
    }
    graphics::points(cm[, 1], cm[, 2], pch = 21, cex = node_size / 2,
                     bg = node_color, col = "white")
    if (!is.null(hull_coords)) {
      xy = poly_xy(hull_coords)
      if (length(xy$x) > 2) {
        graphics::lines(c(xy$x, xy$x[1]), c(xy$y, xy$y[1]), lty = 2, lwd = 2)
      }
    }
  }
  draw()
  .new_tethys_plot(draw, list(centroids = cm, edges = edge_info$edges),
                   title = title)
}

#' Canonical partition view.
#' @export
plot_partition = function(au, title = "Spatial Partitioning", mode = "plots",
                          ...) {
  polys = extract_polygons(au)
  cents = extract_centroids(au)
  g = if (is.list(au)) au$graph else NULL
  hull = if (is.list(au)) au$hull_coords else NULL
  spatial_graph_plot(centroids = cents, g = g, polygons = polys,
                     hull_coords = hull, title = title, mode = mode, ...)
}

# ------------------------------------------------------------------
# Kernel density
# ------------------------------------------------------------------

#' Two-dimensional Gaussian kernel density heatmap.
#' @export
plot_kde_simple = function(s_coord_tuple, grid_res = 150,
                           title = "Spatial Intensity (KDE)") {
  m = .as_coord_matrix(s_coord_tuple)
  xs = m[, 1]; ys = m[, 2]
  if (length(xs) == 0) stop("KDE requires at least one coordinate")
  if (any(!is.finite(xs)) || any(!is.finite(ys))) {
    stop("KDE coordinates must be finite")
  }
  n = length(xs)
  dx = max(diff(range(xs)), 1e-6); dy = max(diff(range(ys)), 1e-6)
  hx = if (n > 1) max(1.06 * stats::sd(xs) * n^(-0.2), 0.05 * dx) else 0.05 * dx
  hy = if (n > 1) max(1.06 * stats::sd(ys) * n^(-0.2), 0.05 * dy) else 0.05 * dy
  gx = seq(min(xs) - 0.1 * dx, max(xs) + 0.1 * dx, length.out = grid_res)
  gy = seq(min(ys) - 0.1 * dy, max(ys) + 0.1 * dy, length.out = grid_res)
  dens = matrix(0, length(gx), length(gy))
  for (j in seq_along(gy)) {
    for (i in seq_along(gx)) {
      dens[i, j] = sum(exp(-(gx[i] - xs)^2 / (2 * hx^2) -
                             (gy[j] - ys)^2 / (2 * hy^2))) /
        (2 * pi * hx * hy * n)
    }
  }
  cols = get_cscheme("viridis")
  draw = function() {
    graphics::par(mar = c(4, 4, 3, 5))
    graphics::image(gx, gy, dens, col = cols, main = title,
                    xlab = "X", ylab = "Y", useRaster = TRUE)
    graphics::points(xs, ys, pch = 21, bg = grDevices::adjustcolor("white", 0.5),
                     col = "gray30", cex = 0.5)
    .draw_colorbar(range(dens), cols, "Density")
  }
  draw()
  .new_tethys_plot(draw, list(x = gx, y = gy, density = dens), title = title)
}

# ------------------------------------------------------------------
# Paths and occupancy
# ------------------------------------------------------------------

#' Overlay trajectory paths on an existing plot.
#'
#' Accepts either a matrix (or list of numeric vectors) of unit indices, which
#' requires `au` or `centroids`, or a list of coordinate trajectories (each a
#' matrix, data frame, or list of `(x, y)` pairs; non-finite vertices are
#' omitted). Polygons in `au` or `polygons` are drawn as a light backdrop, and
#' `labels` are shown in a legend. Invalid unit indices raise an error instead
#' of being dropped.
#' @export
render_paths = function(p, paths, au = NULL, centroids = NULL, polygons = NULL,
                        labels = NULL, color = "black", lw = 1.0,
                        markersize = 2.0) {
  if (!inherits(p, "tethys_plot")) stop("p must be a tethys_plot")
  poly_list = if (!is.null(au)) extract_polygons(au) else polygons
  if (!is.null(poly_list)) poly_list = .as_polygon_list(poly_list)
  cent_list = if (!is.null(au)) extract_centroids(au) else centroids
  is_index = is.matrix(paths) ||
    (is.list(paths) && length(paths) > 0 && !is.data.frame(paths) &&
       all(vapply(paths, function(pp) is.numeric(pp) && is.null(dim(pp)),
                  logical(1))))
  if (is_index) {
    cm = .as_coord_matrix(cent_list)
    if (nrow(cm) == 0) {
      stop("unit-index paths require au or centroids")
    }
    index_paths = if (is.matrix(paths)) {
      lapply(seq_len(nrow(paths)), function(i) paths[i, ])
    } else {
      paths
    }
    traj_list = lapply(index_paths, function(idx) {
      if (any(!is.finite(idx)) || any(idx != round(idx)) ||
          any(idx < 1 | idx > nrow(cm))) {
        stop(sprintf("unit-index paths must contain integers in 1:%d", nrow(cm)))
      }
      cm[as.integer(idx), , drop = FALSE]
    })
  } else {
    if (!is.list(paths) || length(paths) == 0) {
      stop("paths must be a matrix of unit indices or a list of coordinate ",
           "trajectories")
    }
    traj_list = lapply(paths, function(pp) {
      m = .as_coord_matrix(pp)
      if (nrow(m) == 0) return(m)
      m[is.finite(m[, 1]) & is.finite(m[, 2]), , drop = FALSE]
    })
  }
  lab_list = if (is.null(labels)) {
    rep(NA_character_, length(traj_list))
  } else {
    c(as.character(labels), rep(NA_character_, length(traj_list)))[
      seq_along(traj_list)]
  }
  p$data$paths = traj_list
  p$data$path_color = color
  p$data$path_lw = lw
  old_draw = p$draw
  p$draw = function() {
    old_draw()
    if (!is.null(poly_list)) {
      for (poly in poly_list) {
        xy = poly_xy(poly)
        if (length(xy$x) > 2) {
          graphics::polygon(xy$x, xy$y, col = grDevices::adjustcolor("gray", 0.03),
                            border = "gray", lwd = 0.3)
        }
      }
    }
    for (k in seq_along(traj_list)) {
      m = traj_list[[k]]
      if (nrow(m) < 2) next
      graphics::lines(m[, 1], m[, 2], col = color, lwd = lw)
      graphics::points(m[, 1], m[, 2], pch = 16, cex = markersize / 3,
                       col = color)
    }
    shown = !is.na(lab_list)
    if (any(shown)) {
      graphics::legend("topright", legend = lab_list[shown], col = color,
                       lty = 1, lwd = lw, bty = "n", cex = 0.8)
    }
  }
  p$draw()
  p
}

#' Draw occupancy of one spatial unit.
#'
#' @param id Integer unit index in `1:length(polygons)`; fractional, missing,
#'   or out-of-range values raise an error.
#' @export
map_point_occupancy = function(polygons, centroids, id, step = 1,
                               highlight_color = "red", title = "") {
  if (!is.numeric(id) || length(id) != 1 || is.na(id) || !is.finite(id) ||
      id != trunc(id)) {
    stop(sprintf("id must be a single finite integer, got %s",
                 paste(format(id), collapse = ", ")))
  }
  id = as.integer(id)
  if (!(id >= 1 && id <= length(polygons))) {
    stop(sprintf("id %d is outside the polygon range", id))
  }
  fills = rep(grDevices::adjustcolor("white", 0.6), length(polygons))
  fills[id] = grDevices::adjustcolor(highlight_color, 0.5)
  ttl = if (nzchar(title)) title else sprintf("Occupancy (Unit %d, Step %d)", id, step)
  draw = function() {
    graphics::par(mar = c(4, 4, 3, 2))
    .draw_polygons(polygons, fills, border = "gray30", lwd = 0.4, title = ttl,
                   xlab = "Coordinate X", ylab = "Coordinate Y")
    if (!is.null(centroids)) {
      cm = .as_coord_matrix(centroids)
      graphics::points(cm[, 1], cm[, 2], pch = 16, cex = 0.5)
    }
  }
  draw()
  .new_tethys_plot(draw, list(id = id, step = step), title = ttl)
}

#' Draw occupancy of one marked individual from a tract matrix.
#' @export
map_individual_occupancy = function(tracts, id, step, au_context) {
  polys = extract_polygons(au_context)
  cents = extract_centroids(au_context)
  unit_idx = tracts[id, step]
  map_point_occupancy(polys, cents, unit_idx, step,
                      title = sprintf("Occupancy of Mark %d at Step %d", id, step))
}

# ------------------------------------------------------------------
# Specialized fields
# ------------------------------------------------------------------

#' Hexagonal (or general polygonal) scalar field.
#' @export
plot_hexagonal_field = function(values, au, mode = "plots", cmap = "viridis",
                                title = "Hexagonal Spatial Field",
                                colorbar_label = NULL, clims = NULL,
                                center_zero = FALSE, show_colorbar = TRUE,
                                ...) {
  polys = extract_polygons(au)
  if (length(polys) != length(values)) {
    stop(sprintf("Dimension mismatch: length(values) (%d) != length(polygons) (%d)",
                 length(values), length(polys)))
  }
  choropleth(polys, values, mode = mode, cmap = cmap, title = title,
             clims = clims, center_zero = center_zero,
             colorbar_label = colorbar_label, show_colorbar = show_colorbar,
             ...)
}

#' Habitat suitability choropleth.
#' @export
plot_hsi_choropleth = function(hsi, au, mode = "plots",
                               title = "Habitat Suitability Index (HSI)",
                               cmap = "viridis", show_centroids = FALSE,
                               show_hull = TRUE, show_colorbar = TRUE,
                               border_color = "gray", lw = 0.4, ...) {
  if (mode %in% c("leaflet", "html")) {
    return(leaflet_hsi_map(hsi, au, title = title, cmap = cmap,
                           show_centroids = show_centroids,
                           show_hull = show_hull, ...))
  }
  polys = extract_polygons(au)
  if (!is.numeric(hsi)) stop("hsi must be a numeric vector")
  if (length(hsi) != length(polys)) {
    stop(sprintf("length(hsi) (%d) must equal length(polygons) (%d)",
                 length(hsi), length(polys)))
  }
  cols = get_cscheme(cmap)
  if (all(!is.finite(hsi))) {
    lims = c(0, 1)
    fills = rep("#64748b", length(hsi))
  } else {
    lims = .resolve_limits(hsi)
    fills = .field_colours(hsi, cols, lims)
  }
  draw = function() {
    graphics::par(mar = c(4, 4, 3, 5))
    .draw_polygons(polys, fills, border = border_color, lwd = lw, title = title,
                   xlab = "Coordinate X", ylab = "Coordinate Y")
    if (show_centroids) {
      cm = .as_coord_matrix(extract_centroids(au))
      graphics::points(cm[, 1], cm[, 2], pch = 21, bg = "black", col = "white",
                       cex = 0.6)
    }
    if (show_hull && !is.null(au$hull_coords)) {
      xy = poly_xy(au$hull_coords)
      if (length(xy$x) > 2) {
        graphics::lines(c(xy$x, xy$x[1]), c(xy$y, xy$y[1]), lty = 2, lwd = 1.5)
      }
    }
    if (show_colorbar) .draw_colorbar(lims, cols, "HSI")
  }
  draw()
  .new_tethys_plot(draw, list(values = hsi, clims = lims), title = title)
}

#' Spatial diffusion field.
#' @export
plot_diffusion_map = function(diffusion, au, mode = "plots",
                              title = "Spatial Diffusion / Dispersal Field",
                              cmap = "plasma", show_colorbar = TRUE,
                              border_color = "gray", lw = 0.4, ...) {
  polys = extract_polygons(au)
  s = length(polys)
  diff_vec = if (length(diffusion) == 1) rep(as.numeric(diffusion), s) else as.numeric(diffusion)
  if (length(diff_vec) != s) stop("diffusion must be scalar or have one value per unit")
  if (mode %in% c("leaflet", "html")) {
    return(leaflet_diffusion_map(diffusion, au, title = title, cmap = cmap, ...))
  }
  choropleth(polys, diff_vec, cmap = cmap, title = title,
             show_colorbar = show_colorbar, border_color = border_color,
             lw = lw, colorbar_label = "Diffusion (D)", ...)
}

#' Stationary residence distribution of a Markov kernel.
#' @export
plot_residence_time_map = function(Gamma, au, mode = "plots",
                                   title = "Stationary Residence Distribution (pi)",
                                   cmap = "inferno", show_colorbar = TRUE, ...) {
  Gamma = as.matrix(Gamma)
  if (nrow(Gamma) != ncol(Gamma)) stop("Gamma must be square")
  s = nrow(Gamma)
  pi_vec = .stationary_distribution(Gamma)
  polys = extract_polygons(au)
  if (length(polys) != s) stop("Gamma dimension must match the number of units")
  if (mode %in% c("leaflet", "html")) {
    return(leaflet_residence_time_map(Gamma, au, title = title, cmap = cmap, ...))
  }
  choropleth(polys, pi_vec, cmap = cmap, title = title,
             show_colorbar = show_colorbar, colorbar_label = "Stationary pi", ...)
}

#' Advective drift field.
#' @export
plot_advection_arrows = function(au, mode = "plots", hsi = NULL, velocity = 1,
                                 Gamma = NULL, relationship = "exponential",
                                 arrow_scale = 1, arrow_color = "white",
                                 background = "hsi", cmap = "viridis",
                                 title = "Advection Drift & Velocity Field",
                                 min_speed_quantile = 0.05, ...) {
  if (length(min_speed_quantile) != 1 || !is.numeric(min_speed_quantile) ||
      is.na(min_speed_quantile) ||
      min_speed_quantile < 0 || min_speed_quantile > 1) {
    stop("min_speed_quantile must reside within [0, 1]")
  }
  cents = .as_coord_matrix(extract_centroids(au))
  s = nrow(cents)
  vx = numeric(s); vy = numeric(s)
  W = if (is.list(au)) au$W else NULL
  if (!is.null(hsi) && !is.null(W)) {
    if (!is.numeric(hsi)) stop("hsi must be numeric")
    if (length(hsi) != s) {
      stop(sprintf("length(hsi) (%d) must equal the number of units (%d)",
                   length(hsi), s))
    }
    W = as.matrix(W)
    if (!all(dim(W) == c(s, s))) stop("W must be an S x S matrix")
    for (i in seq_len(s)) {
      for (j in seq_len(s)) {
        if (i == j || W[i, j] == 0) next
        dh = hsi[j] - hsi[i]
        if (dh > 0) {
          dx = cents[j, 1] - cents[i, 1]
          dy = cents[j, 2] - cents[i, 2]
          dist = sqrt(dx^2 + dy^2) + 1e-9
          weight = if (relationship == "exponential") W[i, j] * exp(dh)
                   else if (relationship == "logistic") W[i, j] / (1 + exp(-4 * dh))
                   else W[i, j] * dh
          vx[i] = vx[i] + weight * dx / dist
          vy[i] = vy[i] + weight * dy / dist
        }
      }
    }
    vx = vx * velocity; vy = vy * velocity
  } else if (!is.null(Gamma)) {
    Gamma = as.matrix(Gamma)
    if (!all(dim(Gamma) == c(s, s))) stop("Gamma must be an S x S matrix")
    for (i in seq_len(s)) {
      for (j in seq_len(s)) {
        if (i == j) next
        vx[i] = vx[i] + Gamma[i, j] * (cents[j, 1] - cents[i, 1])
        vy[i] = vy[i] + Gamma[i, j] * (cents[j, 2] - cents[i, 2])
      }
    }
  }
  if (mode %in% c("leaflet", "html")) {
    return(leaflet_advection_arrows(au, hsi = hsi, velocity = velocity,
                                    Gamma = Gamma, relationship = relationship,
                                    arrow_scale = arrow_scale,
                                    arrow_color = arrow_color,
                                    background = background, cmap = cmap,
                                    title = title,
                                    min_speed_quantile = min_speed_quantile, ...))
  }
  speeds = sqrt(vx^2 + vy^2)
  max_sp = max(speeds, na.rm = TRUE)
  if (!is.finite(max_sp)) max_sp = 0
  if (max_sp > 1e-12 && s > 1) {
    dists = vapply(seq_len(min(s, 20)), function(i) {
      min(sqrt((cents[-i, 1] - cents[i, 1])^2 + (cents[-i, 2] - cents[i, 2])^2))
    }, numeric(1))
    avg_spacing = mean(dists)
    if (!is.finite(avg_spacing) || avg_spacing <= 0) avg_spacing = 1
    scale_fac = (avg_spacing * 0.75 * arrow_scale) / max_sp
    cutoff = stats::quantile(speeds, min(min_speed_quantile, 0.5), na.rm = TRUE)
  } else {
    scale_fac = 0; cutoff = Inf
  }
  base_draw = if (background == "hsi" && !is.null(hsi)) {
    p = plot_hsi_choropleth(hsi, au, title = title, cmap = cmap,
                           border_color = "gray40", lw = 0.3,
                           show_centroids = FALSE)
    p$draw
  } else if (background == "polygons") {
    function() {
      bp = extract_polygons(au)
      .draw_polygons(bp, fills = rep("white", length(bp)), border = "gray60",
                     lwd = 0.4, title = title, xlab = "Coordinate X",
                     ylab = "Coordinate Y")
    }
  } else {
    function() {
      graphics::plot(cents[, 1], cents[, 2], type = "n", asp = 1,
                     main = title, xlab = "Coordinate X", ylab = "Coordinate Y")
    }
  }
  draw = function() {
    base_draw()
    if (scale_fac > 0) {
      keep = is.finite(speeds) & speeds >= cutoff
      graphics::arrows(cents[keep, 1], cents[keep, 2],
                       cents[keep, 1] + vx[keep] * scale_fac,
                       cents[keep, 2] + vy[keep] * scale_fac,
                       col = arrow_color, length = 0.08, lwd = 1.5)
      graphics::points(cents[keep, 1], cents[keep, 2], pch = 16, cex = 0.4,
                       col = arrow_color)
    }
  }
  draw()
  .new_tethys_plot(draw, list(vx = vx, vy = vy), title = title)
}

# ------------------------------------------------------------------
# Hydrodynamic diagnostics
# ------------------------------------------------------------------

.hydro_matrix = function(hydro_data, name, depth_level, n_units) {
  if (is.null(hydro_data[[name]])) stop(sprintf("hydro_data is missing '%s'", name))
  mat = as.matrix(hydro_data[[name]])
  if (nrow(mat) != n_units) stop(sprintf("'%s' must have one row per unit", name))
  if (ncol(mat) < depth_level) stop(sprintf("depth_level %d exceeds '%s' columns", depth_level, name))
  mat[, depth_level]
}

#' Hydrographic stratification diagnostics.
#' @export
plot_hydrodynamic_stratification = function(hydro_data, au, depth_level = 1,
                                            mode = "plots",
                                            title = "Ocean Stratification Diagnostics",
                                            ...) {
  if (mode %in% c("leaflet", "html")) {
    return(leaflet_hydrodynamic_dashboard(hydro_data, au, title = title, ...))
  }
  polys = extract_polygons(au)
  s = length(polys)
  z = if (!is.null(hydro_data$depth_levels)) as.numeric(hydro_data$depth_levels) else 0
  if (depth_level < 1 || depth_level > length(z)) stop("depth_level is out of bounds")
  n2 = .hydro_matrix(hydro_data, "N2", depth_level, s)
  sal = .hydro_matrix(hydro_data, "salinity", depth_level, s)
  draw = function() {
    old = graphics::par(no.readonly = TRUE)
    on.exit(graphics::par(old))
    graphics::par(mfrow = c(1, 3), mar = c(4, 4, 3, 1))
    n2_lims = .finite_range(n2, "N2 values")
    sal_lims = .finite_range(sal, "salinity values")
    .draw_polygons(polys, .field_colours(n2, get_cscheme("viridis"), n2_lims),
                   border = "gray40", lwd = 0.3,
                   title = sprintf("(A) N2 (z=%g m)", z[depth_level]),
                   xlab = "X", ylab = "Y")
    .draw_polygons(polys, .field_colours(sal, get_cscheme("haline"), sal_lims),
                   border = "gray40", lwd = 0.3,
                   title = sprintf("(B) Salinity (z=%g m)", z[depth_level]),
                   xlab = "X", ylab = "Y")
    graphics::plot(NA, xlim = .finite_range(c(n2, sal), "N2 and salinity values"),
                   ylim = rev(.display_range(z, "depth levels")),
                   ylab = "Depth (m)", xlab = "Value",
                   main = "(C) Mean profile")
    n2_mat = as.matrix(hydro_data$N2)
    sal_mat = as.matrix(hydro_data$salinity)
    if (ncol(n2_mat) == length(z) && length(z) > 1) {
      graphics::lines(colMeans(n2_mat, na.rm = TRUE) * 1e4, z,
                      col = "darkblue", lwd = 2)
      graphics::lines(colMeans(sal_mat, na.rm = TRUE), z,
                      col = "darkgreen", lwd = 2, lty = 2)
      graphics::legend("bottomright", legend = c("N2 x 1e4", "Salinity"),
                       col = c("darkblue", "darkgreen"), lty = c(1, 2), bty = "n",
                       cex = 0.7)
    } else {
      graphics::points(mean(n2, na.rm = TRUE) * 1e4, z[depth_level],
                       col = "darkblue", pch = 16)
      graphics::points(mean(sal, na.rm = TRUE), z[depth_level],
                       col = "darkgreen", pch = 17)
    }
  }
  draw()
  .new_tethys_plot(draw, list(N2 = hydro_data$N2, salinity = hydro_data$salinity),
                   title = title)
}

#' Turbulent eddy diffusivity and viscosity diagnostics.
#' @export
plot_hydrodynamic_diffusion = function(hydro_data, au, depth_level = 1,
                                       mode = "plots",
                                       title = "Turbulent Eddy Diffusivity & Viscosity",
                                       ...) {
  if (mode %in% c("leaflet", "html")) {
    return(leaflet_hydrodynamic_dashboard(hydro_data, au, title = title, ...))
  }
  polys = extract_polygons(au)
  s = length(polys)
  z = if (!is.null(hydro_data$depth_levels)) as.numeric(hydro_data$depth_levels) else 0
  if (depth_level < 1 || depth_level > length(z)) stop("depth_level is out of bounds")
  kv = .hydro_matrix(hydro_data, "kappa_v", depth_level, s)
  nv = .hydro_matrix(hydro_data, "nu_v", depth_level, s)
  draw = function() {
    old = graphics::par(no.readonly = TRUE)
    on.exit(graphics::par(old))
    graphics::par(mfrow = c(1, 3), mar = c(4, 4, 3, 1))
    kv_lims = .finite_range(kv, "kappa_v values")
    nv_lims = .finite_range(nv, "nu_v values")
    .draw_polygons(polys, .field_colours(kv, get_cscheme("plasma"), kv_lims),
                   border = "gray40", lwd = 0.3,
                   title = sprintf("(A) kappa_v (z=%g m)", z[depth_level]),
                   xlab = "X", ylab = "Y")
    .draw_polygons(polys, .field_colours(nv, get_cscheme("cividis"), nv_lims),
                   border = "gray40", lwd = 0.3,
                   title = sprintf("(B) nu_v (z=%g m)", z[depth_level]),
                   xlab = "X", ylab = "Y")
    kv_mat = as.matrix(hydro_data$kappa_v)
    nv_mat = as.matrix(hydro_data$nu_v)
    if (ncol(kv_mat) == length(z) && length(z) > 1) {
      mean_kv = colMeans(kv_mat, na.rm = TRUE)
      mean_nv = colMeans(nv_mat, na.rm = TRUE)
      if (any(!is.finite(mean_kv)) || any(!is.finite(mean_nv))) {
        stop("kappa_v or nu_v has a depth level with no finite values")
      }
      mean_kv = pmax(mean_kv, 1e-8)
      mean_nv = pmax(mean_nv, 1e-8)
      x_range = .display_range(log10(c(mean_kv, mean_nv)),
                               "log10 coefficient values")
      graphics::plot(log10(mean_kv), z, type = "l", col = "purple", lwd = 2,
                     xlim = x_range, ylim = rev(.display_range(z, "depth levels")),
                     xlab = "log10(coefficient)",
                     ylab = "Depth (m)", main = "(C) Profile")
      graphics::lines(log10(mean_nv), z, col = "darkcyan", lwd = 2, lty = 2)
    } else {
      kv_mean = mean(kv, na.rm = TRUE)
      nv_mean = mean(nv, na.rm = TRUE)
      if (!is.finite(kv_mean) || !is.finite(nv_mean)) {
        stop("kappa_v or nu_v has no finite values at the requested depth")
      }
      graphics::plot(log10(max(kv_mean, 1e-8)), z[depth_level],
                     col = "purple", pch = 16,
                     ylim = rev(.display_range(z, "depth levels")),
                     xlab = "log10(coefficient)", ylab = "Depth (m)",
                     main = "(C) Profile")
      graphics::points(log10(max(nv_mean, 1e-8)), z[depth_level],
                       col = "darkcyan", pch = 17)
    }
  }
  draw()
  .new_tethys_plot(draw, list(kappa_v = hydro_data$kappa_v, nu_v = hydro_data$nu_v),
                   title = title)
}

#' Vertical transect section with seafloor masking.
#'
#' Mirrors the Julia `plot_hydrodynamic_section`: negative depth coordinates
#' (elevation convention) are converted to positive depth and sorted, the depth
#' dimension must match the field exactly, stations sharing a transect
#' coordinate are averaged, and cells below the seafloor are masked.
#' @export
plot_hydrodynamic_section = function(hydro_data, au, var = "temperature",
                                     coordinate = "lon", along = NULL,
                                     z_coords = NULL, slice_val = NULL,
                                     tolerance = NULL, cmap = NULL,
                                     title = NULL, ...) {
  cents = .as_coord_matrix(extract_centroids(au))
  if (nrow(cents) == 0) stop("au provides no centroids")
  lons = cents[, 1]; lats = cents[, 2]
  if (any(!is.finite(lons)) || any(!is.finite(lats))) {
    stop("centroids must be finite")
  }
  eff_coord = if (!is.null(along)) {
    if (along %in% c("lon", "longitude")) "lat" else "lon"
  } else {
    coordinate
  }
  is_lon = eff_coord %in% c("lon", "longitude")
  varying_coord = if (is_lon) "lat" else "lon"
  fixed = if (is_lon) lons else lats
  varying = if (is_lon) lats else lons
  along_label = if (is_lon) "Latitude (deg N)" else "Longitude (deg E)"
  target = if (!is.null(slice_val)) as.numeric(slice_val) else stats::median(fixed)
  if (!is.finite(target)) stop("slice_val must be finite")
  tol = if (!is.null(tolerance)) {
    as.numeric(tolerance)
  } else {
    u = sort(unique(fixed))
    spacing = if (length(u) > 1) stats::median(diff(u)) else 0.2
    max(0.04, 1.25 * spacing)
  }
  if (!is.finite(tol) || tol < 0) {
    stop("tolerance must be a finite non-negative number")
  }
  matched = which(abs(fixed - target) <= tol)
  if (length(matched) == 0) matched = which.min(abs(fixed - target))
  matched = matched[order(varying[matched])]
  raw_x = varying[matched]

  if (!(var %in% names(hydro_data))) stop(sprintf("hydro_data is missing '%s'", var))
  field = as.matrix(hydro_data[[var]])
  if (!is.numeric(field)) stop(sprintf("'%s' must be numeric", var))
  z = if (!is.null(z_coords)) as.numeric(z_coords)
       else if (!is.null(hydro_data$depth_levels)) as.numeric(hydro_data$depth_levels)
       else if (!is.null(hydro_data$depths_vec)) as.numeric(hydro_data$depths_vec)
       else seq(0, 500, length.out = ncol(field))
  if (length(z) == 0 || any(!is.finite(z))) {
    stop("depth coordinates must be finite and non-empty")
  }
  if (ncol(field) != length(z)) {
    stop(sprintf("'%s' has %d depth columns but %d depth coordinates were supplied",
                 var, ncol(field), length(z)))
  }
  if (nrow(field) < max(matched)) {
    stop(sprintf("'%s' has %d spatial rows but station index %d was matched",
                 var, nrow(field), max(matched)))
  }

  # Normalize the negative-elevation convention to positive downward depth.
  if (all(z <= 0)) z = abs(z)
  z_perm = order(z)
  z = z[z_perm]

  seafloor_raw = if (!is.null(hydro_data$seafloor)) {
    as.numeric(hydro_data$seafloor)
  } else if (!is.null(hydro_data$depths)) {
    as.numeric(hydro_data$depths)
  } else {
    NULL
  }
  if (!is.null(seafloor_raw)) {
    if (length(seafloor_raw) < max(matched)) {
      stop(sprintf("seafloor has %d values but station index %d was matched",
                   length(seafloor_raw), max(matched)))
    }
    seafloor_raw = seafloor_raw[matched]
    finite_sf = seafloor_raw[is.finite(seafloor_raw)]
    if (length(finite_sf) > 0 && all(finite_sf <= 0)) {
      seafloor_raw = abs(seafloor_raw)
    }
  }

  # Average stations sharing a transect coordinate; base R image() needs
  # strictly increasing x coordinates.
  x_coords = numeric(0)
  groups = list()
  for (pos in seq_along(raw_x)) {
    if (length(x_coords) == 0 ||
        abs(raw_x[pos] - x_coords[length(x_coords)]) > 1e-9) {
      x_coords = c(x_coords, raw_x[pos])
      groups[[length(groups) + 1L]] = pos
    } else {
      groups[[length(groups)]] = c(groups[[length(groups)]], pos)
    }
  }
  n_stn = length(x_coords)
  n_z = length(z)
  sec = matrix(NaN, n_stn, n_z)
  sf_vals = if (is.null(seafloor_raw)) NULL else rep(NaN, n_stn)
  for (si in seq_len(n_stn)) {
    grp = groups[[si]]
    if (!is.null(sf_vals)) {
      sf_fin = seafloor_raw[grp][is.finite(seafloor_raw[grp])]
      if (length(sf_fin) > 0) sf_vals[si] = mean(sf_fin)
    }
    for (zi in seq_len(n_z)) {
      # Mask sub-seafloor cells so bedrock is excluded from the water column.
      if (!is.null(sf_vals) && is.finite(sf_vals[si]) && z[zi] > sf_vals[si]) {
        next
      }
      vals = field[matched[grp], z_perm[zi]]
      vals = vals[is.finite(vals)]
      if (length(vals) > 0) sec[si, zi] = mean(vals)
    }
  }
  if (n_stn < 2) {
    stop("the transect selects fewer than two distinct stations; base R ",
         "image() needs at least two x coordinates")
  }
  if (n_z < 2) {
    stop("the section needs at least two depth levels for base R image()")
  }

  pal = if (!is.null(cmap)) cmap
        else if (var %in% c("temp", "temperature", "bottom_temp")) "thermal"
        else if (var %in% c("sal", "salinity")) "haline"
        else if (var %in% c("N2", "buoyancy")) "viridis"
        else "plasma"
  ttl = if (!is.null(title)) title else
    sprintf("Vertical Transect: %s along %s at %s=%g", var, varying_coord,
            eff_coord, round(target, 2))
  lims = .finite_range(sec, sprintf("'%s' section values", var))
  cols = get_cscheme(pal)
  sec_display = sec
  finite = is.finite(sec)
  sec_display[finite] = pmin(pmax(sec[finite], lims[1]), lims[2])
  y_range = .display_range(c(z, sf_vals), "depth and seafloor values")

  draw = function() {
    graphics::par(mar = c(4, 4, 3, 5))
    graphics::image(x_coords, z, sec_display, col = cols, zlim = lims,
                    ylim = rev(y_range), xlab = along_label,
                    ylab = "Depth (m)", main = ttl)
    if (!is.null(sf_vals)) {
      graphics::lines(x_coords, sf_vals, lwd = 2.5, col = "black")
    }
  }
  draw()
  .new_tethys_plot(draw, list(section = sec, x = x_coords, z = z,
                              seafloor = sf_vals), title = ttl)
}

# ------------------------------------------------------------------
# Timeseries with interval ribbon
# ------------------------------------------------------------------

#' Mean trajectory with a shaded credible or confidence ribbon.
#'
#' Validates equal lengths, a non-empty input, and interval ordering
#' (`lower <= mean <= upper`) at every finite observation. Non-finite entries
#' become gaps in both the line and the ribbon.
#' @export
timeseries_ci = function(x = NULL, mean, lower, upper, color = "royalblue",
                         title = "", xlabel = "", ylabel = "",
                         theme_kwargs = list()) {
  meanv = as.numeric(mean)
  lowv = as.numeric(lower)
  upv = as.numeric(upper)
  n = length(meanv)
  if (n == 0) stop("timeseries_ci requires non-empty input vectors")
  if (length(lowv) != n || length(upv) != n) {
    stop(sprintf("length mismatch: mean=%d, lower=%d, upper=%d",
                 n, length(lowv), length(upv)))
  }
  xvals = if (is.null(x) || length(x) == 0) seq_len(n) else x
  if (length(xvals) != n) {
    stop(sprintf("length mismatch: x=%d, mean=%d", length(xvals), n))
  }
  valid = is.finite(meanv) & is.finite(lowv) & is.finite(upv)
  for (i in which(valid)) {
    if (lowv[i] > meanv[i] + 1e-12 || meanv[i] > upv[i] + 1e-12) {
      stop(sprintf(
        "invalid interval ordering at index %d: lower=%g, mean=%g, upper=%g",
        i, lowv[i], meanv[i], upv[i]))
    }
  }
  mean_clean = ifelse(valid, meanv, NA_real_)
  low_clean = ifelse(valid, lowv, NA_real_)
  up_clean = ifelse(valid, upv, NA_real_)
  ylim = .finite_range(c(mean_clean, low_clean, up_clean), "timeseries values")
  # Ribbon segments between gaps; a run needs at least two points to enclose
  # an area.
  ribbon_runs = list()
  if (any(valid)) {
    r = rle(valid)
    pos = 1L
    for (ri in seq_along(r$lengths)) {
      len = r$lengths[ri]
      if (r$values[ri] && len >= 2) ribbon_runs[[length(ribbon_runs) + 1L]] = pos:(pos + len - 1L)
      pos = pos + len
    }
  }
  draw = function() {
    graphics::par(mar = c(4, 4, 3, 2))
    graphics::plot(xvals, mean_clean, type = "n", ylim = ylim,
                   xlab = xlabel, ylab = ylabel, main = title)
    for (run in ribbon_runs) {
      graphics::polygon(c(xvals[run], rev(xvals[run])),
                        c(low_clean[run], rev(up_clean[run])),
                        col = grDevices::adjustcolor(color, 0.2), border = NA)
    }
    graphics::lines(xvals, mean_clean, col = color, lwd = 2)
  }
  draw()
  .new_tethys_plot(draw, list(x = xvals, mean = mean_clean, lower = low_clean,
                              upper = up_clean), title = title)
}

# ------------------------------------------------------------------
# Saving
# ------------------------------------------------------------------

#' Save a plot or interactive map.
#'
#' When `fmt` is supplied and `path` already ends in a known graphics
#' extension, that extension is replaced rather than appended (matching the
#' Julia `save_plot`). Supported static formats are png, pdf, svg, eps, ps,
#' jpg, and jpeg; interactive maps are always written as HTML.
#'
#' @param p A `tethys_plot` or `leaflet_map`.
#' @param path Destination path.
#' @param fmt Optional format extension.
#' @param dpi Resolution for raster devices.
#' @param width,height Figure size in pixels.
#' @return The output path (invisibly for static plots).
#' @export
save_plot = function(p, path, fmt = NULL, dpi = 150, width = NULL, height = NULL) {
  if (inherits(p, "leaflet_map")) {
    return(save_html(p, path))
  }
  if (!inherits(p, "tethys_plot")) {
    stop("p must be a tethys_plot or leaflet_map")
  }
  known_exts = c("png", "pdf", "svg", "eps", "ps", "html", "jpg", "jpeg")
  if (!is.null(fmt)) {
    ext = tolower(sub("^\\.", "", fmt))
    if (!nzchar(ext)) stop("fmt must name a file format")
    cur_ext = tolower(tools::file_ext(path))
    if (cur_ext %in% known_exts) {
      path = paste0(tools::file_path_sans_ext(path), ".", ext)
    } else if (!endsWith(tolower(path), paste0(".", ext))) {
      path = paste0(path, ".", ext)
    }
  }
  dir = dirname(path)
  if (nzchar(dir) && !dir.exists(dir)) dir.create(dir, recursive = TRUE)
  ext = tolower(tools::file_ext(path))
  w = if (is.null(width)) p$width else width
  h = if (is.null(height)) p$height else height
  if (ext == "png") {
    grDevices::png(path, width = w, height = h, res = dpi)
  } else if (ext == "pdf") {
    grDevices::pdf(path, width = w / dpi, height = h / dpi)
  } else if (ext == "svg") {
    grDevices::svg(path, width = w / dpi, height = h / dpi)
  } else if (ext == "eps") {
    grDevices::postscript(path, width = w / dpi, height = h / dpi,
                          onefile = FALSE, paper = "special",
                          horizontal = FALSE)
  } else if (ext == "ps") {
    grDevices::postscript(path, width = w / dpi, height = h / dpi)
  } else if (ext %in% c("jpg", "jpeg")) {
    grDevices::jpeg(path, width = w, height = h, res = dpi)
  } else {
    stop(sprintf("unsupported plot format: %s", ext))
  }
  on.exit(grDevices::dev.off())
  p$draw()
  invisible(path)
}

#' Save every plot in a named container.
#'
#' Nested containers keep the `prefix` on every written filename, as the
#' Julia `save_plots` does. `fmt` may include a leading dot and any case.
#'
#' @param plots_obj Named list of plots or maps.
#' @param save_dir Destination directory.
#' @param prefix Optional filename prefix.
#' @param fmt Raster format for static plots.
#' @param dpi Resolution.
#' @return Character vector of written paths.
#' @export
save_plots = function(plots_obj, save_dir, prefix = "", fmt = "png", dpi = 150) {
  if (!dir.exists(save_dir)) dir.create(save_dir, recursive = TRUE)
  clean_fmt = tolower(sub("^\\.", "", fmt))
  if (!nzchar(clean_fmt)) stop("fmt must name a file format")
  items = if (!is.null(plots_obj$plots)) plots_obj$plots else plots_obj
  if (is.null(names(items))) names(items) = paste0("plot_", seq_along(items))
  stem = function(...) {
    parts = c(if (nzchar(prefix)) prefix, ...)
    paste(parts, collapse = "_")
  }
  written = character(0)
  for (nm in names(items)) {
    p = items[[nm]]
    if (inherits(p, "leaflet_map")) {
      out = file.path(save_dir, paste0(stem(nm), ".html"))
      save_html(p, out)
      written = c(written, out)
    } else if (inherits(p, "tethys_plot")) {
      out = file.path(save_dir, paste0(stem(nm), ".", clean_fmt))
      save_plot(p, out, dpi = dpi)
      written = c(written, out)
    } else if (is.list(p)) {
      if (is.null(names(p))) names(p) = paste0("item_", seq_along(p))
      for (sub_nm in names(p)) {
        sub_p = p[[sub_nm]]
        if (inherits(sub_p, "leaflet_map")) {
          out = file.path(save_dir, paste0(stem(nm, sub_nm), ".html"))
          save_html(sub_p, out)
        } else if (inherits(sub_p, "tethys_plot")) {
          out = file.path(save_dir, paste0(stem(nm, sub_nm), ".", clean_fmt))
          save_plot(sub_p, out, dpi = dpi)
        } else {
          next
        }
        written = c(written, out)
      }
    }
  }
  written
}
