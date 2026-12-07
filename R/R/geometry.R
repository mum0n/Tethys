# =============================================================================
# geometry.R
#
# Grid regridding, buffer expansion, point-in-polygon tests, and land/marine
# classification. Port of Tethys/src/core/{opengrid.jl,landmask.jl}.
# =============================================================================

# -----------------------------------------------------------------------------
# opengrid.jl
# -----------------------------------------------------------------------------

.axis_bracket <- function(ax, q) {
  n <- length(ax)
  if (n <= 1L) return(c(1L, 1L, 0.0))
  if (q <= ax[1]) return(c(1L, 1L, 0.0))
  if (q >= ax[n]) return(c(n, n, 0.0))
  i <- findInterval(q, ax)
  c(i, i + 1L, (q - ax[i]) / (ax[i + 1L] - ax[i]))
}

.bilinear_sample <- function(field, x0, x1, y0, y1, tx, ty) {
  f00 <- field[x0, y0]; f10 <- field[x1, y0]
  f01 <- field[x0, y1]; f11 <- field[x1, y1]
  c0 <- f00 + tx * (f10 - f00)
  c1 <- f01 + tx * (f11 - f01)
  c0 + ty * (c1 - c0)
}

#' Bilinear interpolation of a 2D field with flat boundary extrapolation.
#'
#' @export
regrid_2d_field <- function(x, ...) UseMethod("regrid_2d_field")

#' @export
regrid_2d_field.default <- function(x, src_lat, src_data, target_lon,
                                    target_lat, ...) {
  lons <- as.numeric(x)
  lats <- as.numeric(src_lat)
  field <- matrix(as.numeric(src_data), nrow = nrow(src_data))
  if (!identical(dim(field), c(length(lons), length(lats)))) {
    if (length(lons) != length(lats) &&
        identical(dim(field), c(length(lats), length(lons)))) {
      field <- t(field)
    } else {
      stop(sprintf("Source field dimension (%s) does not match axis lengths %d x %d.",
                   paste(dim(src_data), collapse = ", "), length(lons), length(lats)),
           call. = FALSE)
    }
  }
  if (is.unsorted(lons)) {
    p <- order(lons); lons <- lons[p]; field <- field[p, , drop = FALSE]
  }
  if (is.unsorted(lats)) {
    p <- order(lats); lats <- lats[p]; field <- field[, p, drop = FALSE]
  }
  out <- matrix(NA_real_, length(target_lon), length(target_lat))
  for (i in seq_along(target_lon)) {
    bx <- .axis_bracket(lons, as.numeric(target_lon[i]))
    for (j in seq_along(target_lat)) {
      by <- .axis_bracket(lats, as.numeric(target_lat[j]))
      out[i, j] <- .bilinear_sample(field, bx[1], bx[2], by[1], by[2], bx[3], by[3])
    }
  }
  out
}

#' Regrid a 2D dataset variable by resolving its axes.
#' @export
regrid_2d_field.tethys_dataset <- function(x, src_var, target_lon, target_lat, ...) {
  if (is.null(x$variables[[src_var]])) {
    stop(sprintf("Variable %s not found in dataset", src_var), call. = FALSE)
  }
  src_ga <- x$variables[[src_var]]
  src_lons <- axis(x, "lon")$values
  src_lats <- axis(x, "lat")$values
  perm <- dim_permutation(src_ga$dims, "lon", "lat")
  data <- if (identical(perm, c(1L, 2L))) src_ga$data else aperm(src_ga$data, perm)
  regrid_2d_field(src_lons, src_lats, data, target_lon, target_lat)
}

#' Trilinear interpolation of a 3D dataset variable onto target axes.
#' @export
regrid_3d_field <- function(src_ds, src_var, target_lon, target_lat, target_depth) {
  if (is.null(src_ds$variables[[src_var]])) {
    stop(sprintf("Variable %s not found in dataset", src_var), call. = FALSE)
  }
  src_ga <- src_ds$variables[[src_var]]
  src_data <- src_ga$data
  src_lons <- axis(src_ds, "lon")$values
  src_lats <- axis(src_ds, "lat")$values
  src_deps <- axis(src_ds, "depth")$values

  if (length(dim(src_data)) == 3L) {
    perm <- dim_permutation(src_ga$dims, "lon", "lat", "depth")
    if (!identical(perm, c(1L, 2L, 3L))) src_data <- aperm(src_data, perm)
  }
  if (is.unsorted(src_lons)) {
    p <- order(src_lons); src_lons <- src_lons[p]; src_data <- src_data[p, , , drop = FALSE]
  }
  if (is.unsorted(src_lats)) {
    p <- order(src_lats); src_lats <- src_lats[p]; src_data <- src_data[, p, , drop = FALSE]
  }
  if (is.unsorted(src_deps)) {
    p <- order(src_deps); src_deps <- src_deps[p]; src_data <- src_data[, , p, drop = FALSE]
  }

  out <- array(NA_real_, dim = c(length(target_lon), length(target_lat),
                                length(target_depth)))
  for (i in seq_along(target_lon)) {
    bx <- .axis_bracket(src_lons, target_lon[i])
    for (j in seq_along(target_lat)) {
      by <- .axis_bracket(src_lats, target_lat[j])
      for (k in seq_along(target_depth)) {
        bz <- .axis_bracket(src_deps, target_depth[k])
        out[i, j, k] <- .trilinear_sample(src_data, bx, by, bz)
      }
    }
  }
  out
}

.trilinear_sample <- function(field, bx, by, bz) {
  tx <- bx[3]; ty <- by[3]; tz <- bz[3]
  c00 <- .lerp(field[bx[1], by[1], bz[1]], field[bx[2], by[1], bz[1]], tx)
  c10 <- .lerp(field[bx[1], by[2], bz[1]], field[bx[2], by[2], bz[1]], tx)
  c01 <- .lerp(field[bx[1], by[1], bz[2]], field[bx[2], by[1], bz[2]], tx)
  c11 <- .lerp(field[bx[1], by[2], bz[2]], field[bx[2], by[2], bz[2]], tx)
  d0 <- .lerp(c00, c10, ty)
  d1 <- .lerp(c01, c11, ty)
  .lerp(d0, d1, tz)
}

.lerp <- function(a, b, t) a + t * (b - a)

#' Convert a buffer distance in kilometres to longitude/latitude degrees.
#' @export
buffer_distance_to_degrees <- function(buffer_km, ref_lat = 44.5) {
  if (buffer_km < 0) {
    stop(sprintf("Buffer distance must be non-negative: %s km", buffer_km),
         call. = FALSE)
  }
  if (ref_lat < -90 || ref_lat > 90) {
    stop(sprintf("Reference latitude must lie in [-90, 90] degrees: %s", ref_lat),
         call. = FALSE)
  }
  r_earth_km <- 6371.0088
  km_per_deg_lat <- (pi * r_earth_km) / 180
  dlat <- buffer_km / km_per_deg_lat
  cos_lat <- cos(deg2rad(ref_lat))
  km_per_deg_lon <- km_per_deg_lat * max(cos(deg2rad(85)), cos_lat)
  list(dlon = buffer_km / km_per_deg_lon, dlat = dlat)
}

#' Expand a geographic bounding box by a physical buffer distance.
#' @export
expand_domain_with_buffer <- function(lon_range, lat_range, buffer_km = 100) {
  ref_lat <- 0.5 * (lat_range[1] + lat_range[2])
  d <- buffer_distance_to_degrees(buffer_km, ref_lat)
  list(
    lon = c(max(-180, lon_range[1] - d$dlon), min(180, lon_range[2] + d$dlon)),
    lat = c(max(-90, lat_range[1] - d$dlat), min(90, lat_range[2] + d$dlat))
  )
}

# -----------------------------------------------------------------------------
# landmask.jl
# -----------------------------------------------------------------------------

DEFAULT_COASTLINE_PATH <- file.path("inputs", "coastline.parquet")

.ring_record <- function(name, code, coords) {
  coords <- as.matrix(coords)
  list(name = as.character(name), code = as.character(code),
       lons = as.numeric(coords[, 1]), lats = as.numeric(coords[, 2]))
}

#' Load coastline rings from a GeoParquet file.
#'
#' Returns a list of `(name, code, lons, lats)` records for LineString features
#' and each ring of MultiLineString features, or an empty list when the file is
#' absent.
#' @export
load_coastline_polygons <- function(coastline_path = DEFAULT_COASTLINE_PATH) {
  if (is.null(coastline_path) || !file.exists(coastline_path)) return(list())
  if (!endsWith(coastline_path, ".parquet")) {
    stop(sprintf("Unsupported coastline file format: %s. Format must be .parquet.",
                 coastline_path), call. = FALSE)
  }
  if (!requireNamespace("sf", quietly = TRUE)) {
    stop("Loading coastline polygons requires the 'sf' package.", call. = FALSE)
  }
  sf_obj <- sf::st_read(coastline_path, quiet = TRUE)
  geoms <- sf::st_geometry(sf_obj)
  names_col <- if ("name" %in% names(sf_obj)) sf_obj$name else rep("", nrow(sf_obj))
  codes_col <- if ("code" %in% names(sf_obj)) sf_obj$code else rep("unknown", nrow(sf_obj))
  polys <- list()
  for (i in seq_along(geoms)) {
    geom <- geoms[[i]]
    gtype <- as.character(sf::st_geometry_type(geom))
    if (gtype == "LINESTRING") {
      polys[[length(polys) + 1L]] <- .ring_record(names_col[i], codes_col[i],
                                                 sf::st_coordinates(geom)[, 1:2])
    } else if (gtype == "MULTILINESTRING") {
      parts <- sf::st_coordinates(geom)
      for (part_id in unique(parts[, "L1"])) {
        sub <- parts[parts[, "L1"] == part_id, , drop = FALSE]
        polys[[length(polys) + 1L]] <- .ring_record(names_col[i], codes_col[i],
                                                   sub[, 1:2])
      }
    }
  }
  polys
}

#' Planar ray-casting point-in-polygon test.
#'
#' @param x,y Point coordinates.
#' @param poly_lons Either polygon x vertices, a matrix of pairs, or a list of rings.
#' @param poly_lats Polygon y vertices (omitted for the matrix/list forms).
#' @export
point_in_polygon <- function(x, y, poly_lons, poly_lats = NULL) {
  px <- as.numeric(x); py <- as.numeric(y)
  if (is.null(poly_lats)) {
    if (is.list(poly_lons)) {
      for (sub in poly_lons) {
        if (is.list(sub) && !is.null(sub$lons)) {
          if (point_in_polygon(px, py, sub$lons, sub$lats)) return(TRUE)
        } else {
          m <- tryCatch(as.matrix(sub), error = function(e) NULL)
          if (!is.null(m) && ncol(m) >= 2L && nrow(m) >= 3L) {
            if (point_in_polygon(px, py, m[, 1], m[, 2])) return(TRUE)
          }
        }
      }
      return(FALSE)
    }
    m <- as.matrix(poly_lons)
    if (ncol(m) >= 2L) return(point_in_polygon(px, py, m[, 1], m[, 2]))
    stop("point_in_polygon: polygon must provide x and y coordinates.",
         call. = FALSE)
  }
  xs <- as.numeric(poly_lons); ys <- as.numeric(poly_lats)
  n <- min(length(xs), length(ys))
  if (n < 3L) return(FALSE)
  inside <- FALSE
  j <- n
  for (i in seq_len(n)) {
    xi <- xs[i]; yi <- ys[i]; xj <- xs[j]; yj <- ys[j]
    if (((yi > py) != (yj > py)) && (px < (xj - xi) * (py - yi) / (yj - yi) + xi)) {
      inside <- !inside
    }
    j <- i
  }
  inside
}

#' Whether a coordinate lies inside any closed coastline ring.
#' @export
is_point_on_land <- function(lon, lat, coastline = NULL, coastlines = NULL,
                             coastline_file = NULL) {
  polys <- if (!is.null(coastline)) coastline else coastlines
  if (is.null(polys)) {
    polys <- if (!is.null(coastline_file)) load_coastline_polygons(coastline_file) else list()
  }
  if (length(polys) == 0L) return(FALSE)
  x <- as.numeric(lon); y <- as.numeric(lat)
  for (poly in polys) {
    if (length(poly$lons) < 3L) next
    n <- length(poly$lons)
    if (!(poly$lons[1] == poly$lons[n] && poly$lats[1] == poly$lats[n])) next
    if (x >= min(poly$lons) && x <= max(poly$lons) &&
        y >= min(poly$lats) && y <= max(poly$lats)) {
      if (point_in_polygon(x, y, poly$lons, poly$lats)) return(TRUE)
    }
  }
  FALSE
}

#' Whether a coordinate is marine water.
#'
#' `bathymetry` may be a `(lon, lat) -> z` function. A dataset or file path is
#' accepted for API parity but requires `get_bathymetry_interpolator`, which is
#' not yet ported (see PORTING.md).
#' @export
is_marine_water <- function(lon, lat, bathymetry = NULL, coastlines = NULL,
                            coastline = NULL, min_seabed_depth = 0) {
  resolved_coast <- if (!is.null(coastline)) coastline else coastlines
  if (is_point_on_land(lon, lat, coastline = resolved_coast)) return(FALSE)
  if (is.null(bathymetry)) return(TRUE)
  bathy_fn <- if (is.function(bathymetry)) {
    bathymetry
  } else if (inherits(bathymetry, "tethys_dataset")) {
    get_bathymetry_interpolator(bathymetry)
  } else if (is.character(bathymetry)) {
    get_bathymetry_interpolator(load_dataset(bathymetry))
  } else {
    stop("is_marine_water: bathymetry must be a function, TethysDataset, or file path.",
         call. = FALSE)
  }
  z_bed <- bathy_fn(as.numeric(lon), as.numeric(lat))
  z_bed <= -max(0, as.numeric(min_seabed_depth))
}
