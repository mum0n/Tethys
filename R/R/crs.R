# =============================================================================
# crs.R
#
# Coordinate reference systems, projections, vector rotations, and output
# reprojection. Port of Tethys/src/core/crs.jl.
#
# Projected transforms delegate to the PROJ bindings in `sf`; the rotated
# local frame and the raster reprojection are pure R.
# =============================================================================

EARTH_MEAN_RADIUS   <- 6371000.0
EARTH_ROTATION_RATE <- 7.292115e-5

deg2rad <- function(d) d * pi / 180.0
rad2deg <- function(r) r * 180.0 / pi

# -----------------------------------------------------------------------------
# Projection descriptors
# -----------------------------------------------------------------------------

.new_projection <- function(kind, crs = "", center_x = 0.0, center_y = 0.0,
                            rotation_deg = 0.0, lon_center = NULL,
                            lat_center = NULL, angle_deg = 0.0,
                            extent_x = 0.0, extent_y = 0.0) {
  rad <- deg2rad(rotation_deg)
  out <- list(
    kind = kind, crs = crs,
    center_x = as.numeric(center_x), center_y = as.numeric(center_y),
    rotation_deg = as.numeric(rotation_deg),
    cos_rot = cos(rad), sin_rot = sin(rad),
    lon_center = lon_center, lat_center = lat_center,
    angle_deg = as.numeric(angle_deg),
    extent_x = as.numeric(extent_x), extent_y = as.numeric(extent_y),
    cos_theta = cos(deg2rad(angle_deg)), sin_theta = sin(deg2rad(angle_deg))
  )
  class(out) <- c("tethys_projection", paste0("tethys_projection_", kind))
  out
}

#' Unprojected geographic coordinates.
new_geographic_projection <- function() .new_projection("geographic")

#' Local planar conformal frame rotated about a geographic origin.
new_rotated_frame <- function(lon_center, lat_center, angle_deg = 0.0,
                              extent_x = 0.0, extent_y = 0.0) {
  .new_projection("rotated", lon_center = as.numeric(lon_center),
                  lat_center = as.numeric(lat_center), angle_deg = angle_deg,
                  rotation_deg = angle_deg, extent_x = extent_x,
                  extent_y = extent_y)
}

.require_sf <- function(what) {
  if (!requireNamespace("sf", quietly = TRUE)) {
    stop(sprintf("%s requires the 'sf' package (PROJ bindings).", what),
         call. = FALSE)
  }
  invisible(TRUE)
}

.sf_project_coords <- function(lon, lat, from, to) {
  .require_sf("Projected coordinate transformation")
  pts <- sf::st_as_sf(data.frame(lon = as.numeric(lon), lat = as.numeric(lat)),
                      coords = c("lon", "lat"), crs = from)
  sf::st_coordinates(sf::st_transform(pts, crs = to))
}

.crs_is_geographic <- function(spec) {
  .require_sf("CRS inspection")
  p4 <- sf::st_crs(spec)$proj4string
  grepl("\\+proj=(longlat|latlong)", p4)
}

.utm_crs <- function(zone, is_north) {
  if (zone < 1 || zone > 60) {
    stop(sprintf("Invalid UTM zone: %d. Must be between 1 and 60.", zone),
         call. = FALSE)
  }
  sprintf("EPSG:%d", if (is_north) 32600 + zone else 32700 + zone)
}

.centroid_offset <- function(crs, lon_center, lat_center) {
  if (is.null(lon_center) || is.null(lat_center)) return(c(0.0, 0.0))
  xy <- .sf_project_coords(lon_center, lat_center, "EPSG:4326", crs)
  c(xy[1, 1], xy[1, 2])
}

#' Universal Transverse Mercator projection descriptor.
new_utm_projection <- function(zone = 0L, is_north = TRUE, lon_center = NULL,
                               lat_center = NULL, rotation_deg = 0.0) {
  utm_zone <- if (zone <= 0L) {
    l_c <- if (is.null(lon_center)) -62.0 else as.numeric(lon_center)
    floor((l_c + 180.0) / 6.0) + 1L
  } else as.integer(zone)
  crs <- .utm_crs(utm_zone, is_north)
  offset <- .centroid_offset(crs, lon_center, lat_center)
  .new_projection("projected", crs = crs, center_x = offset[1],
                  center_y = offset[2], rotation_deg = rotation_deg,
                  lon_center = lon_center, lat_center = lat_center)
}

#' Lambert Conformal Conic projection descriptor.
new_lambert_projection <- function(lat_1, lat_2, lon_0 = 0.0, lat_0 = 0.0,
                                  lon_center = NULL, lat_center = NULL,
                                  rotation_deg = 0.0) {
  crs <- sprintf(
    "+proj=lcc +lat_1=%s +lat_2=%s +lat_0=%s +lon_0=%s +datum=WGS84 +units=m +no_defs",
    lat_1, lat_2, lat_0, lon_0
  )
  offset <- .centroid_offset(crs, lon_center, lat_center)
  .new_projection("projected", crs = crs, center_x = offset[1],
                  center_y = offset[2], rotation_deg = rotation_deg,
                  lon_center = lon_center, lat_center = lat_center)
}

#' Mercator projection descriptor.
new_mercator_projection <- function(lon_0 = 0.0, lat_ts = 0.0,
                                   lon_center = NULL, lat_center = NULL,
                                   rotation_deg = 0.0) {
  crs <- sprintf(
    "+proj=merc +lon_0=%s +lat_ts=%s +datum=WGS84 +units=m +no_defs",
    lon_0, lat_ts
  )
  offset <- .centroid_offset(crs, lon_center, lat_center)
  .new_projection("projected", crs = crs, center_x = offset[1],
                  center_y = offset[2], rotation_deg = rotation_deg,
                  lon_center = lon_center, lat_center = lat_center)
}

#' Whether a projection is planar (metres) rather than angular.
#' @export
is_planar <- function(proj) {
  !(proj$kind %in% c("geographic"))
}

# -----------------------------------------------------------------------------
# Forward and inverse transforms
# -----------------------------------------------------------------------------

#' Map geographic coordinates to projection coordinates.
#' @export
project_forward <- function(proj, lon, lat) {
  lon <- as.numeric(lon); lat <- as.numeric(lat)
  if (proj$kind == "geographic") return(cbind(lon, lat))
  if (proj$kind == "rotated") {
    g <- geographic_to_rotated(lon, lat, proj)
    return(cbind(g$x, g$y))
  }
  xy <- .sf_project_coords(lon, lat, "EPSG:4326", proj$crs)
  dx <- xy[, 1] - proj$center_x
  dy <- xy[, 2] - proj$center_y
  if (proj$rotation_deg == 0.0) return(cbind(dx, dy))
  cbind(dx * proj$cos_rot + dy * proj$sin_rot,
        -dx * proj$sin_rot + dy * proj$cos_rot)
}

#' Map projection coordinates back to geographic coordinates.
#' @export
project_inverse <- function(proj, x, y) {
  x <- as.numeric(x); y <- as.numeric(y)
  if (proj$kind == "geographic") return(cbind(x, y))
  if (proj$kind == "rotated") {
    geo <- rotated_to_geographic(x, y, proj)
    return(cbind(geo$lon, geo$lat))
  }
  if (proj$rotation_deg == 0.0) {
    dx <- x; dy <- y
  } else {
    dx <- x * proj$cos_rot - y * proj$sin_rot
    dy <- x * proj$sin_rot + y * proj$cos_rot
  }
  .sf_project_coords(dx + proj$center_x, dy + proj$center_y, proj$crs,
                     "EPSG:4326")
}

#' Angle between true north and grid north at a geographic point.
#' @export
grid_convergence_angle <- function(proj, lon, lat) {
  if (proj$kind == "geographic") return(0.0)
  if (proj$kind == "rotated") return(proj$angle_deg)
  dlat <- 1e-5
  p0 <- project_forward(proj, lon, lat)
  p1 <- project_forward(proj, lon, lat + dlat)
  rad2deg(atan2(p1[, 1] - p0[, 1], p1[, 2] - p0[, 2]))
}

# -----------------------------------------------------------------------------
# Rotated local frame
# -----------------------------------------------------------------------------

#' Transform geographic coordinates into the rotated frame (metres).
#' @export
geographic_to_rotated <- function(lon, lat, frame) {
  dlat_rad <- deg2rad(as.numeric(lat) - frame$lat_center)
  mid_lat_rad <- deg2rad((as.numeric(lat) + frame$lat_center) / 2.0)
  dlon_rad <- deg2rad(as.numeric(lon) - frame$lon_center)
  eta <- EARTH_MEAN_RADIUS * dlat_rad
  xi <- EARTH_MEAN_RADIUS * dlon_rad * cos(mid_lat_rad)
  list(
    x = xi * frame$cos_theta + eta * frame$sin_theta,
    y = -xi * frame$sin_theta + eta * frame$cos_theta
  )
}

#' Transform rotated-frame coordinates back to geographic coordinates.
#' @export
rotated_to_geographic <- function(x, y, frame) {
  xi <- as.numeric(x) * frame$cos_theta - as.numeric(y) * frame$sin_theta
  eta <- as.numeric(x) * frame$sin_theta + as.numeric(y) * frame$cos_theta
  lat <- frame$lat_center + rad2deg(eta / EARTH_MEAN_RADIUS)
  mid_lat_rad <- deg2rad((lat + frame$lat_center) / 2.0)
  cos_mid <- cos(mid_lat_rad)
  if (any(abs(cos_mid) < 1e-10)) {
    stop(sprintf("Polar singularity encountered at latitude %s.", lat),
         call. = FALSE)
  }
  lon <- frame$lon_center + rad2deg(xi / (EARTH_MEAN_RADIUS * cos_mid))
  list(lon = lon, lat = lat)
}

# -----------------------------------------------------------------------------
# Vector rotations
# -----------------------------------------------------------------------------

#' Rotate east/north vector components into a frame at `angle_deg`.
#' @export
rotate_vector <- function(u_geo, v_geo, angle_deg) {
  rad <- deg2rad(angle_deg)
  list(
    u = u_geo * cos(rad) + v_geo * sin(rad),
    v = -u_geo * sin(rad) + v_geo * cos(rad)
  )
}

#' Inverse of `rotate_vector`.
#' @export
unrotate_vector <- function(u_rot, v_rot, angle_deg) {
  rad <- deg2rad(angle_deg)
  list(
    u = u_rot * cos(rad) - v_rot * sin(rad),
    v = u_rot * sin(rad) + v_rot * cos(rad)
  )
}

#' Rotate geographic vectors to grid-aligned components.
#' @export
rotate_vector_to_grid <- function(proj, u_geo, v_geo, lon, lat) {
  rotate_vector(u_geo, v_geo, grid_convergence_angle(proj, lon, lat))
}

#' Rotate grid-aligned vectors back to geographic components.
#' @export
rotate_vector_to_geo <- function(proj, u_grid, v_grid, lon, lat) {
  unrotate_vector(u_grid, v_grid, grid_convergence_angle(proj, lon, lat))
}

# -----------------------------------------------------------------------------
# Factory and CRS resolution
# -----------------------------------------------------------------------------

#' Resolve a CRS specification to an `sf`-compatible string.
#' @export
resolve_crs <- function(spec) {
  if (is.null(spec)) return(NULL)
  if (inherits(spec, "crs")) return(spec)
  if (is.numeric(spec) && length(spec) == 1L) {
    return(sprintf("EPSG:%d", as.integer(spec)))
  }
  if (is.character(spec) && length(spec) == 1L) {
    s <- trimws(spec)
    if (!nzchar(s)) return(NULL)
    m <- regmatches(s, regexec("^epsg:?\\s*([0-9]+)$", s, ignore.case = TRUE))[[1]]
    if (length(m) == 2L) return(sprintf("EPSG:%s", m[2]))
    m <- regmatches(s, regexec("^esri:?\\s*([0-9]+)$", s, ignore.case = TRUE))[[1]]
    if (length(m) == 2L) return(sprintf("ESRI:%s", m[2]))
    if (grepl("^[0-9]+$", s)) return(sprintf("EPSG:%s", s))
    return(s)
  }
  NULL
}

.projection_from_crs <- function(resolved, lon_center, lat_center,
                                 rotation_deg, extent_x, extent_y) {
  if (is.null(resolved)) {
    stop("CRS specification could not be resolved.", call. = FALSE)
  }
  if (.crs_is_geographic(resolved)) {
    epsg <- sf::st_crs(resolved)$epsg
    if (!is.na(epsg) && epsg == 4326L) {
      if (rotation_deg != 0.0) {
        return(new_rotated_frame(
          if (is.null(lon_center)) 0.0 else lon_center,
          if (is.null(lat_center)) 0.0 else lat_center,
          rotation_deg, extent_x, extent_y
        ))
      }
      return(new_geographic_projection())
    }
    if (rotation_deg != 0.0) {
      stop(sprintf("A rotation cannot be combined with geographic datum CRS %s; define the rotation as a separate projected frame.",
                   resolved), call. = FALSE)
    }
    return(.new_projection("geographic", crs = as.character(resolved)))
  }
  offset <- .centroid_offset(resolved, lon_center, lat_center)
  .new_projection("projected", crs = as.character(resolved),
                  center_x = offset[1], center_y = offset[2],
                  rotation_deg = rotation_deg, lon_center = lon_center,
                  lat_center = lat_center)
}

#' Construct a projection descriptor from configuration parameters.
#' @export
build_projection <- function(projection = "geographic", crs = NULL, zone = 0L,
                             lat_1 = NULL, lat_2 = NULL, lon_center = NULL,
                             lat_center = NULL, rotation_deg = 0.0,
                             extent_x = 0.0, extent_y = 0.0) {
  if (!is.null(crs) && !identical(crs, "")) {
    resolved <- tryCatch(resolve_crs(crs), error = function(err) {
      stop(sprintf("Could not resolve CRS %s: %s", deparse(crs),
                   conditionMessage(err)), call. = FALSE)
    })
    if (is.null(resolved)) {
      stop(sprintf("CRS %s is not supported.", deparse(crs)), call. = FALSE)
    }
    return(.projection_from_crs(resolved, lon_center, lat_center,
                                rotation_deg, extent_x, extent_y))
  }
  proj_str <- as.character(projection)
  clean <- gsub("-", "_", tolower(trimws(proj_str)))
  named <- clean %in% c(
    "geographic", "latlon", "wgs84", "none", "", "utm",
    "universal_transverse_mercator", "lambert", "lcc",
    "lambert_conformal_conic", "mercator", "transverse_mercator",
    "rotated", "oblique", "oblique_mercator", "omerc"
  )
  resolved_proj <- if (named) NULL else resolve_crs(projection)
  if (!is.null(resolved_proj)) {
    return(.projection_from_crs(resolved_proj, lon_center, lat_center,
                                rotation_deg, extent_x, extent_y))
  }
  if (clean %in% c("geographic", "latlon", "wgs84", "none", "")) {
    if (rotation_deg != 0.0) {
      return(new_rotated_frame(
        if (is.null(lon_center)) 0.0 else lon_center,
        if (is.null(lat_center)) 0.0 else lat_center,
        rotation_deg, extent_x, extent_y
      ))
    }
    return(new_geographic_projection())
  }
  if (clean %in% c("utm", "universal_transverse_mercator")) {
    is_n <- if (is.null(lat_center)) TRUE else lat_center >= 0.0
    return(new_utm_projection(zone, is_n, lon_center, lat_center, rotation_deg))
  }
  if (clean %in% c("lambert", "lcc", "lambert_conformal_conic")) {
    l_c <- if (is.null(lon_center)) 0.0 else as.numeric(lon_center)
    p_c <- if (is.null(lat_center)) 0.0 else as.numeric(lat_center)
    p1 <- if (is.null(lat_1) || lat_1 == 0.0) p_c - 1.5 else as.numeric(lat_1)
    p2 <- if (is.null(lat_2) || lat_2 == 0.0) p_c + 1.5 else as.numeric(lat_2)
    return(new_lambert_projection(p1, p2, l_c, p_c, lon_center, lat_center,
                                  rotation_deg))
  }
  if (clean %in% c("mercator", "transverse_mercator")) {
    l_c <- if (is.null(lon_center)) 0.0 else as.numeric(lon_center)
    p_c <- if (is.null(lat_center)) 0.0 else as.numeric(lat_center)
    p_ts <- if (is.null(lat_1) || lat_1 == 0.0) p_c else as.numeric(lat_1)
    return(new_mercator_projection(l_c, p_ts, lon_center, lat_center,
                                   rotation_deg))
  }
  if (clean %in% c("rotated", "oblique", "oblique_mercator", "omerc")) {
    l_c <- if (is.null(lon_center)) 0.0 else as.numeric(lon_center)
    p_c <- if (is.null(lat_center)) 0.0 else as.numeric(lat_center)
    return(new_rotated_frame(l_c, p_c, rotation_deg, extent_x, extent_y))
  }
  stop(sprintf("Unknown projection or CRS '%s'. Supported projections: geographic, utm, lambert, mercator, rotated, omerc, EPSG code, ESRI code, or WKT string.",
               projection), call. = FALSE)
}

#' Resolve a declared CRS or CoordinateSystem into a projection.
#' @export
projection_from_crs <- function(spec, ...) {
  if (inherits(spec, "tethys_crs")) {
    candidates <- character()
    if (nzchar(trimws(spec$crs))) candidates <- c(candidates, trimws(spec$crs))
    if (!is.null(spec$wkt) && nzchar(trimws(spec$wkt))) {
      candidates <- c(candidates, trimws(spec$wkt))
    }
    if (!is.null(spec$proj4) && nzchar(trimws(spec$proj4))) {
      candidates <- c(candidates, trimws(spec$proj4))
    }
    if (length(candidates) == 0L) {
      stop("CoordinateSystem has no CRS, WKT, or PROJ definition.",
           call. = FALSE)
    }
    resolved <- vapply(candidates, function(c) as.character(resolve_crs(c))[1],
                       character(1))
    if (length(unique(resolved)) > 1L) {
      stop("CoordinateSystem contains conflicting CRS/WKT/PROJ definitions.",
           call. = FALSE)
    }
    return(build_projection(projection = candidates[1], ...))
  }
  build_projection(projection = spec, ...)
}

#' Transform one coordinate between two projections.
#' @export
transform_coordinates <- function(source, target, x, y) {
  ll <- project_inverse(source, x, y)
  as.numeric(project_forward(target, ll[, 1], ll[, 2])[1, ])
}

#' A stable identity string for a projection.
#' @export
projection_signature <- function(projection) {
  paste0(class(projection)[2], ":", paste(unlist(projection), collapse = ";"))
}

# -----------------------------------------------------------------------------
# UTM helpers
# -----------------------------------------------------------------------------

#' Convert UTM coordinates to WGS84 longitude/latitude.
#' @export
utm_to_lonlat <- function(easting, northing, zone = 20L, is_km = TRUE,
                          northern = TRUE) {
  scale_m <- if (is_km) 1000.0 else 1.0
  xy <- .sf_project_coords(as.numeric(easting) * scale_m,
                          as.numeric(northing) * scale_m,
                          .utm_crs(as.integer(zone), northern), "EPSG:4326")
  c(xy[1, 1], xy[1, 2])
}

#' Convert WGS84 longitude/latitude to UTM coordinates.
#' @export
lonlat_to_utm <- function(lon, lat, zone = 20L, is_km = TRUE, northern = TRUE) {
  xy <- .sf_project_coords(lon, lat, "EPSG:4326",
                           .utm_crs(as.integer(zone), northern))
  scale_out <- if (is_km) 0.001 else 1.0
  c(xy[1, 1] * scale_out, xy[1, 2] * scale_out)
}

# -----------------------------------------------------------------------------
# WKT helpers and strict coordinate transformer
# -----------------------------------------------------------------------------

#' Extract a WKT or projection string from a metadata container.
#' @export
extract_wkt <- function(au) {
  if (is.null(au)) return(NULL)
  for (k in c("wkt", "crs", "proj", "projection", "coord_sys")) {
    v <- if (is.list(au)) au[[k]] else NULL
    if (!is.null(v) && is.character(v) && nzchar(v)) return(v)
  }
  NULL
}

#' Whether a WKT string represents the standard WGS84 geographic CRS.
#' @export
is_wgs84_wkt <- function(wkt) {
  if (is.null(wkt) || !nzchar(wkt)) return(FALSE)
  resolved <- resolve_crs(wkt)
  if (is.null(resolved)) return(FALSE)
  epsg <- tryCatch(sf::st_crs(resolved)$epsg, error = function(e) NA_integer_)
  !is.na(epsg) && epsg == 4326L
}

#' Strict transformer from one declared CRS to WGS84 longitude/latitude.
new_coordinate_transformer <- function(projection, crs_spec) {
  out <- list(projection = projection, crs_spec = as.character(crs_spec))
  class(out) <- "tethys_coordinate_transformer"
  out
}

#' Build a coordinate transformer from an explicitly declared CRS.
#' @export
build_coordinate_transformer <- function(points, crs = NULL, wkt = NULL,
                                         is_geo = NULL, lon_center = NULL,
                                         lat_center = NULL) {
  spec <- if (!is.null(wkt) && nzchar(trimws(wkt))) as.character(wkt) else crs
  if (is.null(spec) && isTRUE(is_geo)) spec <- "EPSG:4326"
  if (is.null(spec)) {
    stop("A source CRS is required. Supply `crs` or `wkt`; coordinate ranges are not used to infer a coordinate system.",
         call. = FALSE)
  }
  projection <- build_projection(projection = spec, lon_center = lon_center,
                                  lat_center = lat_center)
  if (isTRUE(is_geo) && is_planar(projection)) {
    stop(sprintf("is_geo=true conflicts with the declared projected CRS %s.",
                 deparse(spec)), call. = FALSE)
  }
  if (identical(is_geo, FALSE) && !is_planar(projection)) {
    stop(sprintf("is_geo=false conflicts with the declared geographic CRS %s.",
                 deparse(spec)), call. = FALSE)
  }
  for (pt in points) {
    if (length(pt) < 2L) {
      stop("Every coordinate must contain at least x and y.", call. = FALSE)
    }
  }
  new_coordinate_transformer(projection, as.character(spec))
}

#' Transform a 2D coordinate pair into WGS84 longitude/latitude.
#' @export
transform_point <- function(tf, pt) {
  if (length(pt) < 2L) {
    stop("A coordinate must contain at least x and y.", call. = FALSE)
  }
  xy <- project_inverse(tf$projection, as.numeric(pt[1]), as.numeric(pt[2]))
  c(xy[1, 1], xy[1, 2])
}

#' Transform every vertex of a polygon into WGS84 longitude/latitude.
#' @export
transform_polygon <- function(tf, poly) {
  Filter(Negate(is.null), lapply(poly, function(pt) {
    if (length(pt) >= 2L && !is.na(pt[1]) && !is.na(pt[2])) transform_point(tf, pt)
  }))
}

# -----------------------------------------------------------------------------
# Output reprojection lattice
# -----------------------------------------------------------------------------

#' Cached mapping coordinates for bilinear reprojection to a geographic grid.
new_reprojection_grid <- function(proj, target_lons, target_lats,
                                  extent_x = Inf, extent_y = Inf) {
  tlons <- as.numeric(target_lons)
  tlats <- as.numeric(target_lats)
  nx <- length(tlons); ny <- length(tlats)
  xy <- project_forward(proj, rep(tlons, times = ny), rep(tlats, each = nx))
  x_coords <- matrix(xy[, 1], nrow = nx, ncol = ny)
  y_coords <- matrix(xy[, 2], nrow = nx, ncol = ny)
  hx <- if (is.finite(extent_x) && extent_x > 0) extent_x / 2 else Inf
  hy <- if (is.finite(extent_y) && extent_y > 0) extent_y / 2 else Inf
  in_bounds <- (x_coords >= -hx & x_coords <= hx) &
               (y_coords >= -hy & y_coords <= hy)
  out <- list(projection = proj, target_lons = tlons, target_lats = tlats,
              x_coords = x_coords, y_coords = y_coords,
              in_bounds = in_bounds)
  class(out) <- "tethys_reprojection_grid"
  out
}

.bilinear_axis_brackets <- function(axis_vals, queries, in_bounds) {
  ax <- as.numeric(axis_vals)
  n_ax <- length(ax)
  if (is.unsorted(ax)) {
    stop("Reprojection grid source axis must be sorted in ascending order.",
         call. = FALSE)
  }
  nx <- nrow(queries); ny <- ncol(queries)
  i0 <- matrix(1L, nx, ny); i1 <- matrix(1L, nx, ny); w <- matrix(0.0, nx, ny)
  ax_min <- ax[1]; ax_max <- ax[n_ax]
  for (j in seq_len(ny)) for (i in seq_len(nx)) {
    if (!in_bounds[i, j] || n_ax <= 1L) next
    q <- queries[i, j]
    if (q <= ax_min) {
      i0[i, j] <- 1L; i1[i, j] <- 1L; w[i, j] <- 0.0
    } else if (q >= ax_max) {
      i0[i, j] <- n_ax; i1[i, j] <- n_ax; w[i, j] <- 0.0
    } else {
      idx <- findInterval(q, ax)
      a <- ax[idx]; b <- ax[idx + 1L]
      i0[i, j] <- idx; i1[i, j] <- idx + 1L
      w[i, j] <- if (b == a) 0.0 else (q - a) / (b - a)
    }
  }
  list(i0 = i0, i1 = i1, w = w)
}

#' Reproject a 2D or 3D field onto the geographic grid of `grid_map`.
#' @export
reproject_to_geographic <- function(field, xs, ys, grid_map, fill_value = NA_real_) {
  is_3d <- length(dim(field)) == 3L
  nx <- length(grid_map$target_lons)
  ny <- length(grid_map$target_lats)
  nz <- if (is_3d) dim(field)[3] else 1L
  out <- array(fill_value, dim = c(nx, ny, if (is_3d) nz else 1L))
  bx <- .bilinear_axis_brackets(xs, grid_map$x_coords, grid_map$in_bounds)
  by <- .bilinear_axis_brackets(ys, grid_map$y_coords, grid_map$in_bounds)
  for (k in seq_len(nz)) for (j in seq_len(ny)) for (i in seq_len(nx)) {
    if (!grid_map$in_bounds[i, j]) next
    x0 <- bx$i0[i, j]; x1 <- bx$i1[i, j]
    y0 <- by$i0[i, j]; y1 <- by$i1[i, j]
    tx <- bx$w[i, j]; ty <- by$w[i, j]
    f00 <- field[x0, y0, k]; f10 <- field[x1, y0, k]
    f01 <- field[x0, y1, k]; f11 <- field[x1, y1, k]
    out[i, j, k] <- .bilinear_value(f00, f10, f01, f11, tx, ty, fill_value)
  }
  if (is_3d) out else out[, , 1L]
}

.bilinear_value <- function(f00, f10, f01, f11, tx, ty, fv) {
  if (all(is.finite(c(f00, f10, f01, f11)))) {
    c0 <- f00 + tx * (f10 - f00)
    c1 <- f01 + tx * (f11 - f01)
    return(c0 + ty * (c1 - c0))
  }
  w00 <- if (is.finite(f00)) (1 - tx) * (1 - ty) else 0
  w10 <- if (is.finite(f10)) tx * (1 - ty) else 0
  w01 <- if (is.finite(f01)) (1 - tx) * ty else 0
  w11 <- if (is.finite(f11)) tx * ty else 0
  wsum <- w00 + w10 + w01 + w11
  if (wsum > 0) {
    s <- (if (w00 > 0) w00 * f00 else 0) + (if (w10 > 0) w10 * f10 else 0) +
         (if (w01 > 0) w01 * f01 else 0) + (if (w11 > 0) w11 * f11 else 0)
    return(s / wsum)
  }
  fv
}
