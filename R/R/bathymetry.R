# =============================================================================
# bathymetry.R
#
# Bathymetric smoothing, bivariate interpolation, and marine grid-cell
# extraction. Port of Tethys/src/core/bathy.jl.
# =============================================================================

#' Iterative weighted smoothing of a 2D elevation field.
#'
#' Interior cells are relaxed toward a 3x3 wet-cell weighted mean; land cells
#' (elevation >= 0) and boundaries are left unchanged. Optional `h_min` and
#' `h_max` bound the water-column depth.
#' @export
smooth_bathymetry <- function(field, passes = 4L, alpha = 0.5, h_min = 0,
                              h_max = 0) {
  smoothed <- matrix(as.numeric(field), nrow = nrow(field))
  n_lon <- nrow(smoothed); n_lat <- ncol(smoothed)
  if (n_lon < 3L || n_lat < 3L) return(smoothed)
  is_land <- smoothed >= 0
  for (pass in seq_len(passes)) {
    nxt <- smoothed
    for (j in 2:(n_lat - 1L)) for (i in 2:(n_lon - 1L)) {
      if (is_land[i, j]) next
      w_sum <- 4.0 * smoothed[i, j]
      w_tot <- 4.0
      for (jj in (j - 1L):(j + 1L)) for (ii in (i - 1L):(i + 1L)) {
        if (ii == i && jj == j) next
        if (!is_land[ii, jj]) { w_sum <- w_sum + smoothed[ii, jj]; w_tot <- w_tot + 1.0 }
      }
      wet_mean <- w_sum / w_tot
      nxt[i, j] <- (1.0 - alpha) * smoothed[i, j] + alpha * wet_mean
    }
    smoothed <- nxt
  }
  smoothed <- if (h_min > 0) {
    ifelse(!is_land & smoothed < 0, pmin(smoothed, -as.numeric(h_min)),
           ifelse(is_land, 0.0, smoothed))
  } else {
    ifelse(is_land, 0.0, smoothed)
  }
  if (h_max > 0) {
    smoothed <- ifelse(!is_land & smoothed < -as.numeric(h_max),
                       -as.numeric(h_max), smoothed)
  }
  smoothed
}

#' Build a continuous `(lon, lat) -> elevation` interpolator.
#' @export
get_bathymetry_interpolator <- function(x, ...) UseMethod("get_bathymetry_interpolator")

#' @export
get_bathymetry_interpolator.default <- function(x, lon, lat, ...) {
  elevation <- matrix(as.numeric(x), nrow = nrow(x))
  lons <- as.numeric(lon)
  lats <- as.numeric(lat)
  if (!identical(dim(elevation), c(length(lons), length(lats)))) {
    stop(sprintf("Elevation grid dimensions (%s) must match coordinate lengths (%d, %d).",
                 paste(dim(x), collapse = ", "), length(lons), length(lats)),
         call. = FALSE)
  }
  force(lons); force(lats); force(elevation)
  function(lon, lat) {
    bx <- .axis_bracket(lons, lon)
    by <- .axis_bracket(lats, lat)
    .bilinear_sample(elevation, bx[1], bx[2], by[1], by[2], bx[3], by[3])
  }
}

#' @export
get_bathymetry_interpolator.tethys_dataset <- function(x, varname = "elevation", ...) {
  elev_var <- if (!is.null(x$variables[[varname]])) varname else
    variables_like(x, c("elevation", "altitude", "z", "topo", "bedrock_altitude"))$name
  elev_ga <- x$variables[[elev_var]]
  lons <- axis(x, "lon")$values
  lats <- axis(x, "lat")$values
  permutation <- dim_permutation(elev_ga$dims, "lon", "lat")
  elevation <- matrix(as.numeric(elev_ga$data), nrow = dim(elev_ga$data)[1])
  if (length(lons) != dim(elevation)[permutation[1]]) {
    stop(sprintf("Variable %s has size (%s) but longitude axis has %d elements.",
                 elev_var, paste(dim(elevation), collapse = ", "), length(lons)),
         call. = FALSE)
  }
  if (length(lats) != dim(elevation)[permutation[2]]) {
    stop(sprintf("Variable %s has size (%s) but latitude axis has %d elements.",
                 elev_var, paste(dim(elevation), collapse = ", "), length(lats)),
         call. = FALSE)
  }
  get_bathymetry_interpolator(aperm(elevation, permutation), lons, lats)
}

.exclude_land <- function(mask, lons, lats, coastlines) {
  idx_ge <- function(v, ax) { w <- which(ax >= v); if (length(w)) w[1] else length(ax) + 1L }
  idx_le <- function(v, ax) { w <- which(ax <= v); if (length(w)) w[length(w)] else 0L }
  for (poly in coastlines) {
    n <- length(poly$lons)
    if (n < 3L || !(poly$lons[1] == poly$lons[n] && poly$lats[1] == poly$lats[n])) next
    i0 <- max(1L, idx_ge(min(poly$lons), lons))
    i1 <- min(length(lons), idx_le(max(poly$lons), lons))
    j0 <- max(1L, idx_ge(min(poly$lats), lats))
    j1 <- min(length(lats), idx_le(max(poly$lats), lats))
    if (i1 < i0 || j1 < j0) next
    for (j in j0:j1) for (i in i0:i1) {
      if (mask[j, i] && point_in_polygon(lons[i], lats[j], poly$lons, poly$lats)) {
        mask[j, i] <- FALSE
      }
    }
  }
  mask
}

#' Extract submerged marine grid cells from a bathymetric dataset.
#'
#' Returns `mask` (dims `(lat, lon)`), `indices` (two-column matrix of
#' `(lat_index, lon_index)`), and the corresponding `elevation`, `lons`, `lats`.
#' @export
extract_marine_cells <- function(ds, elevation_var = "elevation",
                                 min_seabed_depth = 0, coastlines = NULL) {
  ga <- ds$variables[[elevation_var]]
  if (is.null(ga)) {
    stop(sprintf("Dataset has no variable '%s'.", elevation_var), call. = FALSE)
  }
  elev <- matrix(as.numeric(ga$data), nrow = dim(ga$data)[1])
  pos <- dim_permutation(ga$dims, "lat", "lon")
  if (length(dim(elev)) != 2L || length(unique(pos)) != 2L ||
      !identical(sort(pos), seq_len(length(dim(elev))))) {
    stop(sprintf("Variable %s must be a 2D field spanning lon and lat.",
                 elevation_var), call. = FALSE)
  }
  lons <- axis(ds, "lon")$values
  lats <- axis(ds, "lat")$values
  if (length(lons) != dim(elev)[pos[2]] || length(lats) != dim(elev)[pos[1]]) {
    stop(sprintf("Variable %s dimensions (%s) do not match axis lengths: lon has %d, lat has %d.",
                 elevation_var, paste(dim(elev), collapse = ", "), length(lons),
                 length(lats)), call. = FALSE)
  }
  elev_t <- aperm(elev, pos)
  p_lon <- order(lons); p_lat <- order(lats)
  lons <- lons[p_lon]; lats <- lats[p_lat]
  elev_t <- elev_t[p_lat, p_lon, drop = FALSE]

  mask <- elev_t <= -max(0, as.numeric(min_seabed_depth))
  if (!is.null(coastlines)) mask <- .exclude_land(mask, lons, lats, coastlines)

  n_lon <- length(lons); n_lat <- length(lats)
  idx <- matrix(integer(0), ncol = 2)
  marine_elev <- numeric(); marine_lons <- numeric(); marine_lats <- numeric()
  for (j in seq_len(n_lat)) for (i in seq_len(n_lon)) {
    if (mask[j, i]) {
      idx <- rbind(idx, c(j, i))
      marine_elev <- c(marine_elev, elev_t[j, i])
      marine_lons <- c(marine_lons, lons[i])
      marine_lats <- c(marine_lats, lats[j])
    }
  }
  list(mask = mask, indices = idx, elevation = marine_elev,
       lons = marine_lons, lats = marine_lats)
}

.axis_spacing <- function(coords) {
  if (length(coords) < 2L) return(1.0)
  gaps <- abs(diff(sort(coords)))
  gaps <- gaps[gaps > 0]
  if (length(gaps) == 0L) 1.0 else min(gaps)
}

#' Sample marine locations weighted by absolute bathymetric depth.
#' @export
sample_marine_cells <- function(n_samples, bathymetry_ds, elevation_var = "elevation",
                                min_seabed_depth = 0, jitter_scale = 0.5,
                                coastlines = NULL) {
  marine <- extract_marine_cells(
    bathymetry_ds, elevation_var = elevation_var,
    min_seabed_depth = min_seabed_depth, coastlines = coastlines
  )
  if (nrow(marine$indices) == 0L) {
    stop(sprintf("No marine cells found matching elevation variable '%s' and minimum depth threshold %s m.",
                 elevation_var, min_seabed_depth), call. = FALSE)
  }
  weights <- abs(marine$elevation)
  weights_sum <- sum(weights)
  if (weights_sum == 0) { weights <- rep(1, length(weights)); weights_sum <- length(weights) }
  cum_weights <- cumsum(weights / weights_sum)
  d_lon <- .axis_spacing(marine$lons)
  d_lat <- .axis_spacing(marine$lats)
  n_cells <- length(marine$elevation)
  lons_out <- numeric(n_samples); lats_out <- numeric(n_samples)
  depths_out <- numeric(n_samples)
  for (s in seq_len(n_samples)) {
    u <- stats::runif(1)
    hits <- which(cum_weights >= u)
    idx <- if (length(hits)) hits[1] else length(cum_weights)
    if (idx < 1L || idx > n_cells) {
      stop(sprintf("Sampled linear index %d is outside valid range [1, %d].",
                   idx, n_cells), call. = FALSE)
    }
    lons_out[s] <- marine$lons[idx] + (2 * stats::runif(1) - 1) * 0.5 * jitter_scale * d_lon
    lats_out[s] <- marine$lats[idx] + (2 * stats::runif(1) - 1) * 0.5 * jitter_scale * d_lat
    depths_out[s] <- marine$elevation[idx]
  }
  list(lons = lons_out, lats = lats_out, depths = depths_out)
}
