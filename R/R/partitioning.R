# =============================================================================
# partitioning.R
#
# Coordinate-column resolvers, temporal discretization, spatial block
# cross-validation, and local KDE. Port of Tethys/src/partitioning/
# {columns.jl,temporal.jl}. The remaining partitioning modules are tracked in
# PORTING.md.
# =============================================================================

STANDARD_SPATIAL_COORDINATE_PAIRS <- list(
  c("s_x", "s_y"), c("plon", "plat"), c("lon", "lat"),
  c("longitude", "latitude"), c("easting", "northing"), c("x", "y"),
  c("coord_x", "coord_y"), c("coords_x", "coords_y"),
  c("spatial_x", "spatial_y"), c("s1", "s2")
)

STANDARD_TEMPORAL_CANDIDATES <- c(
  "t_idx", "year", "time", "timestamp", "date", "datetime", "t", "day",
  "week", "month", "hour", "step"
)

.has_col <- function(df, name) {
  name %in% names(df)
}

#' Resolve 2D spatial coordinate column names in a table-like object.
#'
#' Explicit `x`/`y` names are validated; otherwise the first matching pair from
#' `STANDARD_SPATIAL_COORDINATE_PAIRS` is used. With `allow_nothing = TRUE` an
#' unresolved pair returns `NULL` instead of raising.
#' @export
.detect_xy_columns <- function(df, x = NULL, y = NULL, allow_nothing = FALSE) {
  if (!is.null(x) && !is.null(y)) {
    if (!.has_col(df, x)) {
      if (allow_nothing) return(NULL)
      stop(sprintf("Specified coordinate column x=%s not found in data: %s.",
                   x, paste(names(df), collapse = ", ")), call. = FALSE)
    }
    if (!.has_col(df, y)) {
      if (allow_nothing) return(NULL)
      stop(sprintf("Specified coordinate column y=%s not found in data: %s.",
                   y, paste(names(df), collapse = ", ")), call. = FALSE)
    }
    return(c(x, y))
  }
  if (!is.null(x)) {
    if (!.has_col(df, x)) {
      if (allow_nothing) return(NULL)
      stop(sprintf("Specified coordinate column x=%s not found in data.",
                   x), call. = FALSE)
    }
    for (pair in STANDARD_SPATIAL_COORDINATE_PAIRS) {
      if (pair[1] == x && .has_col(df, pair[2])) return(c(x, pair[2]))
      if (pair[2] == x && .has_col(df, pair[1])) return(c(pair[1], x))
    }
    for (cand in c("s_y", "northing", "lat", "latitude", "y", "plat", "coords_y")) {
      if (.has_col(df, cand) && cand != x) return(c(x, cand))
    }
    if (allow_nothing) return(NULL)
    stop(sprintf("Coordinate column x=%s found, but could not detect matching y coordinate column.", x),
         call. = FALSE)
  }
  if (!is.null(y)) {
    if (!.has_col(df, y)) {
      if (allow_nothing) return(NULL)
      stop(sprintf("Specified coordinate column y=%s not found in data.", y),
           call. = FALSE)
    }
    for (pair in STANDARD_SPATIAL_COORDINATE_PAIRS) {
      if (pair[2] == y && .has_col(df, pair[1])) return(c(pair[1], y))
      if (pair[1] == y && .has_col(df, pair[2])) return(c(pair[2], y))
    }
    for (cand in c("s_x", "plon", "lon", "longitude", "easting", "x", "coords_x")) {
      if (.has_col(df, cand) && cand != y) return(c(cand, y))
    }
    if (allow_nothing) return(NULL)
    stop(sprintf("Coordinate column y=%s found, but could not detect matching x coordinate column.", y),
         call. = FALSE)
  }
  for (pair in STANDARD_SPATIAL_COORDINATE_PAIRS) {
    if (.has_col(df, pair[1]) && .has_col(df, pair[2])) return(pair)
  }
  if (allow_nothing) return(NULL)
  stop(sprintf("Could not automatically detect spatial coordinate columns in dataset. Available columns: %s. Please specify coordinate columns explicitly (e.g., x=\"lon\", y=\"lat\").",
               paste(names(df), collapse = ", ")), call. = FALSE)
}

#' Resolve a temporal index or date column.
#' @export
.detect_time_column <- function(df, time_var = NULL, allow_nothing = FALSE) {
  if (!is.null(time_var)) {
    if (!.has_col(df, time_var)) {
      if (allow_nothing) return(NULL)
      stop(sprintf("Specified temporal column time_var=%s not found in data: %s.",
                   time_var, paste(names(df), collapse = ", ")), call. = FALSE)
    }
    return(time_var)
  }
  for (cand in STANDARD_TEMPORAL_CANDIDATES) {
    if (.has_col(df, cand)) return(cand)
  }
  if (allow_nothing) return(NULL)
  stop(sprintf("Could not automatically detect temporal column in dataset. Available columns: %s. Please specify temporal column explicitly (e.g., time_var=\"year\").",
               paste(names(df), collapse = ", ")), call. = FALSE)
}

# -----------------------------------------------------------------------------
# Discretization
# -----------------------------------------------------------------------------

#' Discretize a continuous variable into `N_cat` bins.
#'
#' Methods: `quantile`, `regular`, `quantile_regular`, `kmeans`, `jenks`,
#' `provided`. Returns a list with `idx`, `brks`, `mids`, and `N_cat`.
#' @export
discretize_data <- function(X, method = "quantile", N_cat = 9L, brks = NULL,
                            probs = NULL, dx = NULL, minv = NULL, maxv = NULL,
                            quantile_bounds = c(0.025, 0.975)) {
  X <- as.numeric(X)
  if (method == "quantile") {
    probs <- if (is.null(probs)) seq(0, 1, length.out = N_cat + 1L) else probs
    brks <- as.numeric(stats::quantile(X, probs, na.rm = TRUE))
    brks[length(brks)] <- brks[length(brks)] + 1e-6
  } else if (method == "regular") {
    minv <- if (is.null(minv)) min(X, na.rm = TRUE) else minv
    maxv <- if (is.null(maxv)) max(X, na.rm = TRUE) else maxv
    dx <- if (is.null(dx)) (maxv - minv) / N_cat else dx
    brks <- seq(minv, maxv, by = dx)
    N_cat <- length(brks) - 1L
  } else if (method == "quantile_regular") {
    q <- as.numeric(stats::quantile(X, quantile_bounds, na.rm = TRUE))
    brks <- seq(q[1], q[2], length.out = N_cat + 1L)
  } else if (method == "kmeans") {
    km <- stats::kmeans(matrix(X, nrow = 1L), centers = N_cat)
    centers <- sort(as.numeric(km$centers))
    brks <- c(min(X), (centers[-length(centers)] + centers[-1]) / 2, max(X))
    N_cat <- length(brks) - 1L
  } else if (method == "jenks") {
    brks <- .jenks_breaks(X, N_cat)
  } else if (method == "provided") {
    if (is.null(brks)) {
      stop("Method 'provided' requires the 'brks' argument.", call. = FALSE)
    }
    N_cat <- length(brks) - 1L
  } else {
    stop(sprintf("Discretization method '%s' not recognized.", method),
         call. = FALSE)
  }

  get_idx <- function(x, breaks, n_categories) {
    if (!(breaks[1] <= x && x <= breaks[length(breaks)])) {
      stop(sprintf("Value %s is outside discretization breaks [%s, %s].",
                   x, breaks[1], breaks[length(breaks)]), call. = FALSE)
    }
    if (x == breaks[length(breaks)]) n_categories else findInterval(x, breaks)
  }
  idx <- vapply(X, get_idx, integer(1), breaks = brks, n_categories = N_cat)
  mids <- brks[-length(brks)] + diff(brks) / 2
  list(idx = idx, brks = as.numeric(brks), mids = mids, N_cat = N_cat)
}

.jenks_breaks <- function(data, n_classes) {
  s_data <- sort(as.numeric(data))
  n_data <- length(s_data)
  lower <- matrix(0, n_data, n_classes)
  variance <- matrix(0, n_data, n_classes)
  for (i in seq_len(n_data)) {
    lower[i, 1] <- 1
    variance[i, 1] <- sum((s_data[1:i] - mean(s_data[1:i]))^2)
  }
  for (k in 2:n_classes) {
    for (i in k:n_data) {
      min_variance <- Inf
      best_break <- 0
      for (j in k:i) {
        ssd <- sum((s_data[j:i] - mean(s_data[j:i]))^2)
        total <- ssd + variance[j - 1, k - 1]
        if (total < min_variance) {
          min_variance <- total
          best_break <- j
        }
      }
      lower[i, k] <- best_break
      variance[i, k] <- min_variance
    }
  }
  breaks <- numeric(n_classes + 1)
  breaks[n_classes + 1] <- s_data[n_data]
  breaks[1] <- s_data[1]
  nd <- n_data
  for (k in n_classes:2) {
    bi <- as.integer(lower[nd, k])
    breaks[k] <- s_data[bi]
    nd <- bi - 1
  }
  breaks
}

#' Discretize a time vector into categorical unit indices.
#'
#' Numeric vectors default to `quantile_regular` (or `unique` for integers);
#' non-numeric identifiers use their sorted unique values.
#' @export
assign_time_units <- function(t_v, time_method = NULL, t_N = NULL, u_N = NULL, ...) {
  is_numeric <- is.numeric(t_v)
  is_integer <- is_numeric && all(is.finite(t_v)) && all(t_v == round(t_v))
  method <- if (!is.null(time_method)) time_method else
    if (!is_numeric || is_integer) "unique" else "quantile_regular"

  if (method == "unique") {
    unique_times <- sort(unique(t_v))
    n_cat <- length(unique_times)
    brks <- if (is_integer) {
      if (n_cat > 1L) {
        c(unique_times[1] - 0.5,
          (unique_times[-n_cat] + unique_times[-1]) / 2,
          unique_times[n_cat] + 0.5)
      } else if (n_cat == 1L) {
        c(unique_times[1] - 0.5, unique_times[1] + 0.5)
      } else numeric(0)
    } else {
      seq_len(n_cat + 1L)
    }
    idx <- match(t_v, unique_times)
    return(list(idx = idx, brks = brks, mids = unique_times, N_cat = n_cat))
  }

  local_t_N <- if (!is.null(t_N)) t_N else if (!is.null(u_N)) u_N else 10L
  discretize_data(t_v, method = method, N_cat = local_t_N, ...)
}

#' Spatial block cross-validation fold assignments.
#' @export
spatial_block_cv <- function(s_x, s_y = NULL, n_folds = 5L, method = "kmeans") {
  if (is.list(s_x) || (is.null(s_y) && is.matrix(s_x))) {
    coords <- s_x
    s_x <- vapply(coords, function(p) p[1], numeric(1))
    s_y <- vapply(coords, function(p) p[2], numeric(1))
  }
  n <- length(s_x)
  if (n == 0L) return(integer(0))
  if (n < n_folds) return(seq_len(n))
  if (method == "kmeans") {
    pts <- cbind(as.numeric(s_x), as.numeric(s_y))
    return(as.integer(stats::kmeans(pts, centers = n_folds)$cluster))
  }
  if (method == "grid") {
    xr <- range(s_x); yr <- range(s_y)
    side <- ceiling(sqrt(n_folds))
    x_bins <- seq(xr[1], xr[2], length.out = side + 1L)
    y_bins <- seq(yr[1], yr[2], length.out = side + 1L)
    folds <- integer(n)
    for (i in seq_len(n)) {
      bx <- if (s_x[i] == xr[2]) side else findInterval(s_x[i], x_bins)
      by <- if (s_y[i] == yr[2]) side else findInterval(s_y[i], y_bins)
      cell_id <- (by - 1L) * side + bx
      folds[i] <- ((cell_id - 1L) %% n_folds) + 1L
    }
    return(folds)
  }
  stop(sprintf("Unknown spatial block CV method: %s. Choose kmeans or grid.", method),
       call. = FALSE)
}

#' 2D Gaussian KDE on a regular grid for one time slice.
#' @export
estimate_local_kde_with_extrapolation <- function(s_coord_tuple, t_idx,
                                                  target_ts, grid_res = 600L,
                                                  sd_extension_factor = 0.25) {
  filtered <- s_coord_tuple[which(t_idx == target_ts)]
  if (length(filtered) == 0L) {
    stop(sprintf("No points found for target time slice %s.", target_ts),
         call. = FALSE)
  }
  xs <- vapply(filtered, function(p) p[1], numeric(1))
  ys <- vapply(filtered, function(p) p[2], numeric(1))
  bw_x <- max(stats::sd(xs) * sd_extension_factor, 1e-4)
  bw_y <- max(stats::sd(ys) * sd_extension_factor, 1e-4)
  x_grid <- seq(min(xs) - bw_x, max(xs) + bw_x, length.out = grid_res)
  y_grid <- seq(min(ys) - bw_y, max(ys) + bw_y, length.out = grid_res)
  intensity <- matrix(0.0, grid_res, grid_res)
  for (i in seq_len(grid_res)) {
    for (j in seq_len(grid_res)) {
      dx <- (x_grid[i] - xs) / bw_x
      dy <- (y_grid[j] - ys) / bw_y
      intensity[i, j] <- sum(exp(-0.5 * (dx^2 + dy^2)))
    }
  }
  intensity <- intensity / max(sum(intensity), 1e-9)
  list(x = x_grid, y = y_grid, intensity = intensity)
}
