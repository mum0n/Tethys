# =============================================================================
# operations.R
#
# Generic backend-agnostic operations on a TethysDataset: slicing, point value
# queries, indexing, joining, regridding, aggregation, and summary statistics.
# Port of Tethys/src/core/operations.jl.
# =============================================================================

# -----------------------------------------------------------------------------
# Dimension selection contract
# -----------------------------------------------------------------------------

# Resolve every keyword selection to indices against the dataset coordinates.
# A two-element numeric vector is treated as a (min, max) range; wrap it in
# I() to request two exact coordinate values instead.
.parse_dim_specs <- function(ds, selections) {
  bounded <- list()
  dropped <- list()
  if (length(selections) > 0L &&
      (is.null(names(selections)) || any(!nzchar(names(selections))))) {
    stop("slice selections must be named by dimension.", call. = FALSE)
  }
  for (k in names(selections)) {
    name <- standardize_dimension_name(k)
    if (is.null(ds$coords[[name]])) {
      stop(sprintf("Dataset has no coordinate for dimension %s. Available dimensions: %s.",
                   name, paste(sort(names(ds$dims)), collapse = ", ")), call. = FALSE)
    }
    cvals <- as.numeric(as.vector(ds$coords[[name]]$data))
    if (length(cvals) == 0L) {
      stop(sprintf("Dimension %s has no coordinate values to select from.", name),
           call. = FALSE)
    }
    v <- selections[[k]]
    if (is.numeric(v) && length(v) == 2L && !inherits(v, "AsIs")) {
      bounded[[name]] <- list(indices = slice_indices(cvals, as.numeric(v)))
    } else if (is.numeric(v) && length(v) > 1L) {
      bounded[[name]] <- list(indices = vapply(
        as.numeric(v), function(x) find_coord_indices(cvals, x), integer(1)))
    } else if (is.numeric(v) && length(v) == 1L) {
      i <- find_coord_indices(cvals, as.numeric(v))
      dropped[[name]] <- list(index = i, value = cvals[i])
    } else {
      stop(sprintf(
        "Invalid selection for %s: expected (min, max), a vector of values, or a single number, got %s.",
        name, class(v)[1]), call. = FALSE)
    }
  }
  list(bounded = bounded, dropped = dropped)
}

.with_new_coords <- function(dim, coords) {
  dim$size <- length(coords)
  dim$coords <- as.numeric(coords)
  dim
}

# Index one variable by the parsed selections, dropping selected dimensions.
.apply_selection <- function(ga, bounded, dropped) {
  nd <- length(ga$dims)
  inds <- vector("list", nd)
  dims <- list()
  dropped_axes <- integer()
  for (k in seq_len(nd)) {
    d <- ga$dims[[k]]
    key <- standardize_dimension_name(d$name)
    if (!is.null(bounded[[key]])) {
      inds[[k]] <- bounded[[key]]$indices
      coords <- if (is.null(d$coords)) numeric(0) else d$coords[bounded[[key]]$indices]
      dims[[length(dims) + 1L]] <- .with_new_coords(d, coords)
    } else if (!is.null(dropped[[key]])) {
      inds[[k]] <- dropped[[key]]$index
      dropped_axes <- c(dropped_axes, k)
    } else {
      inds[[k]] <- seq_len(dim(ga$data)[k])
      dims[[length(dims) + 1L]] <- d
    }
  }
  data <- do.call(`[`, c(list(ga$data), inds, list(drop = FALSE)))
  shape <- dim(data)
  desired <- if (length(dropped_axes)) shape[-dropped_axes] else shape
  data <- if (length(desired) == 0L) as.vector(data)[1] else
    array(as.vector(data), dim = desired)
  list(data = data, dims = dims)
}

#' Slice a dataset by coordinate range, coordinate list, or single value.
#'
#' @param ds A `tethys_dataset`.
#' @param ... Per-dimension selections: `dim = c(lo, hi)` for a range,
#'   `dim = c(v1, v2, ...)` (or `I(c(v1, v2))` for exactly two values) for
#'   nearest-index selection, or `dim = v` for a nearest index that drops the
#'   dimension. Unnamed dimensions are returned whole.
#' @return A sliced `tethys_dataset`.
#' @export
slice <- function(ds, ...) {
  parsed <- .parse_dim_specs(ds, list(...))
  bounded <- parsed$bounded
  dropped <- parsed$dropped

  new_vars <- list()
  for (name in names(ds$variables)) {
    ga <- ds$variables[[name]]
    sel <- .apply_selection(ga, bounded, dropped)
    new_vars[[name]] <- new_tethys_array(sel$data, sel$dims, ga$crs, ga$attrs)
  }

  new_coords <- list()
  new_dims <- list()
  for (dim_name in names(ds$coords)) {
    ga <- ds$coords[[dim_name]]
    key <- standardize_dimension_name(dim_name)
    if (!is.null(bounded[[key]])) {
      nc <- as.vector(ga$data)[bounded[[key]]$indices]
      d <- .with_new_coords(ga$dims[[1L]], nc)
      new_coords[[dim_name]] <- new_tethys_array(nc, list(d), ga$crs, ga$attrs)
      new_dims[[dim_name]] <- d
    } else if (!is.null(dropped[[key]])) {
      next
    } else {
      new_coords[[dim_name]] <- ga
      new_dims[[dim_name]] <- if (!is.null(ds$dims[[dim_name]])) ds$dims[[dim_name]] else
        ga$dims[[1L]]
    }
  }

  attrs <- ds$attrs
  if (length(dropped) > 0L) {
    selections <- if (!is.null(attrs[["selections"]])) attrs[["selections"]] else list()
    for (dim_name in names(dropped)) {
      selections[[dim_name]] <- dropped[[dim_name]]$value
    }
    attrs[["selections"]] <- selections
  }

  new_tethys_dataset(new_vars, new_coords, new_dims, ds$crs, attrs, ds$backend,
                     ds$source)
}

# -----------------------------------------------------------------------------
# Point value queries
# -----------------------------------------------------------------------------

#' Query variable values at specific coordinate points.
#'
#' @param ds Source dataset.
#' @param varnames Character vector of variables to query.
#' @param ... Coordinate points as named numeric values or vectors.
#' @return Named list mapping variable name to a scalar or array.
#' @export
values_at <- function(ds, varnames, ...) {
  selections <- list(...)
  if (length(selections) == 0L) {
    stop("values_at requires at least one coordinate keyword, for example lon = -64.0, lat = 44.0.",
         call. = FALSE)
  }
  lens <- integer()
  for (v in selections) {
    if (is.numeric(v) && length(v) > 1L) lens <- c(lens, length(v))
  }
  if (length(unique(lens)) > 1L) {
    stop(sprintf("Point selections must have matching lengths, got [%s]. Query one dimension of values at a time, or call slice for a box.",
                 paste(lens, collapse = ", ")), call. = FALSE)
  }
  ds_sel <- do.call(slice, c(list(ds), selections))
  result <- list()
  for (name in varnames) {
    if (is.null(ds_sel$variables[[name]])) {
      stop(sprintf("undefined variable '%s'", name), call. = FALSE)
    }
    data <- ds_sel$variables[[name]]$data
    result[[name]] <- if (is.null(dim(data))) as.vector(data) else data
  }
  result
}

# -----------------------------------------------------------------------------
# Indexing
# -----------------------------------------------------------------------------

#' Build a coordinate index for fast spatial/temporal queries.
#' @export
build_index <- function(ds, spatial = TRUE, temporal = TRUE) {
  coords <- list()
  wanted <- c(if (spatial) c("lon", "lat", "depth"), if (temporal) "time")
  for (dim_name in wanted) {
    if (!is.null(ds$coords[[dim_name]])) {
      coords[[dim_name]] <- as.numeric(as.vector(ds$coords[[dim_name]]$data))
    }
  }
  out <- list(coords = coords, bbox = bounding_box(ds))
  class(out) <- "tethys_index"
  out
}

# -----------------------------------------------------------------------------
# Joining
# -----------------------------------------------------------------------------

#' Name of the dimension on `axis`, or `dim{axis}` when unnamed.
#' @export
dimension_name <- function(ga, axis) {
  if (is.null(ga$dims) || length(ga$dims) < axis) return(paste0("dim", axis))
  ga$dims[[axis]]$name
}

.shared_dims <- function(dss) {
  if (length(dss) == 0L) return(character())
  Reduce(intersect, lapply(dss, function(ds) names(ds$dims)))
}

#' @export
.intersect_sorted <- function(...) {
  vs <- list(...)
  if (length(vs) == 0L) return(numeric(0))
  sort(Reduce(intersect, vs))
}

#' @export
.union_sorted <- function(...) {
  vs <- list(...)
  if (length(vs) == 0L) return(numeric(0))
  sort(unique(unlist(vs)))
}

#' Join datasets along shared coordinate dimensions.
#'
#' Coordinates are matched exactly; missing values for `:outer`, `:left`, and
#' `:right` joins are filled with `NaN`. Variable names must be unique across
#' the joined datasets.
#' @export
join_datasets <- function(dss, on, how = "inner") {
  if (length(dss) < 2L) stop("join_datasets requires at least 2 datasets", call. = FALSE)
  if (!how %in% c("inner", "outer", "left", "right")) {
    stop(sprintf("Unknown join type: %s (expected inner, outer, left, or right).", how),
         call. = FALSE)
  }
  if (length(on) == 0L) {
    stop(sprintf("Join on no dimension: name the dimensions explicitly, for example on = c(\"time\"). Dimensions shared by all datasets: [%s].",
                 paste(.shared_dims(dss), collapse = ", ")), call. = FALSE)
  }

  origin <- list()
  for (i in seq_along(dss)) {
    for (name in names(dss[[i]]$variables)) {
      if (!is.null(origin[[name]])) {
        stop(sprintf("Variable '%s' occurs in datasets %d and %d; rename the variables before joining.",
                     name, origin[[name]], i), call. = FALSE)
      }
      origin[[name]] <- i
    }
  }

  target <- list()
  for (dim_name in on) {
    for (i in seq_along(dss)) {
      if (is.null(dss[[i]]$coords[[dim_name]])) {
        stop(sprintf("Dataset %d has no coordinate for %s, so the datasets cannot be joined on it.",
                     i, dim_name), call. = FALSE)
      }
    }
    allvecs <- lapply(dss, function(ds) as.numeric(as.vector(ds$coords[[dim_name]]$data)))
    target[[dim_name]] <- switch(how,
      inner = .intersect_sorted(allvecs),
      outer = .union_sorted(allvecs),
      left  = sort(allvecs[[1]]),
      right = sort(allvecs[[length(allvecs)]])
    )
    if (length(target[[dim_name]]) == 0L) {
      stop(sprintf("Joining on %s with how = %s leaves no coordinate values.",
                   dim_name, how), call. = FALSE)
    }
  }

  all_vars <- list()
  all_coords <- list()
  all_dims <- list()

  for (dim_name in on) {
    ref <- dss[[which.max(vapply(dss, function(ds) !is.null(ds$coords[[dim_name]]),
                                logical(1)))]]
    ref_ga <- ref$coords[[dim_name]]
    d <- .with_new_coords(ref_ga$dims[[1L]], target[[dim_name]])
    all_coords[[dim_name]] <- new_tethys_array(target[[dim_name]], list(d),
                                               ref_ga$crs, ref_ga$attrs)
    all_dims[[dim_name]] <- d
  }

  for (ds in dss) {
    for (dim_name in names(ds$dims)) {
      if (!is.null(all_dims[[dim_name]])) next
      all_dims[[dim_name]] <- ds$dims[[dim_name]]
      if (!is.null(ds$coords[[dim_name]])) {
        all_coords[[dim_name]] <- ds$coords[[dim_name]]
      } else if (!is.null(dss[[1]]$coords[[dim_name]])) {
        all_coords[[dim_name]] <- dss[[1]]$coords[[dim_name]]
      }
    }
  }

  for (ds in dss) {
    for (name in names(ds$variables)) {
      ga <- ds$variables[[name]]
      gathered <- .gather_to_target(ga, target, on, ds)
      all_vars[[name]] <- new_tethys_array(gathered$data, gathered$dims,
                                          ga$crs, ga$attrs)
    }
  }

  attrs <- dss[[1]]$attrs
  for (i in seq_along(dss)[-1]) attrs <- utils::modifyList(attrs, dss[[i]]$attrs)
  attrs[["joined_from"]] <- vapply(dss, function(ds) ds$source, character(1))

  new_tethys_dataset(all_vars, all_coords, all_dims, dss[[1]]$crs, attrs,
                     dss[[1]]$backend,
                     paste(vapply(dss, function(ds) ds$source, character(1)),
                           collapse = "+"))
}

.gather_to_target <- function(ga, target, on, source) {
  nd <- length(ga$dims)
  inds <- vector("list", nd)
  dims <- list()
  gaps <- list()
  for (d in seq_len(nd)) {
    name <- dimension_name(ga, d)
    if (name %in% on) {
      src_ga <- source$coords[[name]]
      if (is.null(src_ga)) {
        stop(sprintf("Variable spans %s, which is a join dimension, but its dataset has no %s coordinate.",
                     name, name), call. = FALSE)
      }
      src <- as.numeric(as.vector(src_ga$data))
      tc <- target[[name]]
      lookup <- match(tc, src)
      found <- !is.na(lookup)
      inds[[d]] <- ifelse(is.na(lookup), 1L, lookup)
      gaps[[name]] <- found
      dims[[length(dims) + 1L]] <- .with_new_coords(ga$dims[[d]], tc)
    } else {
      inds[[d]] <- seq_len(dim(ga$data)[d])
      dims[[length(dims) + 1L]] <- ga$dims[[d]]
    }
  }
  data <- do.call(`[`, c(list(ga$data), inds, list(drop = FALSE)))
  for (name in names(gaps)) {
    if (!all(gaps[[name]])) {
      axis_pos <- which(vapply(seq_len(nd), function(d) dimension_name(ga, d) == name,
                               logical(1)))[1]
      data <- .fill_missing_axis(data, axis_pos, gaps[[name]])
    }
  }
  list(data = data, dims = dims)
}

.fill_missing_axis <- function(data, axis, found) {
  out <- data
  storage.mode(out) <- "double"
  idx <- rep(list(TRUE), length(dim(out)))
  idx[[axis]] <- which(!found)
  do.call(`[<-`, c(list(out), idx, list(value = NaN)))
}

# -----------------------------------------------------------------------------
# Regridding
# -----------------------------------------------------------------------------

#' Regrid a dataset onto a target grid.
#' @export
regrid <- function(ds, target, method = "bilinear", vars = character()) {
  if (!method %in% c("bilinear", "nearest")) {
    stop(sprintf("Unsupported regrid method '%s'; choose bilinear or nearest.",
                 method), call. = FALSE)
  }
  if (length(vars) == 0L) vars <- names(ds$variables)

  target_coords <- list()
  for (name in names(target$coords)) {
    canonical <- standardize_dimension_name(name)
    if (!canonical %in% c("lon", "lat", "depth", "time")) next
    target_coords[[canonical]] <- as.numeric(as.vector(target$coords[[name]]$data))
  }
  for (name in names(target$dims)) {
    canonical <- standardize_dimension_name(name)
    if (!canonical %in% c("lon", "lat", "depth", "time")) next
    if (is.null(target_coords[[canonical]]) &&
        !is.null(target$dims[[name]]$coords)) {
      target_coords[[canonical]] <- as.numeric(target$dims[[name]]$coords)
    }
  }

  source_projection <- .dataset_projection(ds)
  target_projection <- .dataset_projection(target)
  reprojecting <- projection_signature(source_projection) !=
    projection_signature(target_projection)

  new_vars <- list()
  for (name in vars) {
    ga <- ds$variables[[name]]
    if (is.null(ga)) stop(sprintf("Dataset has no variable '%s'.", name), call. = FALSE)
    new_data <- if (reprojecting) {
      .regrid_array_between_crs(ga, ds, target, source_projection,
                                target_projection, target_coords, method)
    } else {
      .regrid_array(ga, target_coords, method)
    }
    new_dims <- .build_dims_from_target(ga, target_coords, target$dims)
    new_vars[[name]] <- new_tethys_array(new_data, new_dims, target$crs, ga$attrs)
  }

  new_tethys_dataset(new_vars, target$coords, target$dims, target$crs, ds$attrs,
                     ds$backend, ds$source)
}

.dataset_projection <- function(ds) {
  crs <- ds$crs
  if (!nzchar(trimws(crs$crs)) && is.null(crs$wkt) && is.null(crs$proj4)) {
    lon_ax <- axis(ds, "lon")
    lat_ax <- axis(ds, "lat")
    lon_units <- tolower(trimws(lon_ax$dimension$units %||% ""))
    lat_units <- tolower(trimws(lat_ax$dimension$units %||% ""))
    ok_lon <- lon_units %in% c("degrees_east", "degree_east", "degrees east")
    ok_lat <- lat_units %in% c("degrees_north", "degree_north", "degrees north")
    if (!(ok_lon && ok_lat)) {
      stop(sprintf("Dataset '%s' has no declared CRS. Provide CRS/WKT metadata; only explicit CF longitude/latitude degree units identify EPSG:4326.",
                   ds$source), call. = FALSE)
    }
    return(new_geographic_projection())
  }
  projection_from_crs(crs)
}

`%||%` <- function(x, y) if (is.null(x) || length(x) == 0L) y else x

.build_dims_from_target <- function(ga, target_coords, target_dims = list()) {
  new_dims <- list()
  for (dim in ga$dims) {
    canonical <- standardize_dimension_name(dim$name)
    if (!is.null(target_coords[[canonical]])) {
      tc <- target_coords[[canonical]]
      tname <- names(target_dims)[vapply(names(target_dims),
        function(k) standardize_dimension_name(k) == canonical, logical(1))]
      target_dim <- if (length(tname)) target_dims[[tname[1]]] else NULL
      if (is.null(target_dim)) {
        new_dims[[length(new_dims) + 1L]] <- new_dimension(
          dim$name, size = length(tc), coords = tc, units = dim$units,
          standard_name = dim$standard_name, calendar = dim$calendar,
          is_unlimited = dim$is_unlimited)
      } else {
        new_dims[[length(new_dims) + 1L]] <- new_dimension(
          target_dim$name, size = length(tc), coords = tc,
          units = target_dim$units, standard_name = target_dim$standard_name,
          calendar = target_dim$calendar, is_unlimited = target_dim$is_unlimited)
      }
    } else {
      new_dims[[length(new_dims) + 1L]] <- dim
    }
  }
  new_dims
}

.regrid_array <- function(ga, target_coords, method) {
  data <- ga$data
  for (i in seq_along(ga$dims)) {
    dim <- ga$dims[[i]]
    canonical <- standardize_dimension_name(dim$name)
    if (!is.null(target_coords[[canonical]]) && !is.null(dim$coords) &&
        length(dim$coords) > 0L) {
      src <- as.numeric(dim$coords)
      tgt <- target_coords[[canonical]]
      data <- if (method == "nearest") {
        .resample_nearest(data, i, src, tgt)
      } else {
        .resample_linear(data, i, src, tgt)
      }
    }
  }
  data
}

.resample_nearest <- function(data, dim, src, tgt) {
  idx <- vapply(tgt, function(t) find_coord_indices(src, t), integer(1))
  .gather_dim(data, dim, idx)
}

.gather_dim <- function(data, dim, idxs) {
  nd <- length(dim(data))
  inds <- rep(list(TRUE), nd)
  inds[[dim]] <- idxs
  do.call(`[`, c(list(data), inds, list(drop = FALSE)))
}

.resample_linear <- function(data, dim, src, tgt) {
  if (is.unsorted(src)) {
    stop("Source coordinate array must be monotonically sorted for interpolation.",
         call. = FALSE)
  }
  if (is.null(dim(data))) data <- array(data, dim = length(data))
  nd <- length(dim(data))
  perm <- c(dim, setdiff(seq_len(nd), dim))
  dp <- aperm(data, perm)
  shape_tail <- dim(dp)[-1]
  mat <- matrix(dp, nrow = dim(dp)[1])
  out_mat <- apply(mat, 2, function(col) {
    stats::approx(src, col, xout = tgt, rule = 2)$y
  })
  out <- array(out_mat, dim = c(length(tgt), shape_tail))
  aperm(out, order(perm))
}

.regrid_array_between_crs <- function(ga, source, target, source_projection,
                                      target_projection, target_coords, method) {
  source_x <- axis(source, "lon")$values
  source_y <- axis(source, "lat")$values
  target_x <- target_coords[["lon"]]
  target_y <- target_coords[["lat"]]
  if (is.null(target_x) || is.null(target_y)) {
    stop("CRS-changing regrids require both horizontal target axes (lon/lat or x/y).",
         call. = FALSE)
  }
  perm_axes <- dim_permutation(ga$dims, "lon", "lat")
  permutation <- c(perm_axes, setdiff(seq_along(ga$dims), perm_axes))
  ordered <- aperm(ga$data, permutation)
  if (!(dim(ordered)[1] == length(source_x) && dim(ordered)[2] == length(source_y))) {
    stop("Variable horizontal dimensions do not match source axes.", call. = FALSE)
  }

  mapped <- matrix(NA_real_, length(target_x), length(target_y))
  mapped_y <- mapped
  for (j in seq_along(target_y)) for (i in seq_along(target_x)) {
    xy <- transform_coordinates(target_projection, source_projection,
                                target_x[i], target_y[j])
    mapped[i, j] <- xy[1]
    mapped_y[i, j] <- xy[2]
  }

  source_3d <- array(ordered, dim = c(length(source_x), length(source_y),
                                     length(ordered) / (length(source_x) * length(source_y))))
  out3 <- array(NA_real_, dim = c(length(target_x), length(target_y), dim(source_3d)[3]))
  for (k in seq_len(dim(source_3d)[3])) for (j in seq_along(target_y)) for (i in seq_along(target_x)) {
    out3[i, j, k] <- .sample_rectilinear(source_3d[, , k], source_x, source_y,
                                        mapped[i, j], mapped_y[i, j], method)
  }
  tail_dims <- if (length(dim(ordered)) > 3L) dim(ordered)[-(1:3)] else integer()
  ordered_result <- array(out3, dim = c(length(target_x), length(target_y), tail_dims))
  result <- aperm(ordered_result, order(permutation))

  horizontal_coords <- list(lon = target_x, lat = target_y)
  result_dims <- .build_dims_from_target(ga, horizontal_coords, target$dims)
  remaining <- target_coords[setdiff(names(target_coords), c("lon", "lat"))]
  if (length(remaining) == 0L) return(result)
  .regrid_array(new_tethys_array(result, result_dims, ga$crs, ga$attrs),
                remaining, method)
}

.sample_rectilinear <- function(field, xs, ys, x, y, method) {
  if (is.unsorted(xs) || is.unsorted(ys)) {
    stop("Source CRS axes must be monotonically ascending before regridding.",
         call. = FALSE)
  }
  if (!(xs[1] <= x && x <= xs[length(xs)] && ys[1] <= y && y <= ys[length(ys)])) {
    stop(sprintf("Query point (%s, %s) is outside source grid bounds [%s, %s] x [%s, %s].",
                 x, y, xs[1], xs[length(xs)], ys[1], ys[length(ys)]), call. = FALSE)
  }
  if (method == "nearest") {
    return(field[which.min(abs(xs - x)), which.min(abs(ys - y))])
  }
  if (length(xs) < 2L || length(ys) < 2L) {
    stop("Bilinear CRS regridding requires at least two points on each source axis.",
         call. = FALSE)
  }
  ix <- if (x == xs[length(xs)]) length(xs) - 1L else findInterval(x, xs)
  iy <- if (y == ys[length(ys)]) length(ys) - 1L else findInterval(y, ys)
  x0 <- xs[ix]; x1 <- xs[ix + 1L]
  y0 <- ys[iy]; y1 <- ys[iy + 1L]
  fx <- (x - x0) / (x1 - x0)
  fy <- (y - y0) / (y1 - y0)
  (1 - fx) * (1 - fy) * field[ix, iy] +
    fx * (1 - fy) * field[ix + 1L, iy] +
    (1 - fx) * fy * field[ix, iy + 1L] +
    fx * fy * field[ix + 1L, iy + 1L]
}

# -----------------------------------------------------------------------------
# Aggregation
# -----------------------------------------------------------------------------

#' Reduce every variable along `dim`, removing that dimension.
#' @export
aggregate <- function(ds, dim, func) {
  if (is.null(ds$dims[[dim]])) {
    stop(sprintf("Cannot aggregate: dataset has no dimension %s. Dimensions: %s.",
                 dim, paste(sort(names(ds$dims)), collapse = ", ")), call. = FALSE)
  }
  label <- paste(deparse(substitute(func)), collapse = "")
  new_vars <- list()
  for (name in names(ds$variables)) {
    ga <- ds$variables[[name]]
    dim_idx <- which(vapply(ga$dims, function(d) d$name == dim, logical(1)))
    if (length(dim_idx) == 0L) {
      new_vars[[name]] <- ga
      next
    }
    margins <- setdiff(seq_along(ga$dims), dim_idx)
    reduced <- if (length(margins) == 0L) {
      func(as.vector(ga$data))
    } else {
      apply(ga$data, MARGIN = margins, FUN = func)
    }
    if (is.null(dim(reduced)) && length(reduced) == 1L && length(margins) > 0L) {
      reduced <- array(reduced, dim = dim(ga$data)[margins])
    }
    new_dims <- ga$dims[-dim_idx]
    new_vars[[name]] <- new_tethys_array(reduced, new_dims, ga$crs, ga$attrs)
  }
  new_coords <- ds$coords[setdiff(names(ds$coords), dim)]
  new_dims <- ds$dims[setdiff(names(ds$dims), dim)]
  attrs <- ds$attrs
  reduced_map <- attrs[["reduced"]] %||% list()
  reduced_map[[dim]] <- label
  attrs[["reduced"]] <- reduced_map
  new_tethys_dataset(new_vars, new_coords, new_dims, ds$crs, attrs, ds$backend,
                     ds$source)
}

# -----------------------------------------------------------------------------
# Summary statistics
# -----------------------------------------------------------------------------

#' Basic statistics for an array, ignoring non-finite values.
#' @export
dataset_stats <- function(arr) {
  vals <- as.numeric(as.vector(arr))
  vals <- vals[is.finite(vals)]
  if (length(vals) == 0L) {
    return(list(min = NaN, max = NaN, mean = NaN, std = NaN, count = 0L))
  }
  list(min = min(vals), max = max(vals), mean = mean(vals), std = stats::sd(vals),
       count = length(vals))
}

#' Statistics for one variable of a dataset.
#' @export
variable_stats <- function(ds, varname) {
  if (is.null(ds$variables[[varname]])) {
    stop(sprintf("Unknown variable: %s", varname), call. = FALSE)
  }
  dataset_stats(ds$variables[[varname]]$data)
}

#' Human-readable summary of a dataset.
#' @export
dataset_summary <- function(ds) {
  lines <- c(
    sprintf("TethysDataset: %s", ds$source),
    sprintf("Backend: %s", if (is.null(ds$backend)) "none" else as.character(ds$backend)),
    "Dimensions:"
  )
  for (dim_name in names(ds$dims)) {
    d <- ds$dims[[dim_name]]
    lines <- c(lines, sprintf("  %s: %s points, units=%s", dim_name,
                              if (is.null(d$size)) "?" else d$size,
                              if (is.null(d$units)) "none" else d$units))
  }
  lines <- c(lines, "Variables:")
  for (name in names(ds$variables)) {
    st <- dataset_stats(ds$variables[[name]]$data)
    shape <- paste(dim(ds$variables[[name]]$data), collapse = "x")
    lines <- c(lines, sprintf("  %s: (%s), min=%s, max=%s, mean=%s, count=%s",
                              name, shape, st$min, st$max, st$mean, st$count))
  }
  paste(lines, collapse = "\n")
}
