# =============================================================================
# api.R
#
# High-level functional API: backend resolution, loading/saving, slicing,
# sampling, joining, regridding, indexing, and aggregation. Port of
# Tethys/src/api/{utils,load,save,slice,select,values,join,index,regrid,
# aggregate}.jl.
# =============================================================================

.source_providers <- new.env(parent = emptyenv())

#' Resolve a backend specification to an instance.
#'
#' `NULL` infers the backend from the URI, a character name looks it up in the
#' registry, and an instance is returned unchanged.
#' @export
resolve_backend <- function(backend, uri) {
  if (is.null(backend)) return(get_backend(infer_backend(uri)))
  if (is.character(backend) && length(backend) == 1L) return(get_backend(backend))
  backend
}

#' Register an acquisition driver for `load_dataset`.
#' @export
register_source_provider <- function(scheme, handler) {
  assign(as.character(scheme), handler, envir = .source_providers)
  handler
}

#' Unregister an acquisition provider.
#' @export
unregister_source_provider <- function(scheme) {
  if (exists(as.character(scheme), envir = .source_providers, inherits = FALSE)) {
    rm(list = as.character(scheme), envir = .source_providers)
  }
  invisible(NULL)
}

#' List registered source acquisition providers.
#' @export
list_source_providers <- function() sort(ls(.source_providers))

#' Load a local dataset or acquire it through a registered source provider.
#' @export
load_dataset <- function(uri_or_urn, cache_dir = NULL, bounds = NULL,
                         force = FALSE, backend = NULL, ...) {
  local_path <- file.exists(uri_or_urn) || dir.exists(uri_or_urn)
  if (local_path && !force) {
    be <- resolve_backend(backend, uri_or_urn)
    return(backend_open(be, uri_or_urn, ...))
  }
  m <- regmatches(uri_or_urn,
                  regexec("^([a-zA-Z0-9_-]+)://(.*)$", uri_or_urn))[[1]]
  provider_key <- if (length(m) == 3L) tolower(m[2]) else tolower(uri_or_urn)
  if (exists(provider_key, envir = .source_providers, inherits = FALSE)) {
    handler <- get(provider_key, envir = .source_providers)
    return(handler(uri_or_urn, cache_dir = cache_dir, bounds = bounds,
                   force = force, ...))
  }
  be <- resolve_backend(backend, uri_or_urn)
  backend_open(be, uri_or_urn, ...)
}

#' Close a dataset and release resources.
#' @export
close_dataset <- function(dataset) {
  if (!is.null(dataset$backend)) backend_close(dataset$backend, dataset)
  invisible(NULL)
}

#' Save a dataset to a URI, inferring the backend when not given.
#' @export
save_dataset <- function(uri, data, backend = NULL, overwrite = FALSE, ...) {
  be <- resolve_backend(backend, uri)
  backend_write(be, strip_scheme(uri), data, overwrite = overwrite, ...)
  data
}

#' Slice a dataset by coordinate range, list, or single value.
#' @export
slice_dataset <- function(data, backend = NULL, ...) {
  slice(data, ...)
}

#' Slice to a geographic bounding box.
#' @export
slice_dataset_bbox <- function(ds, lon_range = NULL, lat_range = NULL,
                               depth_range = NULL, time_range = NULL,
                               backend = NULL) {
  selections <- list()
  for (spec in list(list("lon", lon_range), list("lat", lat_range),
                    list("depth", depth_range), list("time", time_range))) {
    dim_name <- spec[[1]]; rng <- spec[[2]]
    if (is.null(rng)) next
    if (is.null(ds$dims[[dim_name]])) next
    selections[[dim_name]] <- rng
  }
  if (length(selections) == 0L) {
    stop(sprintf("slice_dataset_bbox got no range that applies to this dataset. Dimensions present: %s.",
                 paste(sort(names(ds$dims)), collapse = ", ")), call. = FALSE)
  }
  do.call(slice_dataset, c(list(ds, backend = backend), selections))
}

#' Subset to explicit integer indices along one coordinate.
#' @export
slice_dataset_indices <- function(ds, coord, indices) {
  if (is.null(ds$coords[[coord]])) {
    stop(sprintf("Cannot subset by %s: the dataset has no such coordinate. Coordinates: %s.",
                 coord, paste(sort(names(ds$coords)), collapse = ", ")), call. = FALSE)
  }
  if (length(indices) == 0L) {
    stop("slice_dataset_indices needs at least one index.", call. = FALSE)
  }
  cvals <- as.vector(ds$coords[[coord]]$data)
  if (any(indices < 1L | indices > length(cvals))) {
    stop(sprintf("Indices out of range for %s (1..%d).", coord, length(cvals)),
         call. = FALSE)
  }
  sel <- list(cvals[indices])
  names(sel) <- coord
  do.call(slice_dataset, c(list(ds), sel))
}

#' Nearest-coordinate selection.
#' @export
tethys_nearest <- function(ds, lon, lat, depth = NULL, time = NULL) {
  selections <- list(lon = lon, lat = lat)
  if (!is.null(depth)) selections$depth <- depth
  if (!is.null(time)) selections$time <- time
  do.call(slice_dataset, c(list(ds), selections))
}

#' Query values at coordinate points.
#' @export
sample_dataset <- function(ds, varnames, ...) values_at(ds, varnames, ...)

#' Vertical profile at a location, returning the depths used.
#' @export
sample_profile <- function(ds, varnames, lon, lat, time = NULL) {
  if (is.null(ds$coords$depth)) {
    stop("sample_profile requires a depth coordinate.", call. = FALSE)
  }
  depths <- ds$coords$depth$data
  selections <- list(lon = lon, lat = lat, depth = depths)
  if (!is.null(ds$dims$time)) {
    selections$time <- if (!is.null(time)) time else ds$coords$time$data[1]
  } else if (!is.null(time)) {
    stop(sprintf("sample_profile was asked for time = %s, but the dataset has no time dimension. Dimensions present: %s.",
                 time, paste(sort(names(ds$dims)), collapse = ", ")), call. = FALSE)
  }
  vals <- do.call(sample_dataset, c(list(ds, varnames), selections))
  c(vals, list(depth = depths))
}

#' Time series at a location, returning the times used.
#' @export
sample_timeseries <- function(ds, varnames, lon, lat, depth = NULL) {
  if (is.null(ds$coords$time)) {
    stop("sample_timeseries requires a time coordinate.", call. = FALSE)
  }
  times <- ds$coords$time$data
  selections <- list(lon = lon, lat = lat, time = times)
  if (!is.null(ds$dims$depth)) {
    selections$depth <- if (!is.null(depth)) depth else ds$coords$depth$data[1]
  } else if (!is.null(depth)) {
    stop(sprintf("sample_timeseries was asked for depth = %s, but the dataset has no depth dimension. Dimensions present: %s.",
                 depth, paste(sort(names(ds$dims)), collapse = ", ")), call. = FALSE)
  }
  vals <- do.call(sample_dataset, c(list(ds, varnames), selections))
  c(vals, list(time = times))
}

#' Merge variables from datasets sharing a coordinate grid.
#' @export
merge_datasets <- function(datasets) {
  if (length(datasets) < 2L) stop("Need at least 2 datasets to merge", call. = FALSE)
  ref <- datasets[[1]]
  for (ds in datasets[-1]) {
    for (dim_name in names(ref$dims)) {
      if (is.null(ds$dims[[dim_name]])) {
        stop(sprintf("Dataset missing dimension: %s", dim_name), call. = FALSE)
      }
      if (!identical(ds$dims[[dim_name]]$size, ref$dims[[dim_name]]$size)) {
        stop(sprintf("Dimension %s size mismatch", dim_name), call. = FALSE)
      }
    }
  }
  vars <- list()
  for (i in seq_along(datasets)) {
    for (name in names(datasets[[i]]$variables)) {
      target <- if (!is.null(vars[[name]])) sprintf("%s_ds%d", name, i) else name
      vars[[target]] <- datasets[[i]]$variables[[name]]
    }
  }
  src <- paste(vapply(datasets, function(ds) ds$source, character(1)), collapse = "+")
  new_tethys_dataset(vars, ref$coords, ref$dims, ref$crs, ref$attrs, ref$backend, src)
}

#' Build a spatial/temporal index for fast queries.
#' @export
index_dataset <- function(ds, spatial = TRUE, temporal = TRUE) {
  build_index(ds, spatial = spatial, temporal = temporal)
}

#' Regrid a dataset onto a target grid.
#' @export
regrid_dataset <- function(ds, target_grid, method = "bilinear", vars = character()) {
  regrid(ds, target_grid, method = method, vars = vars)
}

#' Regrid to a regular lon/lat/depth grid.
#' @export
regrid_dataset_regular <- function(ds, lon, lat, depth = numeric(),
                                   method = "bilinear") {
  lon_dim <- new_dimension("lon", size = length(lon), coords = lon,
                           units = "degrees_east")
  lat_dim <- new_dimension("lat", size = length(lat), coords = lat,
                           units = "degrees_north")
  crs <- new_coordinate_system()
  coords <- list(
    lon = new_tethys_array(lon, list(lon_dim), crs, list()),
    lat = new_tethys_array(lat, list(lat_dim), crs, list())
  )
  dims <- list(lon = lon_dim, lat = lat_dim)
  if (length(depth) > 0L) {
    dep_dim <- new_dimension("depth", size = length(depth), coords = depth,
                             units = "meters", standard_name = "depth")
    coords$depth <- new_tethys_array(depth, list(dep_dim), crs, list())
    dims$depth <- dep_dim
  }
  target <- new_tethys_dataset(list(), coords, dims, ds$crs, list(), ds$backend,
                               "regular_grid")
  regrid_dataset(ds, target, method = method)
}

#' Reduce every variable along a dimension.
#' @export
aggregate_dataset <- function(ds, dim, func) {
  aggregate(ds, dim, func)
}
