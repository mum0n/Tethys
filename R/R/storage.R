# =============================================================================
# storage.R
#
# Backend registry, shared storage helpers, and the Arrow / GeoParquet drivers.
# Port of Tethys/src/storage/{StorageRegistry.jl,common.jl,arrow_backend.jl,
# geoparquet_backend.jl}. Zarr and NetCDF drivers are tracked in PORTING.md.
# =============================================================================

.backend_registry <- new.env(parent = emptyenv())

#' Register a backend under a name.
#' @export
register_backend <- function(name, backend) {
  assign(as.character(name), backend, envir = .backend_registry)
  backend
}

#' Retrieve a registered backend by name.
#' @export
get_backend <- function(name) {
  key <- as.character(name)
  if (!exists(key, envir = .backend_registry, inherits = FALSE)) {
    stop(sprintf("Unknown backend '%s'. Available: %s", key,
                 paste(list_backends(), collapse = ", ")), call. = FALSE)
  }
  get(key, envir = .backend_registry)
}

#' List registered backend names.
#' @export
list_backends <- function() sort(ls(.backend_registry))

#' Infer a backend name from a URI scheme or file extension.
#'
#' Raises when the URI does not identify a backend rather than guessing.
#' @export
infer_backend <- function(uri) {
  clean_p <- sub("^[a-zA-Z0-9]+://", "", as.character(uri))
  if (dir.exists(clean_p)) {
    markers <- file.path(clean_p, c(".zgroup", ".zattrs", ".zarray"))
    if (any(file.exists(markers))) return("zarr")
  }
  u <- tolower(as.character(uri))
  if (startsWith(u, "nczarr://")) return("nczarr")
  if (endsWith(u, ".zarr")) return("zarr")
  if (startsWith(u, "zarr://")) return("zarr")
  if (grepl(".zarr/", u, fixed = TRUE)) return("zarr")
  if (endsWith(u, ".nc")) return("ncdatasets")
  if (startsWith(u, "netcdf://")) return("ncdatasets")
  if (endsWith(u, ".parquet")) return("geoparquet")
  if (startsWith(u, "geoparquet://")) return("geoparquet")
  if (endsWith(u, ".arrow") || endsWith(u, ".feather")) return("arrow")
  if (startsWith(u, "arrow://") || startsWith(u, "feather://")) return("arrow")
  stop(sprintf("Cannot infer a backend from URI '%s'. Expected .zarr, .nc, .nczarr, .parquet, .arrow or .feather (or zarr://, netcdf://, nczarr://, geoparquet://, arrow://), or pass an explicit backend.",
               uri), call. = FALSE)
}

# -----------------------------------------------------------------------------
# Shared helpers
# -----------------------------------------------------------------------------

STANDARD_AXIS_ORDER <- c("lon", "lat", "depth", "time", "x", "y", "z")

#' Map each entry of `shape` to a declared dimension name.
#'
#' Dimensions are matched preferentially in `STANDARD_AXIS_ORDER`, then by any
#' unused dimension of the same size. Unmatched sizes become `dim1`, `dim2`, ...
#' @export
infer_dim_names_from_size <- function(shape, dims) {
  names_out <- character()
  used <- character()
  for (s in shape) {
    found <- NULL
    for (name in STANDARD_AXIS_ORDER) {
      d <- dims[[name]]
      if (!is.null(d) && identical(d$size, as.integer(s)) && !(name %in% used)) {
        found <- name
        break
      }
    }
    if (is.null(found)) {
      for (name in names(dims)) {
        d <- dims[[name]]
        if (!is.null(d$size) && identical(d$size, as.integer(s)) &&
            !(name %in% used)) {
          found <- name
          break
        }
      }
    }
    if (is.null(found)) {
      names_out <- c(names_out, paste0("dim", length(names_out) + 1L))
    } else {
      names_out <- c(names_out, found)
      used <- c(used, found)
    }
  }
  names_out
}

#' Default chunk sizes for a new array of `shape`.
#' @export
default_chunks <- function(shape) {
  n <- length(shape)
  if (n == 0L) return(integer(0))
  if (n == 1L) return(min(1000L, shape[1]))
  caps <- vapply(seq_len(n), function(i) {
    if (i <= 2L) 100L else if (i == 3L) 10L else 1L
  }, integer(1))
  vapply(seq_len(n), function(i) max(1L, min(caps[i], shape[i])), integer(1))
}

#' Throw unless every axis of a variable is covered by a declared dimension.
#' @export
check_declared_dims <- function(shape, dim_names, dims) {
  if (length(dim_names) != length(shape)) {
    stop(sprintf("internal error: %d axes but %d dimension names",
                 length(shape), length(dim_names)), call. = FALSE)
  }
  for (i in seq_along(dim_names)) {
    d <- dims[[dim_names[i]]]
    if (is.null(d)) {
      stop(sprintf("Axis %d of size %d was not matched by any declared dimension. Declared: %s. Declare every dimension a variable spans before saving.",
                   i, shape[i], paste(sort(names(dims)), collapse = ", ")),
           call. = FALSE)
    }
    if (!identical(d$size, as.integer(shape[i]))) {
      stop(sprintf("Dimension %s is declared with size %s but the variable axis has size %d.",
                   dim_names[i], d$size, shape[i]), call. = FALSE)
    }
  }
  invisible(NULL)
}

# -----------------------------------------------------------------------------
# Backend generics
# -----------------------------------------------------------------------------

#' @export
backend_open <- function(backend, uri, ...) UseMethod("backend_open")

#' @export
backend_create <- function(backend, uri, dims, ...) UseMethod("backend_create")

#' @export
backend_write <- function(backend, uri, dataset, ...) UseMethod("backend_write")

#' @export
backend_close <- function(backend, dataset, ...) UseMethod("backend_close")

#' @export
backend_create.default <- function(backend, uri, dims, ...) backend

#' @export
backend_close.default <- function(backend, dataset, ...) invisible(NULL)

# -----------------------------------------------------------------------------
# Arrow IPC driver (maps to the R `arrow` package)
# -----------------------------------------------------------------------------

#' Apache Arrow IPC backend descriptor.
#' @export
new_arrow_backend <- function() structure(list(name = "arrow"),
                                          class = c("tethys_backend", "tethys_backend_arrow"))

#' @export
backend_capabilities.tethys_backend_arrow <- function(backend) {
  new_backend_capabilities(read = TRUE, write = TRUE, lazy = TRUE, compression = TRUE)
}

#' @export
backend_create.tethys_backend_arrow <- function(backend, uri, dims, ...) backend

#' @export
backend_close.tethys_backend_arrow <- function(backend, dataset, ...) invisible(NULL)

#' @export
backend_open.tethys_backend_arrow <- function(backend, uri, ...) {
  if (!requireNamespace("arrow", quietly = TRUE)) {
    stop("Opening Arrow IPC files requires the 'arrow' package.", call. = FALSE)
  }
  path <- strip_scheme(uri)
  if (!file.exists(path)) {
    stop(sprintf("Cannot open Arrow file '%s': file does not exist.", uri), call. = FALSE)
  }
  df <- as.data.frame(arrow::read_ipc_file(path))
  n <- nrow(df)
  if (n == 0L) stop(sprintf("Cannot open Arrow file '%s': the table is empty.", uri),
                   call. = FALSE)
  points <- new_dimension("points", size = n)
  dims <- list(points = points)
  coords <- list()
  crs <- new_coordinate_system()
  for (spec in list(c("lon", "lon", "degrees_east"),
                    c("longitude", "lon", "degrees_east"),
                    c("lat", "lat", "degrees_north"),
                    c("latitude", "lat", "degrees_north"))) {
    cand <- spec[1]; canon <- spec[2]; units <- spec[3]
    if (cand %in% names(df) && is.numeric(df[[cand]]) && is.null(coords[[canon]])) {
      vals <- as.numeric(df[[cand]])
      d <- new_dimension(canon, size = n, coords = vals, units = units,
                         dim_type = DIM_SPATIAL)
      dims[[canon]] <- d
      coords[[canon]] <- new_tethys_array(vals, list(points), crs, list())
    }
  }
  vars <- lapply(df, function(col) new_tethys_array(col, list(points), crs, list()))
  new_tethys_dataset(vars, coords, dims, crs, list(), backend, path)
}

#' @export
backend_write.tethys_backend_arrow <- function(backend, uri, dataset,
                                               overwrite = FALSE, ...) {
  if (!requireNamespace("arrow", quietly = TRUE)) {
    stop("Writing Arrow IPC files requires the 'arrow' package.", call. = FALSE)
  }
  path <- strip_scheme(uri)
  if (file.exists(path) && !overwrite) {
    stop(sprintf("Arrow file '%s' exists. Pass overwrite=TRUE to replace it.", uri),
         call. = FALSE)
  }
  columns <- list()
  for (name in names(dataset$variables)) {
    ga <- dataset$variables[[name]]
    nd <- length(ga$dims)
    if (nd > 1L) {
      stop(sprintf("Variable '%s' has %d dimensions; the Arrow backend requires 1-D columns for a TethysDataset. Use write_data for N-D trees.",
                   name, nd), call. = FALSE)
    }
    columns[[name]] <- as.vector(ga$data)
  }
  if (length(columns) == 0L) {
    stop("Cannot write an Arrow file from a dataset with no variables.", call. = FALSE)
  }
  lengths <- unique(vapply(columns, length, integer(1)))
  if (length(lengths) != 1L) {
    stop(sprintf("Cannot write an Arrow file: columns have different lengths [%s].",
                 paste(lengths, collapse = ", ")), call. = FALSE)
  }
  df <- as.data.frame(columns, check.names = FALSE, stringsAsFactors = FALSE)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  arrow::write_ipc_file(df, path)
  dataset
}

# -----------------------------------------------------------------------------
# GeoParquet driver (maps to `sf` + `arrow`)
# -----------------------------------------------------------------------------

#' GeoParquet backend descriptor.
#' @export
new_geoparquet_backend <- function() {
  structure(list(name = "geoparquet"),
            class = c("tethys_backend", "tethys_backend_geoparquet"))
}

#' @export
backend_capabilities.tethys_backend_geoparquet <- function(backend) {
  new_backend_capabilities(read = TRUE, write = TRUE)
}

#' @export
backend_create.tethys_backend_geoparquet <- function(backend, uri, dims, ...) backend

#' @export
backend_close.tethys_backend_geoparquet <- function(backend, dataset, ...) invisible(NULL)

#' @export
backend_open.tethys_backend_geoparquet <- function(backend, uri, ...) {
  path <- strip_scheme(uri)
  if (!file.exists(path)) {
    stop(sprintf("Cannot open GeoParquet file '%s': file does not exist.", uri),
         call. = FALSE)
  }
  df <- NULL
  if (requireNamespace("sf", quietly = TRUE)) {
    df <- tryCatch(sf::st_read(path, quiet = TRUE), error = function(e) NULL)
  }
  if (is.null(df)) {
    if (!requireNamespace("arrow", quietly = TRUE)) {
      stop("Opening GeoParquet files requires the 'sf' or 'arrow' package.",
           call. = FALSE)
    }
    df <- as.data.frame(arrow::read_parquet(path))
  }
  n <- nrow(df)
  if (n == 0L) stop(sprintf("Cannot open GeoParquet file '%s': the table is empty.", uri),
                   call. = FALSE)
  points <- new_dimension("points", size = n)
  dims <- list(points = points)
  coords <- list()
  crs <- new_coordinate_system(crs = "EPSG:4326")
  if (inherits(df, "sf")) {
    geom <- sf::st_geometry(df)
    if (all(sf::st_geometry_type(geom) %in% c("POINT", "MULTIPOINT"))) {
      xy <- sf::st_coordinates(geom)
      for (spec in list(c("lon", 1L, "degrees_east"), c("lat", 2L, "degrees_north"))) {
        vals <- as.numeric(xy[, as.integer(spec[2])])
        d <- new_dimension(spec[1], size = n, coords = vals, units = spec[3],
                           dim_type = DIM_SPATIAL)
        dims[[spec[1]]] <- d
        coords[[spec[1]]] <- new_tethys_array(vals, list(points), crs, list())
      }
    }
  }
  vars <- lapply(df, function(col) new_tethys_array(col, list(points), crs, list()))
  new_tethys_dataset(vars, coords, dims, crs, list(), backend, path)
}

#' @export
backend_write.tethys_backend_geoparquet <- function(backend, uri, dataset,
                                                    overwrite = FALSE, ...) {
  path <- strip_scheme(uri)
  if (file.exists(path) && !overwrite) {
    stop(sprintf("GeoParquet file '%s' exists. Pass overwrite=TRUE to replace it.", uri),
         call. = FALSE)
  }
  columns <- list()
  for (name in names(dataset$variables)) {
    ga <- dataset$variables[[name]]
    nd <- length(ga$dims)
    if (nd > 1L) {
      stop(sprintf("Variable '%s' spans %d dimensions; a GeoParquet table can only hold 1-D columns over the points dimension.",
                   name, nd), call. = FALSE)
    }
    columns[[name]] <- as.vector(ga$data)
  }
  if (length(columns) == 0L) {
    stop("Cannot write a GeoParquet file from a dataset with no variables.",
         call. = FALSE)
  }
  lengths <- unique(vapply(columns, length, integer(1)))
  if (length(lengths) != 1L) {
    stop(sprintf("Cannot write a GeoParquet file: columns have different lengths [%s].",
                 paste(lengths, collapse = ", ")), call. = FALSE)
  }
  df <- as.data.frame(columns, check.names = FALSE, stringsAsFactors = FALSE)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  if ("geometry" %in% names(df) && requireNamespace("sf", quietly = TRUE)) {
    sf::st_write(sf::st_as_sf(df), path, quiet = TRUE, delete_dsn = overwrite)
  } else {
    if (!requireNamespace("arrow", quietly = TRUE)) {
      stop("Writing GeoParquet files requires the 'arrow' package.", call. = FALSE)
    }
    arrow::write_parquet(df, path)
  }
  dataset
}
