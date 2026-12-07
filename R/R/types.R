# =============================================================================
# types.R
#
# Core dataset, array, dimension, and coordinate reference system definitions.
# Port of Tethys/src/core/types.jl.
# =============================================================================

DIM_SPATIAL    <- "spatial"
DIM_TEMPORAL   <- "temporal"
DIM_PARAMETRIC <- "parametric"
DIM_GENERIC    <- "generic"

# -----------------------------------------------------------------------------
# Dimension
# -----------------------------------------------------------------------------

#' Describes a single dimension of a dataset.
#'
#' @param name Dimension identifier (e.g. "x", "lon", "time").
#' @param size Dimension length.
#' @param coords Optional 1D coordinate values.
#' @param units Dimension units.
#' @param standard_name CF-compliant standard name.
#' @param dim_type One of the DIM_* constants.
#' @param calendar Calendar for temporal dimensions.
#' @param is_unlimited Whether the dimension is record/unlimited.
#' @return An object of class `tethys_dimension`.
new_dimension <- function(name, size = NULL, coords = NULL, units = NULL,
                          standard_name = NULL, dim_type = DIM_GENERIC,
                          calendar = NULL, is_unlimited = FALSE) {
  if (missing(name) || length(name) != 1L) {
    stop("new_dimension: name must be a single identifier.", call. = FALSE)
  }
  if (!is.null(size) && (length(size) != 1L || is.na(size) || size < 0)) {
    stop("new_dimension: size must be a non-negative scalar.", call. = FALSE)
  }
  out <- list(
    name = as.character(name),
    size = if (is.null(size)) NULL else as.integer(size),
    coords = coords,
    units = units,
    standard_name = standard_name,
    dim_type = dim_type,
    calendar = calendar,
    is_unlimited = isTRUE(is_unlimited)
  )
  class(out) <- "tethys_dimension"
  out
}

#' @export
print.tethys_dimension <- function(x, ...) {
  cat(sprintf("<tethys_dimension %s", x$name))
  if (!is.null(x$size)) cat(sprintf(" size=%d", x$size))
  if (!is.null(x$units)) cat(sprintf(" units=%s", x$units))
  cat(sprintf(" type=%s>\n", x$dim_type))
  invisible(x)
}

# -----------------------------------------------------------------------------
# CoordinateSystem
# -----------------------------------------------------------------------------

#' Coordinate reference system description.
#'
#' @param crs CRS identifier or WKT string.
#' @param proj4 Optional PROJ4 string.
#' @param wkt Optional WKT string.
#' @return An object of class `tethys_crs`.
new_coordinate_system <- function(crs = "", proj4 = NULL, wkt = NULL) {
  out <- list(crs = as.character(crs), proj4 = proj4, wkt = wkt)
  class(out) <- "tethys_crs"
  out
}

#' Build a CoordinateSystem from a metadata dictionary.
#'
#' Mirrors the Julia constructor: the first present key wins, and a CRS entry
#' that is actually WKT is moved into the WKT slot.
#' @export
coordinate_system_from_attrs <- function(attrs) {
  getstr <- function(keys, default = NULL) {
    value <- NULL
    for (key in keys) {
      if (!is.null(attrs[[key]])) {
        value <- attrs[[key]]
        break
      }
    }
    if (is.null(value)) return(default)
    text <- trimws(as.character(value))
    if (!nzchar(text)) default else text
  }
  crs_value <- getstr(c("crs", "epsg_code"), "")
  wkt_value <- getstr(c("crs_wkt", "spatial_ref", "wkt"))
  wkt_pattern <- "^(GEOGCS|PROJCS|GEODCRS|GEOGCRS|PROJCRS|COMPOUNDCRS)[[:space:]]*\\["
  if (nzchar(crs_value) && grepl(wkt_pattern, crs_value, ignore.case = TRUE)) {
    if (!is.null(wkt_value) && !identical(wkt_value, crs_value)) {
      stop("Coordinate metadata contains conflicting WKT definitions.", call. = FALSE)
    }
    wkt_value <- crs_value
    crs_value <- ""
  }
  new_coordinate_system(
    crs = crs_value,
    proj4 = getstr(c("proj4", "proj4text")),
    wkt = wkt_value
  )
}

#' Serialize only explicitly declared CRS values into backend metadata.
#' @export
coordinate_system_attributes <- function(crs) {
  attrs <- list()
  if (nzchar(crs$crs)) attrs[["crs"]] <- crs$crs
  if (!is.null(crs$wkt)) attrs[["crs_wkt"]] <- crs$wkt
  if (!is.null(crs$proj4)) attrs[["proj4"]] <- crs$proj4
  attrs
}

#' Whether the coordinate system carries no explicit CRS information.
#' @export
is_cartesian <- function(crs) {
  !nzchar(crs$crs) && is.null(crs$wkt) && is.null(crs$proj4)
}

# -----------------------------------------------------------------------------
# TethysArray
# -----------------------------------------------------------------------------

#' An n-dimensional array wrapper equipped with dimension and CRS metadata.
#'
#' @param data An array or vector.
#' @param dims List of `tethys_dimension` objects, one per axis.
#' @param crs A `tethys_crs`.
#' @param attrs Named list of attributes.
#' @return An object of class `tethys_array`.
new_tethys_array <- function(data, dims = list(), crs = new_coordinate_system(),
                             attrs = list()) {
  if (!is.array(data) && !is.vector(data)) {
    stop("new_tethys_array: data must be an array or vector.", call. = FALSE)
  }
  shape <- dim(data)
  if (is.null(shape)) {
    # A bare scalar with no declared dims is a 0-d array (every axis dropped);
    # any longer vector is treated as one-dimensional.
    shape <- if (length(data) == 1L && length(dims) == 0L) integer(0) else length(data)
  }
  n <- length(shape)
  if (length(dims) == 0L && n > 0L) {
    dims <- lapply(seq_len(n), function(i) {
      new_dimension(paste0("dim", i), size = shape[i])
    })
  }
  if (length(dims) != n) {
    stop(sprintf("Dimension count (%d) must match array ndims (%d)",
                 length(dims), n), call. = FALSE)
  }
  if (!is.list(attrs) || (length(attrs) > 0L && is.null(names(attrs)))) {
    stop("new_tethys_array: attrs must be a named list.", call. = FALSE)
  }
  out <- list(data = data, dims = dims, crs = crs, attrs = attrs)
  class(out) <- "tethys_array"
  out
}

#' @export
dim.tethys_array <- function(x) dim(x$data)

#' @export
length.tethys_array <- function(x) length(x$data)

#' @export
`[.tethys_array` <- function(x, ...) {
  out <- x
  out$data <- x$data[...]
  out
}

#' @export
as.array.tethys_array <- function(x, ...) x$data

#' @export
print.tethys_array <- function(x, ...) {
  cat(sprintf("<tethys_array dims=[%s] crs='%s'>\n",
              paste(vapply(x$dims, `[[`, character(1), "name"), collapse = ", "),
              x$crs$crs))
  print(x$data)
  invisible(x)
}

# -----------------------------------------------------------------------------
# BackendCapabilities and TethysBackend
# -----------------------------------------------------------------------------

#' Feature capability matrix of a storage backend.
#' @export
new_backend_capabilities <- function(read = TRUE, write = TRUE, lazy = FALSE,
                                     chunked = FALSE, compression = FALSE,
                                     parallel = FALSE, remote = FALSE,
                                     append = FALSE, transactions = FALSE) {
  out <- list(
    read = isTRUE(read), write = isTRUE(write), lazy = isTRUE(lazy),
    chunked = isTRUE(chunked), compression = isTRUE(compression),
    parallel = isTRUE(parallel), remote = isTRUE(remote),
    append = isTRUE(append), transactions = isTRUE(transactions)
  )
  class(out) <- "tethys_capabilities"
  out
}

# -----------------------------------------------------------------------------
# TethysDataset
# -----------------------------------------------------------------------------

#' Unified collection of named variables and shared coordinate dimensions.
#'
#' @param variables Named list of `tethys_array` variables.
#' @param coords Named list of coordinate `tethys_array` objects.
#' @param dims Named list of `tethys_dimension` objects.
#' @param crs A `tethys_crs`.
#' @param attrs Named list of dataset attributes.
#' @param backend Optional backend descriptor.
#' @param source Source URI or path.
#' @return An object of class `tethys_dataset`.
new_tethys_dataset <- function(variables = list(), coords = list(),
                               dims = list(), crs = new_coordinate_system(),
                               attrs = list(), backend = NULL, source = "") {
  if (!is.list(variables) || !is.list(coords) || !is.list(dims)) {
    stop("new_tethys_dataset: variables, coords and dims must be lists.",
         call. = FALSE)
  }
  vars <- stats::setNames(variables, as.character(names(variables)))
  coord_map <- stats::setNames(coords, as.character(names(coords)))
  dim_map <- stats::setNames(dims, as.character(names(dims)))
  out <- list(
    variables = vars,
    coords = coord_map,
    dims = dim_map,
    crs = crs,
    attrs = attrs,
    backend = backend,
    source = as.character(source)
  )
  class(out) <- "tethys_dataset"
  out
}

# Fields first, then variables, then coordinates, as in the Julia getproperty.
#' @export
`$.tethys_dataset` <- function(x, name) {
  if (name %in% names(unclass(x))) return(unclass(x)[[name]])
  if (name %in% names(x$variables)) return(x$variables[[name]])
  if (name %in% names(x$coords)) return(x$coords[[name]])
  stop(sprintf("Property %s not found in tethys_dataset", name), call. = FALSE)
}

#' @export
`[[.tethys_dataset` <- function(x, name, ...) {
  key <- as.character(name)
  if (key %in% names(x$variables)) return(x$variables[[key]])
  if (key %in% names(x$coords)) return(x$coords[[key]])
  stop(sprintf("Key not found in tethys_dataset: %s", key), call. = FALSE)
}

#' @export
names.tethys_dataset <- function(x) {
  c(names(x$variables), names(x$coords))
}

#' @export
length.tethys_dataset <- function(x) length(x$variables) + length(x$coords)

#' @export
dim.tethys_dataset <- function(x) {
  lapply(x$variables, function(v) dim(v))
}

#' @export
print.tethys_dataset <- function(x, ...) {
  cat(sprintf("<tethys_dataset source='%s'>\n", x$source))
  cat(sprintf("  variables: %s\n",
              if (length(x$variables)) paste(names(x$variables), collapse = ", ") else "(none)"))
  cat(sprintf("  coords:    %s\n",
              if (length(x$coords)) paste(names(x$coords), collapse = ", ") else "(none)"))
  cat(sprintf("  crs:       %s\n", x$crs$crs))
  invisible(x)
}
