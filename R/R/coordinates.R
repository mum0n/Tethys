# =============================================================================
# coordinates.R
#
# Generic coordinate-system utilities: dimension-name standardization, axis
# lookup, depth conventions, coordinate matching, grid utilities and CF time.
# Port of Tethys/src/core/coordinates.jl.
# =============================================================================

DEFAULT_DIMENSION_MAPPINGS <- c(
  lon = "lon", longitude = "lon", x = "lon", nav_lon = "lon",
  lat = "lat", latitude = "lat", y = "lat", nav_lat = "lat",
  depth = "depth", lev = "depth", level = "depth", z = "depth",
  time = "time", t = "time", date = "time", datetime = "time"
)

# Inverse mapping grouped by canonical axis, each group sorted alphabetically.
.axis_fields <- function() {
  canon <- unname(DEFAULT_DIMENSION_MAPPINGS)
  variants <- names(DEFAULT_DIMENSION_MAPPINGS)
  out <- list()
  for (c in unique(canon)) {
    out[[c]] <- sort(variants[canon == c])
  }
  out
}

AXIS_FIELDS  <- .axis_fields()
AXIS_ALIASES <- AXIS_FIELDS

AXIS_UNITS <- c(
  lon = "degrees_east",
  lat = "degrees_north",
  depth = "m",
  time = "seconds since 1970-01-01T00:00:00Z"
)

#' Map dimension name variants to canonical names using an optional mapping.
#' @export
standardize_dimension_name <- function(name, mapping = character()) {
  key <- as.character(name)
  if (length(mapping) > 0L && key %in% names(mapping)) {
    return(unname(mapping[[key]]))
  }
  if (key %in% names(DEFAULT_DIMENSION_MAPPINGS)) {
    return(unname(DEFAULT_DIMENSION_MAPPINGS[[key]]))
  }
  key
}

#' Coordinate values of axis `name` and its dimension record.
#'
#' @param ds A `tethys_dataset`.
#' @param name Axis name or alias.
#' @return A list with `values` (numeric vector) and `dimension`.
#' @export
axis <- function(ds, name) {
  canonical <- standardize_dimension_name(name)
  coord_keys <- names(ds$coords)[vapply(names(ds$coords),
    function(k) standardize_dimension_name(k) == canonical, logical(1))]
  dim_keys <- names(ds$dims)[vapply(names(ds$dims),
    function(k) standardize_dimension_name(k) == canonical, logical(1))]
  if (length(coord_keys) > 1L) {
    stop(sprintf("Dataset has ambiguous coordinate aliases for axis %s: %s.",
                 canonical, paste(coord_keys, collapse = ", ")), call. = FALSE)
  }
  if (length(dim_keys) > 1L) {
    stop(sprintf("Dataset has ambiguous dimension aliases for axis %s: %s.",
                 canonical, paste(dim_keys, collapse = ", ")), call. = FALSE)
  }
  if (length(coord_keys) == 1L) {
    coord <- ds$coords[[coord_keys]]
    dimension <- if (length(dim_keys) == 1L) ds$dims[[dim_keys]] else
      coord$dims[[1L]]
    return(list(values = as.numeric(as.vector(coord$data)), dimension = dimension))
  }
  if (length(dim_keys) == 1L && !is.null(ds$dims[[dim_keys]]$coords) &&
      length(ds$dims[[dim_keys]]$coords) > 0L) {
    d <- ds$dims[[dim_keys]]
    return(list(values = as.numeric(as.vector(d$coords)), dimension = d))
  }
  stop(sprintf("Dataset has no %s axis. It has: %s.", canonical,
               paste(sort(names(ds$coords)), collapse = ", ")), call. = FALSE)
}

#' Positions of the requested dimension names within `dims`.
#'
#' @param dims List of `tethys_dimension` objects.
#' @param ... Canonical dimension names, in the order wanted.
#' @export
dim_permutation <- function(dims, ...) {
  wanted <- c(...)
  names_std <- vapply(dims, function(d) standardize_dimension_name(d$name),
                      character(1))
  pos <- integer()
  for (w in wanted) {
    i <- match(w, names_std)
    if (is.na(i)) {
      stop(sprintf("Dimension '%s' not found among [%s]. Declare the axis, or call with the axes this dataset has.",
                   w, paste(names_std, collapse = ", ")), call. = FALSE)
    }
    if (i %in% pos) {
      stop(sprintf("Dimension '%s' appears more than once among [%s].",
                   w, paste(names_std, collapse = ", ")), call. = FALSE)
    }
    pos <- c(pos, i)
  }
  pos
}

#' Normalize depth to the positive-down convention.
#' @export
normalize_depth <- function(depth) {
  dep <- as.numeric(depth)
  dep_max <- max(abs(dep))
  if (min(dep) >= -0.5 * dep_max) {
    list(values = dep, flipped = FALSE)
  } else {
    list(values = -dep, flipped = TRUE)
  }
}

#' Coordinate values of `name`, erroring on a units mismatch when requested.
#' @export
require_coord <- function(ds, name, units = NULL) {
  ax <- axis(ds, name)
  if (!is.null(units)) {
    stored <- ax$dimension$units
    if (!is.null(stored) &&
        !grepl(tolower(units), tolower(as.character(stored)), fixed = TRUE)) {
      stop(sprintf("Axis %s is stored in %s, expected units containing %s. Convert before use.",
                   name, stored, units), call. = FALSE)
    }
  }
  ax$values
}

#' Convention-normalise a vertical axis to positive-down.
#' @export
to_positive_down <- function(z) {
  v <- as.numeric(z)
  if (length(v) == 0L) return(list(values = v, flipped = FALSE))
  upward <- all(v <= 0.0) && min(abs(v)) > 0.0
  if (upward) list(values = abs(v), flipped = TRUE) else
    list(values = v, flipped = FALSE)
}

#' Find the index of a target value in a coordinate vector.
#'
#' @param coords Numeric coordinate vector.
#' @param target Target value.
#' @param mode One of "nearest", "exact", "floor", "ceil".
#' @export
find_coord_indices <- function(coords, target, mode = "nearest") {
  cvals <- as.numeric(coords)
  target <- as.numeric(target)
  if (mode == "exact") {
    idx <- match(target, cvals)
    if (is.na(idx)) {
      stop(sprintf("Exact coordinate %s not found in %s..%s", target,
                   cvals[1], cvals[length(cvals)]), call. = FALSE)
    }
    return(idx)
  }
  if (mode == "nearest") {
    return(which.min(abs(cvals - target)))
  }
  if (mode == "floor") {
    idx <- max(which(cvals <= target))
    if (!is.finite(idx)) stop(sprintf("No coordinate <= %s", target), call. = FALSE)
    return(idx)
  }
  if (mode == "ceil") {
    idx <- min(which(cvals >= target))
    if (!is.finite(idx)) stop(sprintf("No coordinate >= %s", target), call. = FALSE)
    return(idx)
  }
  stop(sprintf("Unknown mode: %s", mode), call. = FALSE)
}

#' Index range covering coordinates that fall in `range`.
#'
#' @param coords Numeric coordinate vector (ascending or descending).
#' @param range Numeric vector of length 2, or a vector of exact values.
#' @param inclusive Include the range endpoints.
#' @export
slice_indices <- function(coords, range, inclusive = TRUE) {
  cvals <- as.numeric(coords)
  if (length(range) != 2L) {
    return(vapply(as.numeric(range),
                  function(v) find_coord_indices(cvals, v, mode = "nearest"),
                  integer(1)))
  }
  lo <- min(range)
  hi <- max(range)
  if (length(cvals) == 0L) {
    stop(sprintf("Cannot slice a range [%s, %s] on an empty coordinate vector.",
                 lo, hi), call. = FALSE)
  }
  monotone <- is.unsorted(cvals) == FALSE || is.unsorted(rev(cvals)) == FALSE
  if (!monotone) {
    stop(sprintf("Coordinates must be monotone to slice a range; got %s..%s.",
                 cvals[1], cvals[length(cvals)]), call. = FALSE)
  }
  contained <- if (inclusive) cvals >= lo & cvals <= hi else
    cvals > lo & cvals < hi
  hits <- which(contained)
  if (length(hits) == 0L) {
    stop(sprintf("Empty slice: no coordinates in [%s, %s]", lo, hi), call. = FALSE)
  }
  seq(min(hits), max(hits))
}

#' Whether coordinates form a regularly spaced grid.
#' @export
is_regular_grid <- function(coords, rtol = 1e-10) {
  cvals <- as.numeric(coords)
  if (length(cvals) < 3L) return(TRUE)
  d <- diff(cvals)
  all(abs(d - d[1]) <= rtol * pmax(1, abs(d[1])))
}

#' Grid spacing (assumes a regular grid).
#' @export
grid_spacing <- function(coords) {
  cvals <- as.numeric(coords)
  if (length(cvals) < 2L) return(NA_real_)
  cvals[2L] - cvals[1L]
}

#' Bounding box of every dimension that has an associated coordinate.
#' @export
bounding_box <- function(ds) {
  out <- list()
  for (dim_name in names(ds$dims)) {
    if (!is.null(ds$coords[[dim_name]])) {
      cvals <- ds$coords[[dim_name]]$data
      out[[dim_name]] <- c(min(cvals), max(cvals))
    }
  }
  out
}

#' Parse CF time units such as "days since 1990-01-01".
#' @export
parse_time_units <- function(units) {
  m <- regmatches(units,
    regexec("([[:alpha:]]+)[[:space:]]+since[[:space:]]+([0-9:TZ: -]+)", units))[[1]]
  if (length(m) < 3L) {
    stop(sprintf("Cannot parse time units: %s", units), call. = FALSE)
  }
  epoch_str <- trimws(m[3])
  epoch_str <- sub("T", " ", epoch_str)
  epoch_str <- sub("Z$", "", epoch_str)
  epoch <- as.POSIXct(epoch_str, tz = "UTC")
  if (is.na(epoch)) {
    stop(sprintf("Cannot parse time epoch: %s", m[3]), call. = FALSE)
  }
  list(epoch = epoch, calendar = "standard")
}

#' Convert a POSIXct time to a numeric value in the given CF units.
#' @export
datetime_to_time <- function(dt, units) {
  parsed <- parse_time_units(units)
  unit <- tolower(strsplit(units, "[[:space:]]+")[[1]][1])
  secs <- as.numeric(difftime(dt, parsed$epoch, units = "secs"))
  if (unit %in% c("second", "seconds", "s")) return(secs)
  if (unit %in% c("minute", "minutes", "min")) return(secs / 60)
  if (unit %in% c("hour", "hours", "h")) return(secs / 3600)
  if (unit %in% c("day", "days", "d")) return(secs / 86400)
  stop(sprintf("Unsupported time unit for conversion: %s", unit), call. = FALSE)
}

#' First variable whose name matches one of `keywords`.
#' @export
variables_like <- function(ds, keywords) {
  for (keyword in keywords) {
    needle <- tolower(keyword)
    for (name in names(ds$variables)) {
      if (grepl(needle, tolower(name), fixed = TRUE)) {
        return(list(name = name, variable = ds$variables[[name]]))
      }
    }
  }
  stop(sprintf("No variable matching any of [%s] in this dataset. Available: %s.",
               paste(keywords, collapse = ", "),
               paste(sort(names(ds$variables)), collapse = ", ")), call. = FALSE)
}

#' Whether `path` names something that exists, whatever it is.
#' @export
is_cached <- function(path) file.exists(path)
