# =============================================================================
# config.R
#
# Configuration management, TOML reading/writing, and strict typed accessors.
# Port of Tethys/src/core/config.jl. TOML parsing uses RcppTOML when available.
# =============================================================================

.parse_toml_file <- function(path) {
  if (!requireNamespace("RcppTOML", quietly = TRUE)) {
    stop("Reading TOML configurations requires the 'RcppTOML' package.",
         call. = FALSE)
  }
  tryCatch(
    RcppTOML::parseTOML(path, fromFile = TRUE),
    error = function(err) {
      stop(sprintf("Configuration file %s could not be parsed as TOML: %s",
                   path, conditionMessage(err)), call. = FALSE)
    }
  )
}

#' Parse a TOML configuration file or validate an existing dictionary.
#'
#' Resolves relative paths against `base_dir` (default: the file directory)
#' and records `_config_path` / `_config_dir` metadata.
#' @export
load_config <- function(path_or_dict, base_dir = "") {
  if (is.list(path_or_dict)) {
    return(lapply(path_or_dict, identity))
  }
  if (!is.character(path_or_dict) || length(path_or_dict) != 1L) {
    stop(sprintf("Unsupported configuration source type: %s",
                 class(path_or_dict)[1]), call. = FALSE)
  }
  target <- normalizePath(path_or_dict, mustWork = FALSE)
  if (!file.exists(target)) {
    stop(sprintf("Configuration file does not exist: %s", path_or_dict),
         call. = FALSE)
  }
  parsed <- .parse_toml_file(target)
  dir <- if (nzchar(base_dir)) base_dir else dirname(target)
  parsed[["_config_path"]] <- target
  parsed[["_config_dir"]] <- dir
  parsed
}

.format_toml_value <- function(value) {
  if (is.character(value)) {
    escaped <- gsub("\\\\", "\\\\\\\\", value)
    escaped <- gsub("\"", "\\\\\"", escaped)
    return(sprintf("\"%s\"", escaped))
  }
  if (is.logical(value)) {
    return(ifelse(value, "true", "false"))
  }
  if (is.numeric(value)) {
    return(format(value, scientific = FALSE, trim = TRUE))
  }
  if (is.list(value)) {
    return(sprintf("[%s]", paste(vapply(value, .format_toml_value,
                                       character(1)), collapse = ", ")))
  }
  stop(sprintf("Cannot serialize value of class %s to TOML",
               class(value)[1]), call. = FALSE)
}

#' Serialize a configuration list to a TOML file.
#'
#' Internal metadata keys (those beginning with `_`) are stripped.
#' @export
save_config <- function(path, config) {
  clean <- config[!startsWith(names(config), "_")]
  lines <- character()
  scalar <- vapply(clean, function(v) !is.list(v), logical(1))
  for (key in names(clean)[scalar]) {
    lines <- c(lines, sprintf("%s = %s", key, .format_toml_value(clean[[key]])))
  }
  for (key in sort(names(clean)[!scalar])) {
    lines <- c(lines, "", sprintf("[%s]", key))
    section <- clean[[key]]
    for (sk in sort(names(section))) {
      lines <- c(lines, sprintf("%s = %s", sk, .format_toml_value(section[[sk]])))
    }
  }
  writeLines(lines, con = path)
  path
}

#' Safely extract a nested configuration value with fallback.
#' @export
get_config_value <- function(config, section, key, default_val) {
  sec <- as.character(section)
  k <- as.character(key)
  if (!is.null(config[[sec]]) && is.list(config[[sec]]) &&
      !is.null(config[[sec]][[k]])) {
    return(config[[sec]][[k]])
  }
  default_val
}

#' Resolve `raw_path` relative to `config[["_config_dir"]]` if relative.
#' @export
resolve_config_path <- function(config, raw_path) {
  raw_path <- as.character(raw_path)
  if (!nzchar(trimws(raw_path))) return("")
  if (grepl("^(/|[A-Za-z]:[\\\\/])", raw_path)) {
    return(normalizePath(raw_path, mustWork = FALSE))
  }
  base <- if (!is.null(config[["_config_dir"]])) config[["_config_dir"]] else getwd()
  normalizePath(file.path(base, raw_path), mustWork = FALSE)
}

#' Ensure all required top-level sections exist in the configuration.
#' @export
validate_config <- function(config, required_sections) {
  for (sec in required_sections) {
    if (is.null(config[[sec]])) {
      stop(sprintf("Missing required configuration section: [%s]", sec),
           call. = FALSE)
    }
  }
  TRUE
}

#' Read a TOML configuration file, raising an informative error if missing.
#' @export
parse_file <- function(path) {
  if (!file.exists(path)) {
    stop(sprintf("Configuration file not found: %s", path), call. = FALSE)
  }
  .parse_toml_file(path)
}

#' Return `table[[section]]`, erroring if absent or not a table.
#' @export
require_section <- function(table, section, path) {
  if (is.null(table[[section]])) {
    stop(sprintf("Configuration file %s is missing required section [%s].",
                 path, section), call. = FALSE)
  }
  value <- table[[section]]
  if (!is.list(value)) {
    stop(sprintf("Configuration file %s: section [%s] must be a TOML table.",
                 path, section), call. = FALSE)
  }
  value
}

#' Return `table[[key]]`, erroring with the key and location if absent.
#' @export
require_key <- function(table, key, where) {
  if (is.null(table[[key]])) {
    stop(sprintf("Missing required configuration key '%s' in %s. Add it to the configuration file.",
                 key, where), call. = FALSE)
  }
  table[[key]]
}

.as_float <- function(v, key, where) {
  if (is.numeric(v) && length(v) == 1L) return(as.numeric(v))
  stop(sprintf("Configuration key '%s' in %s must be a real number, got %s.",
               key, where, class(v)[1]), call. = FALSE)
}

.as_int <- function(v, key, where) {
  if (is.numeric(v) && length(v) == 1L && v == round(v)) return(as.integer(v))
  stop(sprintf("Configuration key '%s' in %s must be an integer, got %s.",
               key, where, class(v)[1]), call. = FALSE)
}

.as_bool <- function(v, key, where) {
  if (is.logical(v) && length(v) == 1L) return(v)
  stop(sprintf("Configuration key '%s' in %s must be true or false, got %s.",
               key, where, class(v)[1]), call. = FALSE)
}

#' @export
load_float <- function(table, key, where) {
  .as_float(require_key(table, key, where), key, where)
}

#' @export
load_int <- function(table, key, where) {
  .as_int(require_key(table, key, where), key, where)
}

#' @export
load_bool <- function(table, key, where) {
  .as_bool(require_key(table, key, where), key, where)
}

#' @export
load_reals <- function(table, key, where) {
  v <- require_key(table, key, where)
  if (!is.numeric(v)) {
    stop(sprintf("Configuration key '%s' in %s must be a vector of real numbers.",
                 key, where), call. = FALSE)
  }
  as.numeric(v)
}

#' @export
load_ints <- function(table, key, where) {
  v <- require_key(table, key, where)
  if (!is.numeric(v)) {
    stop(sprintf("Configuration key '%s' in %s must be a vector of integers.",
                 key, where), call. = FALSE)
  }
  vapply(v, function(x) .as_int(x, key, sprintf("%s (element of '%s')", where, key)),
         integer(1))
}

#' @export
positive <- function(table, key, where) {
  v <- load_float(table, key, where)
  if (!(v > 0)) {
    stop(sprintf("Configuration key '%s' in %s must be strictly positive, got %s.",
                 key, where, v), call. = FALSE)
  }
  v
}

#' @export
non_negative <- function(table, key, where) {
  v <- load_float(table, key, where)
  if (!(v >= 0)) {
    stop(sprintf("Configuration key '%s' in %s must be non-negative, got %s.",
                 key, where, v), call. = FALSE)
  }
  v
}

#' @export
unit_range_ok <- function(table, key, where) {
  v <- load_float(table, key, where)
  if (!(v >= 0 && v <= 1)) {
    stop(sprintf("Configuration key '%s' in %s must lie in [0, 1], got %s.",
                 key, where, v), call. = FALSE)
  }
  v
}
