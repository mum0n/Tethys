# =============================================================================
# cli.R
#
# Standardized command-line argument parsing and help printing.
# Port of Tethys/src/core/cli.jl.
# =============================================================================

#' Parse standard CLI options into a named list.
#'
#' Recognizes `--config=path`, `--output-dir=path`, `--overwrite`, `--help`
#' / `-h`, custom `--flag=value` pairs, and bare action arguments.
#'
#' @param args Character vector of arguments (default: `commandArgs(TRUE)`).
#' @param allowed_flags Optional character vector of accepted custom flags.
#' @param default_config Default configuration path.
#' @return A named list with `config`, `output_dir`, `overwrite`, `help`,
#'   `actions`, and any parsed custom flags.
#' @export
parse_cli_args <- function(args = commandArgs(trailingOnly = TRUE),
                           allowed_flags = character(),
                           default_config = "") {
  opts <- list(
    config = default_config,
    output_dir = "",
    overwrite = FALSE,
    help = FALSE,
    actions = character()
  )
  builtin_flags <- c("config", "output-dir", "output_dir", "overwrite", "help")
  allowed_set <- if (length(allowed_flags) == 0L) NULL else
    unique(c(builtin_flags, allowed_flags))

  for (arg in args) {
    s <- trimws(arg)
    if (s %in% c("--help", "-h")) {
      opts$help <- TRUE
    } else if (startsWith(s, "--config=")) {
      opts$config <- sub("^--config=", "", s)
    } else if (startsWith(s, "--output-dir=")) {
      opts$output_dir <- sub("^--output-dir=", "", s)
    } else if (identical(s, "--overwrite")) {
      opts$overwrite <- TRUE
    } else if (startsWith(s, "--")) {
      raw_flag <- substring(s, 3L)
      eq <- regexpr("=", raw_flag, fixed = TRUE)
      if (eq > 0L) {
        flag <- substring(raw_flag, 1L, eq - 1L)
        val <- substring(raw_flag, eq + 1L)
        if (!is.null(allowed_set) && !(flag %in% allowed_set)) {
          stop(sprintf("Unknown CLI flag: --%s", flag), call. = FALSE)
        }
        opts[[flag]] <- val
      } else {
        if (!is.null(allowed_set) && !(raw_flag %in% allowed_set)) {
          stop(sprintf("Unknown CLI flag: --%s", raw_flag), call. = FALSE)
        }
        opts[[raw_flag]] <- TRUE
        opts$actions <- c(opts$actions, raw_flag)
      }
    } else {
      opts$actions <- c(opts$actions, tolower(s))
    }
  }
  opts
}

#' Print a standard formatted CLI help message.
#'
#' @param project_name Project name used in the usage line.
#' @param desc One-line description.
#' @param flags Named list or character vector mapping custom flags to help.
#' @param con Connection to write to (default `stdout()`).
#' @export
print_cli_help <- function(project_name, desc, flags = list(), con = stdout()) {
  rule <- strrep("=", 80)
  cat(rule, "\n", file = con)
  cat(sprintf("  %s -- %s\n", project_name, desc), file = con)
  cat(rule, "\n", file = con)
  cat("\nUsage:\n", file = con)
  cat(sprintf("  Rscript %sRun.R [flags]\n\n", project_name), file = con)
  cat("Options:\n", file = con)
  cat("  --config=FILE       Path to configuration TOML file.\n", file = con)
  cat("  --output-dir=DIR    Override default output destination.\n", file = con)
  cat("  --overwrite         Overwrite previous simulation runs and results.\n", file = con)
  cat("  --help, -h          Display this help message and exit.\n\n", file = con)
  if (length(flags) > 0L) {
    cat("Project Specific Flags:\n", file = con)
    for (k in sort(names(flags))) {
      cat(sprintf("  --%-18s %s\n", k, flags[[k]]), file = con)
    }
  }
  cat(rule, "\n", file = con)
  invisible(NULL)
}
