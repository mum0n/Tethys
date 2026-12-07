# =============================================================================
# backends.R
#
# Unified storage backend interface. Port of Tethys/src/core/backends.jl
# (the R backends are descriptors; concrete drivers live in later phases).
# =============================================================================

SUPPORTED_URI_SCHEMES <- c(
  "zarr://", "nczarr://", "netcdf://", "geoparquet://", "arrow://",
  "feather://", "file://"
)

#' Default feature matrix for a backend descriptor.
#' @export
backend_capabilities <- function(backend = NULL) {
  if (is.null(backend)) return(new_backend_capabilities(read = TRUE, write = TRUE))
  UseMethod("backend_capabilities")
}

#' @export
backend_capabilities.default <- function(backend) {
  new_backend_capabilities(read = TRUE, write = TRUE)
}

#' Remove a recognised `scheme://` prefix from a URI.
#' @export
strip_scheme <- function(uri) {
  s <- as.character(uri)
  lower <- tolower(s)
  for (prefix in SUPPORTED_URI_SCHEMES) {
    if (startsWith(lower, prefix)) {
      return(substring(s, nchar(prefix) + 1L))
    }
  }
  s
}
