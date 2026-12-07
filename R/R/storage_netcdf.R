# =============================================================================
# storage_netcdf.R
#
# NetCDF backend (read/create/modify). Port of
# Tethys/src/storage/ncdatasets_backend.jl, mapping NCDatasets.jl to `ncdf4`.
# =============================================================================

#' NetCDF backend descriptor.
#'
#' @param format Container format label; `"netcdf4"` is the default.
#' @export
new_ncdatasets_backend <- function(format = "netcdf4") {
  structure(list(name = "ncdatasets", format = as.character(format)),
            class = c("tethys_backend", "tethys_backend_ncdatasets"))
}

.require_ncdf4 <- function() {
  if (!requireNamespace("ncdf4", quietly = TRUE)) {
    stop("The NetCDF backend requires the 'ncdf4' package.", call. = FALSE)
  }
  invisible(TRUE)
}

#' @export
backend_capabilities.tethys_backend_ncdatasets <- function(backend) {
  new_backend_capabilities(read = TRUE, write = TRUE, lazy = FALSE, chunked = TRUE)
}

#' @export
backend_create.tethys_backend_ncdatasets <- function(backend, uri, dims,
                                                     overwrite = FALSE, ...) {
  .require_ncdf4()
  path <- strip_scheme(uri)
  if (file.exists(path)) {
    if (!overwrite) {
      stop(sprintf("NetCDF file '%s' exists. Pass overwrite=TRUE to replace it.",
                   uri), call. = FALSE)
    }
    file.remove(path)
  }
  nc <- ncdf4::nc_create(path, list(), force_v4 = identical(backend$format, "netcdf4"))
  nc
}

#' @export
backend_close.tethys_backend_ncdatasets <- function(backend, dataset, ...) {
  if (inherits(dataset, "ncdf4")) ncdf4::nc_close(dataset)
  invisible(NULL)
}

.nc_attrs <- function(x) {
  out <- list()
  if (is.null(x$att)) return(out)
  for (k in names(x$att)) out[[k]] <- x$att[[k]]$value
  out
}

#' @export
backend_open.tethys_backend_ncdatasets <- function(backend, uri, ...) {
  .require_ncdf4()
  path <- strip_scheme(uri)
  if (!file.exists(path)) {
    stop(sprintf("Cannot open NetCDF file '%s': file does not exist.", uri),
         call. = FALSE)
  }
  nc <- ncdf4::nc_open(path)
  on.exit(ncdf4::nc_close(nc), add = TRUE)

  global_attrs <- .nc_attrs(nc)
  crs <- coordinate_system_from_attrs(global_attrs)
  dims <- list()
  coords <- list()
  for (dname in names(nc$dim)) {
    d <- nc$dim[[dname]]
    canon <- standardize_dimension_name(dname)
    vals <- if (is.null(d$vals)) NULL else as.numeric(d$vals)
    rec <- new_dimension(canon, size = as.integer(d$len), coords = vals,
                         units = d$units)
    dims[[canon]] <- rec
    if (!is.null(vals)) {
      coords[[canon]] <- new_tethys_array(vals, list(rec), crs, list())
    }
  }

  vars <- list()
  for (vname in names(nc$var)) {
    v <- nc$var[[vname]]
    is_coord <- v$ndims == 1L && identical(v$dim[[1]]$name, vname)
    if (is_coord) next
    raw <- ncdf4::ncvar_get(nc, vname, collapse_degen = FALSE)
    if (is.numeric(raw)) raw[is.na(raw)] <- NaN
    var_dims <- lapply(v$dim, function(d) {
      canon <- standardize_dimension_name(d$name)
      if (!is.null(dims[[canon]])) dims[[canon]] else
        new_dimension(canon, size = as.integer(d$len))
    })
    vars[[vname]] <- new_tethys_array(raw, var_dims, crs, .nc_attrs(v))
  }

  new_tethys_dataset(vars, coords, dims, crs, global_attrs, backend, path)
}

.nc_attrib_value <- function(v) {
  if (is.logical(v) || is.list(v) || is.factor(v)) return(as.character(v))
  if (is.numeric(v) || is.character(v)) return(v)
  as.character(v)
}

#' @export
backend_write.tethys_backend_ncdatasets <- function(backend, uri, dataset,
                                                    overwrite = FALSE, ...) {
  .require_ncdf4()
  path <- strip_scheme(uri)
  if (file.exists(path) && !overwrite) {
    stop(sprintf("NetCDF file '%s' exists. Pass overwrite=TRUE to replace it.",
                 uri), call. = FALSE)
  }
  if (file.exists(path)) file.remove(path)

  nc_dims <- list()
  for (dname in names(dataset$dims)) {
    d <- dataset$dims[[dname]]
    nc_dims[[dname]] <- ncdf4::ncdim_def(
      dname, if (is.null(d$units)) "" else d$units,
      if (is.null(d$coords)) seq_len(if (is.null(d$size)) 1L else d$size) else
        as.numeric(d$coords),
      unlim = isTRUE(d$is_unlimited)
    )
  }

  nc_vars <- list()
  for (vname in names(dataset$variables)) {
    ga <- dataset$variables[[vname]]
    ax_names <- vapply(seq_along(ga$dims), function(i) ga$dims[[i]]$name, character(1))
    ax_dims <- lapply(ax_names, function(n) {
      if (is.null(nc_dims[[n]])) {
        stop(sprintf("Variable '%s' spans undeclared dimension '%s'.", vname, n),
             call. = FALSE)
      }
      nc_dims[[n]]
    })
    missval <- if (is.numeric(ga$data)) NaN else NA
    prec <- if (is.numeric(ga$data)) "double" else "char"
    nc_vars[[vname]] <- ncdf4::ncvar_def(vname, "", ax_dims, missval = missval,
                                        prec = prec, compression = 7L)
  }

  nc <- ncdf4::nc_create(path, nc_vars, force_v4 = identical(backend$format, "netcdf4"))
  on.exit(ncdf4::nc_close(nc), add = TRUE)

  for (dname in names(dataset$dims)) {
    d <- dataset$dims[[dname]]
    if (!is.null(d$coords)) {
      ncdf4::ncvar_put(nc, dname, as.numeric(d$coords))
    }
  }
  for (vname in names(dataset$variables)) {
    ga <- dataset$variables[[vname]]
    ncdf4::ncvar_put(nc, vname, ga$data)
    for (k in names(ga$attrs)) {
      ncdf4::ncatt_put(nc, vname, k, .nc_attrib_value(ga$attrs[[k]]))
    }
  }
  attrs <- dataset$attrs
  for (k in names(coordinate_system_attributes(dataset$crs))) {
    attrs[[k]] <- coordinate_system_attributes(dataset$crs)[[k]]
  }
  for (k in names(attrs)) {
    ncdf4::ncatt_put(nc, 0, k, .nc_attrib_value(attrs[[k]]))
  }
  dataset
}
