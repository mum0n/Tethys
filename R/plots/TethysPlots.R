# TethysPlots.R
# Loader for the R port of TethysPlots.jl: static publication graphics and
# interactive Leaflet GIS dashboards.
#
# This is a source-only port: there is no DESCRIPTION or NAMESPACE. Source
# this file from the Tethys project root (or from the R/plots directory):
#     source("R/plots/TethysPlots.R")
#
# The loader defines nothing in the calling environment; the port functions
# are sourced into the global environment.

local({
  ofile = tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
  source_dir = if (!is.null(ofile)) {
    dirname(normalizePath(ofile))
  } else {
    candidates = unique(c(getwd(), file.path(getwd(), "R", "plots")))
    found = candidates[file.exists(file.path(candidates, "TethysPlots.R"))]
    if (length(found) == 0) {
      stop("cannot locate the R port sources: source R/plots/TethysPlots.R from ",
           "the Tethys root or from the R/plots directory")
    }
    found[1]
  }
  files = c("geometry.R", "colors.R", "static.R", "leaflet.R")
  for (f in files) {
    source(file.path(source_dir, f), local = FALSE)
  }
})
