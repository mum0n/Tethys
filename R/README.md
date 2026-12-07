# Tethys R port

This directory contains the R port of `Tethys.jl`. It is a work in progress: the
Julia package is large (54 source files, ~750 KB), so the port proceeds by
subsystem and each phase is tracked in [PORTING.md](PORTING.md).

## Status

The first phase ports the core data model, configuration/CLI helpers, and
coordinate utilities. R is not installed in the development environment used for
this port, so the R sources have not been executed; they are written to mirror
the Julia control flow and are reviewed by inspection.

## Layout

- `DESCRIPTION`, `NAMESPACE` - R package metadata (`tethysr`).
- `R/types.R` - `Dimension`, `CoordinateSystem`, `TethysArray`, `TethysDataset`,
  `BackendCapabilities` as S3 classes.
- `R/config.R` - TOML configuration loading (via `RcppTOML`), saving, and the
  strict typed accessors.
- `R/cli.R` - command-line parsing and help formatting.
- `R/coordinates.R` - dimension-name standardization, axis lookup, depth
  conventions, coordinate matching, grid utilities, and CF time parsing.
- `R/backends.R` - URI scheme handling and backend capability descriptors.
- `R/crs.R` - projection descriptors, rotated local frames, vector rotations,
  UTM helpers, WKT resolution, and bilinear geographic reprojection (projected
  transforms delegate to `sf`/PROJ).
- `R/operations.R` - dataset slicing, point queries, indexing, joins,
  regridding, aggregation, and summary statistics.
- `R/storage.R` - backend registry, shared storage helpers, and the Arrow /
  GeoParquet drivers (via `arrow` and `sf`).
- `R/partitioning.R` - coordinate-column resolvers, temporal discretization,
  spatial block cross-validation, and local KDE.
- `PORTING.md` - per-source-file inventory and status.

## Usage

```r
# once the package is installed, or from this directory:
# install.packages("RcppTOML")
source("R/types.R")
source("R/config.R")
source("R/cli.R")
source("R/coordinates.R")
source("R/backends.R")

cfg <- load_config("configs/default.toml")
opts <- parse_cli_args(c("--config=configs/snowcrab.toml", "--overwrite"))
```

## Relationship to the Julia package

The R port follows the public API of `Tethys.jl` but uses idiomatic R types:
Julia structs become S3 list objects, `Dict{String,Any}` becomes named lists,
and the storage drivers map onto existing R packages (`arrow`, `ncdf4`,
`sf`/`terra`, `pizzarr`) rather than being reimplemented.
