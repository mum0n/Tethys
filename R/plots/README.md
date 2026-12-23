# TethysPlots R port

This directory ports the TethysPlots.jl API to R. Static figures use base R
graphics; interactive maps are standalone Leaflet HTML documents assembled as
strings. No external R package is required beyond the R distribution.

This is a source-only port: there is no `DESCRIPTION` or `NAMESPACE`, and no
package installation. Source the loader from the Tethys project root (or
from this directory):

```r
source("R/plots/TethysPlots.R")
```

The loader finds the other files relative to its own location when sourced, and
otherwise checks the working directory (or its `R/` subdirectory). It defines
nothing in the calling environment; the port functions are sourced into the
global environment.

## Files

| R file | Julia source | Contents |
| :--- | :--- | :--- |
| `TethysPlots.R` | `TethysPlots.jl` | Loader |
| `geometry.R` | Tethys geometry helpers | Polygon/centroid conversion, domain grids, Matérn-3/2 surface reconstruction, graph edge extraction, stationary distribution |
| `colors.R` | `_get_cscheme`, `_map_val_to_hex` | Palette ramps, scalar-to-colour mapping, hex/RGB conversion |
| `static.R` | `plotting.jl` | Theme, choropleths, surfaces, graphs, partitions, KDE, paths, occupancy, specialized fields, hydrodynamic diagnostics, interval time series, saving |
| `leaflet.R` | `leaflet.jl` | `LeafletMap`, HTML document generation, CRS transforms, all interactive map functions |
| `test_port.R` | `test/runtests.jl` | Smoke test |

## Conventions

- `=` assignment and roxygen-style `#'` documentation.
- Explicit `stop()` errors for invalid dimensions, unknown selectivity or
  likelihood types, missing CRS declarations, contradictory CRS declarations,
  and unsupported file formats.
- Display clipping is confined to colour mapping: out-of-range values take the
  endpoint colour, and non-finite values are slate gray (`#64748b`, matching the
  Julia interactive mapper). The data are never modified.
- JSON embedded in HTML escapes `<`, `>`, and `&` as Unicode code points so a
  data string cannot close the surrounding `<script>` element. Text
  interpolated into HTML is escaped separately.

## Implemented entry points

Static: `choropleth`, `plot_spatial_surface`, `spatial_graph_plot`,
`plot_partition`, `plot_kde_simple`, `render_paths`, `map_point_occupancy`,
`map_individual_occupancy`, `plot_hexagonal_field`, `plot_hsi_choropleth`,
`plot_diffusion_map`, `plot_residence_time_map`, `plot_advection_arrows`,
`plot_hydrodynamic_stratification`, `plot_hydrodynamic_diffusion`,
`plot_hydrodynamic_section`, `timeseries_ci`, `create_theme`, `save_plot`,
`save_plots`, `poly_xy`, `centroids_xy`, `extract_polygons`,
`extract_centroids`, `build_spatial_domain_grid`,
`reconstruct_spatial_surface`, `extract_graph_edges_and_degrees`.

Interactive: `LeafletMap`, `save_html`, `leaflet_choropleth`,
`leaflet_spatial_graph`, `leaflet_hsi_map`, `leaflet_diffusion_map`,
`leaflet_residence_time_map`, `leaflet_advection_arrows`,
`leaflet_spacetime_map`, `leaflet_current_density_map`,
`leaflet_hydrodynamic_dashboard`, `leaflet_particle_tracks`, `utm_to_lonlat`,
`lonlat_to_utm`, `CoordinateTransformer`, `build_coordinate_transformer`,
`transform_point`, `transform_polygon`, `extract_wkt`, `is_wgs84_wkt`.

## Differences from the Julia implementation

- Static functions return a `tethys_plot` object and draw immediately. The
  object stores a redraw function so `save_plot` can reproduce the figure on a
  PNG, PDF, SVG, EPS, PS, or JPEG device. When `fmt` is supplied, a known
  existing extension is replaced rather than appended.
- `create_theme` returns a named list of style attributes rather than a
  Plots.jl attribute set.
- `render_paths!` is named `render_paths` in R (R has no mutating `!`
  convention); it returns the modified plot object.
- The coordinate transformer supports WGS84 geographic coordinates and UTM
  (`EPSG:326xx`/`327xx`). Other projections raise an explicit error.
  `utm_to_lonlat` and `lonlat_to_utm` default to zone 20, kilometres, and the
  northern hemisphere, as the Julia functions do; both accept `northern`.
- Leaflet documents load Leaflet from a public CDN, as the Julia documents do.
  All project data, styles, and map logic are embedded in the HTML file.
- The hydrodynamic dashboard and current-density map expose the same layers
  and values as the Julia versions, with a simpler JavaScript layout.
- `plot_hydrodynamic_section` masks cells below the seafloor, normalizes
  negative depth coordinates, sorts depth levels, and requires the depth
  dimension of the field to match the depth coordinates exactly. Base R
  `image()` additionally requires at least two distinct transect stations and
  two depth levels, which the function checks explicitly.
- Figure text is ASCII (`N2`, `kappa_v`, `nu_v`, `pi`) so that the default
  graphics devices do not fail on Greek glyphs.
- The cubic spline is a clamped cubic with zero end derivatives. The bicubic
  selectivity form is a separable cubic interpolation.
- Colour palettes are anchor-based approximations of the Julia ColorSchemes
  ramps, not identical sampled tables.
- The stationary residence distribution uses power iteration with a
  convergence test (2000 iterations, tolerance `1e-10`) and warns when it does
  not converge.

## Testing

The smoke test runs with R 4.6.2:

```sh
Rscript R/test_port.R
```

It opens a null PDF device (so no `Rplots.pdf` is left behind) and exercises
geometry helpers, colour mapping, JSON/HTML escaping, CRS parsing and
transformations, UTM round trips with the kilometre defaults, every static plot
family, every interactive map family, HTML saving, explicit CRS failure, and
batch saving. Assertions are smoke-level checks (types plus selected numeric
invariants such as closed GeoJSON rings, stationary-distribution normalization,
and file-extension replacement) rather than exhaustive numerical validation.
