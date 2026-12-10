# TethysBathy scripts

Run from the `TethysBathy` project root with `julia --project=.`.

## `seed_nwa.jl`

Populates the local repository (`lakehouse/TethysBathy`) from a sounding
archive, keeping the CHS 15-arc-second native spacing. The archive is any point
table Tethys can read (GeoParquet, Arrow, or a NetCDF export with point
geometry and an elevation column).

```bash
# Full NW Atlantic soundings from the shared lakehouse, native 15 arcsec
julia --project=. scripts/seed_nwa.jl

# Explicit archive, custom key and window, replacing an existing product
julia --project=. scripts/seed_nwa.jl \
    --key=shelf_chs --region=-67,-57,42,47 --force \
    ../lakehouse/GeoData/raw/northwest_atlantic_chs_15arcsec_soundings.parquet

# Inspect the plan without writing
julia --project=. scripts/seed_nwa.jl --dry-run
```

Options: `--key`, `--source`, `--resolution-arcsec`, `--region` (west,east,south,north),
`--datum`, `--store`, `--force`, `--dry-run`.

The result is a processed-tier product with `elevation` on `:lon`/`:lat`, its
vertical datum recorded, and empty cells left `NaN`. Once it exists,
`resolve_bathymetry` in the covered domain returns it instead of fetching
ETOPO; outside the coverage the resolver uses ETOPO and says so.
