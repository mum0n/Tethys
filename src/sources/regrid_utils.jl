# ==============================================================================
# regrid_utils.jl -- Coordinate extraction helpers for fetched datasets
# ==============================================================================

"""
    extract_grid_coordinates(ds::TethysDataset) -> NamedTuple

Extract 1D coordinate vectors (`lons`, `lats`, `depths`) from a `TethysDataset`.

# Inputs
- `ds`: Input `TethysDataset` containing coordinate axes.

# Outputs
- `NamedTuple` with fields `(lons, lats, depths)`.
"""
function extract_grid_coordinates(ds::TethysDataset)
    # Coordinate axes are required; missing axes will raise informative exceptions.
    lons, _ = axis(ds, :lon)
    lats, _ = axis(ds, :lat)
    depths, _ = axis(ds, :depth)

    return (lons = lons, lats = lats, depths = depths)
end
