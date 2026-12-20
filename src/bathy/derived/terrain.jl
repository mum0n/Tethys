"""
    terrain.jl

Derived terrain fields of a bathymetry product: water depth, seabed slope,
curvature, and local depth variability. They are computed once, stored beside
the elevation in the same dataset, and requested by name from sister projects.
"""

# ==============================================================================
# Declared variables
# ==============================================================================

"""
    TERRAIN_VARIABLES

Cheap standard terrain fields: `:depth`, `:slope`, `:curvature`, `:roughness`,
and `:relief`.
"""
const TERRAIN_VARIABLES = (:depth, :slope, :curvature, :roughness, :relief)

"""
    SPATIAL_RANGE_VARIABLES

Fields of the local spatial-range estimate: `:range_km` (distance at which the
depth autocovariance reaches its asymptote), `:local_variance` (m², the window
variance used for normalization), `:local_sd` (its square root, m), and
`:matern_nu` (fitted smoothness).

Computing any of them runs the same iterative estimate once.
"""
const SPATIAL_RANGE_VARIABLES = (:range_km, :local_variance, :local_sd,
                                 :matern_nu)

"""
    QUERYABLE_TERRAIN_VARIABLES

Every field `terrain_derivatives` and `request_terrain` accept:
`TERRAIN_VARIABLES` followed by `SPATIAL_RANGE_VARIABLES`.
"""
const QUERYABLE_TERRAIN_VARIABLES = (TERRAIN_VARIABLES..., SPATIAL_RANGE_VARIABLES...)

"""
    LOCAL_VARIABILITY_VARIABLES

The moving-window fields that measure local depth variability: `:roughness`
(standard deviation of depth) and `:relief` (depth range).
"""
const LOCAL_VARIABILITY_VARIABLES = (:roughness, :relief)

"""
    TERRAIN_UNITS

Units of each terrain field.
"""
const TERRAIN_UNITS = Dict{Symbol, String}(
    :depth => "m",
    :slope => "degrees",
    :curvature => "1/m",
    :roughness => "m",
    :relief => "m",
    :range_km => "km",
    :local_variance => "m^2",
    :local_sd => "m",
    :matern_nu => "",
)

# ==============================================================================
# Differential operators
# ==============================================================================

"""
    grid_metric_spacing(lon, lat) -> (dx, dy)

Grid spacing in metres for a geographic `(lon, lat)` grid:
`dx[j] = 111320 cos(lat[j]) Δlon` and `dy = 110570 Δlat`.
"""
function grid_metric_spacing(lon::AbstractVector, lat::AbstractVector)
    length(lon) >= 2 && length(lat) >= 2 || throw(ArgumentError(
        "Terrain derivatives need at least two coordinates on each axis."))
    # `abs`, so a descending axis (common in NetCDF latitude) is measured rather
    # than silently discarded by a positive-gap filter.
    dlon = median(abs.(diff(Float64.(collect(lon)))))
    dlat = median(abs.(diff(Float64.(collect(lat)))))
    dx = [111_320.0 * cosd(φ) * dlon for φ in lat]
    dy = 110_570.0 * dlat
    return (dx, dy)
end

"""
    elevation_gradient(field, dx, dy) -> (dzdx, dzdy)

Central differences with one-sided edges. `dx` is per-row (it depends on
latitude); `dy` is scalar.
"""
function elevation_gradient(field::AbstractMatrix, dx::AbstractVector, dy::Real)
    n_x, n_y = size(field)
    dzdx = zeros(Float64, n_x, n_y)
    dzdy = zeros(Float64, n_x, n_y)
    for j in 1:n_y, i in 1:n_x
        dzdx[i, j] = if i == 1
            (field[2, j] - field[1, j]) / dx[j]
        elseif i == n_x
            (field[n_x, j] - field[n_x - 1, j]) / dx[j]
        else
            (field[i + 1, j] - field[i - 1, j]) / (2 * dx[j])
        end
        dzdy[i, j] = if j == 1
            (field[i, 2] - field[i, 1]) / dy
        elseif j == n_y
            (field[i, n_y] - field[i, n_y - 1]) / dy
        else
            (field[i, j + 1] - field[i, j - 1]) / (2 * dy)
        end
    end
    return (dzdx, dzdy)
end

"""
    elevation_laplacian(field, dx, dy) -> Matrix{Float64}

Discrete Laplacian by second differences, in field units per square metre.
Positive values mark local depressions of the elevation surface.
"""
function elevation_laplacian(field::AbstractMatrix, dx::AbstractVector, dy::Real)
    n_x, n_y = size(field)
    out = zeros(Float64, n_x, n_y)
    for j in 1:n_y, i in 1:n_x
        # One-sided second differences at the edges. The earlier forms put the
        # central -2 coefficient on the boundary sample and the outer sample in
        # the interior slot, which is not a second difference at all.
        d2x = if i == 1
            (field[1, j] - 2field[2, j] + field[min(3, n_x), j]) / dx[j]^2
        elseif i == n_x
            (field[max(1, n_x - 2), j] - 2field[n_x - 1, j] + field[n_x, j]) / dx[j]^2
        else
            (field[i + 1, j] - 2field[i, j] + field[i - 1, j]) / dx[j]^2
        end
        d2y = if j == 1
            (field[i, 1] - 2field[i, 2] + field[i, min(3, n_y)]) / dy^2
        elseif j == n_y
            (field[i, max(1, n_y - 2)] - 2field[i, n_y - 1] + field[i, n_y]) / dy^2
        else
            (field[i, j + 1] - 2field[i, j] + field[i, j - 1]) / dy^2
        end
        out[i, j] = d2x + d2y
    end
    return out
end

# ==============================================================================
# Moving-window variability
# ==============================================================================

"""
    _window_values(field, i, j, window) -> Vector{Float64}

Finite values in the odd-sized window centred on `(i, j)`, clipped at edges.
"""
function _window_values(field::AbstractMatrix, i::Int, j::Int, window::Int)
    half = window ÷ 2
    values = Float64[]
    for jj in max(1, j - half):min(size(field, 2), j + half)
        for ii in max(1, i - half):min(size(field, 1), i + half)
            value = field[ii, jj]
            isfinite(value) && push!(values, value)
        end
    end
    return values
end

"""
    local_roughness(depth, window = 3) -> Matrix{Float64}

Standard deviation of depth in a moving window. Cells with fewer than two
finite neighbours are `NaN`.
"""
function local_roughness(depth::AbstractMatrix, window::Int = 3)
    out = fill(NaN, size(depth))
    for j in axes(depth, 2), i in axes(depth, 1)
        values = _window_values(depth, i, j, window)
        length(values) >= 2 && (out[i, j] = std(values))
    end
    return out
end

"""
    local_relief(depth, window = 3) -> Matrix{Float64}

Depth range (maximum minus minimum) in a moving window. Cells with no finite
neighbour are `NaN`.
"""
function local_relief(depth::AbstractMatrix, window::Int = 3)
    out = fill(NaN, size(depth))
    for j in axes(depth, 2), i in axes(depth, 1)
        values = _window_values(depth, i, j, window)
        isempty(values) || (out[i, j] = maximum(values) - minimum(values))
    end
    return out
end

# ==============================================================================
# Public derivative computation
# ==============================================================================

"""
    terrain_derivatives(elevation, lon, lat; variables = TERRAIN_VARIABLES,
                        window = 3) -> Dict{Symbol, Matrix{Float64}}

Compute the requested terrain fields from an `(lon, lat)` elevation grid in
metres (positive up):

- `:depth`: `max(0, -elevation)`, positive down;
- `:slope`: `atan(hypot(∂z/∂x, ∂z/∂y))` in degrees, metric spacing;
- `:curvature`: Laplacian of elevation in m⁻¹;
- `:roughness`: moving-window standard deviation of depth;
- `:relief`: moving-window depth range.

An unknown name raises with the declared list; `window` must be a positive odd
integer.
"""
function terrain_derivatives(
    elevation::AbstractMatrix,
    lon::AbstractVector,
    lat::AbstractVector;
    variables = TERRAIN_VARIABLES,
    window::Int = 3,
    range_options::NamedTuple = NamedTuple(),
)
    requested = Tuple(Symbol.(variables))
    for name in requested
        name in QUERYABLE_TERRAIN_VARIABLES || throw(ArgumentError(
            "Unknown terrain variable $(repr(name)). Declared: " *
            join(QUERYABLE_TERRAIN_VARIABLES, ", ") * "."))
    end
    window >= 1 && isodd(window) || throw(ArgumentError(
        "window must be a positive odd integer; got $(window)."))
    size(elevation) == (length(lon), length(lat)) || throw(ArgumentError(
        "Elevation grid $(size(elevation)) must have shape (lon, lat) = " *
        "($(length(lon)), $(length(lat)))."))

    z = Float64.(elevation)
    out = Dict{Symbol, Matrix{Float64}}()
    depth = max.(0.0, .-z)
    :depth in requested && (out[:depth] = depth)

    if :slope in requested || :curvature in requested
        dx, dy = grid_metric_spacing(lon, lat)
        dzdx, dzdy = elevation_gradient(z, dx, dy)
        :slope in requested &&
            (out[:slope] = atan.(hypot.(dzdx, dzdy)) .* (180.0 / π))
        :curvature in requested &&
            (out[:curvature] = elevation_laplacian(z, dx, dy))
    end
    :roughness in requested && (out[:roughness] = local_roughness(depth, window))
    :relief in requested && (out[:relief] = local_relief(depth, window))

    range_requested = [name for name in requested
                       if name in SPATIAL_RANGE_VARIABLES]
    if !isempty(range_requested)
        estimate = local_spatial_range(depth, lon, lat; range_options...)
        for name in range_requested
            out[name] = getproperty(estimate, name)
        end
        # The variance that normalized the estimate is stored with the range.
        if :range_km in range_requested && !(:local_variance in range_requested)
            out[:local_variance] = estimate.local_variance
        end
    end
    return out
end

"""
    _terrain_dataset(fields, lon, lat; attrs = Dict{String, Any}()) -> TethysDataset

Package computed terrain fields as a dataset sharing `:lon`/`:lat` axes.
"""
function _terrain_dataset(fields::AbstractDict, lon, lat;
                          attrs = Dict{String, Any}())
    crs = CoordinateSystem(crs = "EPSG:4326")
    d_lon = Dimension(name = :lon, size = length(lon), coords = collect(lon),
                      units = "degrees_east", dim_type = DIM_SPATIAL)
    d_lat = Dimension(name = :lat, size = length(lat), coords = collect(lat),
                      units = "degrees_north", dim_type = DIM_SPATIAL)
    variables = Dict{String, TethysArray}()
    for (name, values) in fields
        units = get(TERRAIN_UNITS, name, "")
        variables[string(name)] = TethysArray(
            values, (d_lon, d_lat), crs, Dict{String, Any}("units" => units))
    end
    merged = Dict{String, Any}("terrain_variables" => join(string.(keys(fields)), ","))
    for (k, v) in attrs
        merged[String(k)] = v
    end
    return TethysDataset(
        variables = variables,
        coords = Dict{Symbol, TethysArray}(
            :lon => TethysArray(collect(lon); dims = [d_lon]),
            :lat => TethysArray(collect(lat); dims = [d_lat]),
        ),
        dims = Dict{Symbol, Dimension}(:lon => d_lon, :lat => d_lat),
        crs = crs,
        attrs = merged,
    )
end

"""
    terrain_derivatives(ds::TethysDataset; variables = TERRAIN_VARIABLES,
                        window = 3) -> TethysDataset

Compute terrain fields from a bathymetry dataset's elevation variable and
return them as a dataset with the same axes.
"""
function terrain_derivatives(ds::TethysDataset; variables = TERRAIN_VARIABLES,
                             window::Int = 3,
                             range_options::NamedTuple = NamedTuple())
    elevation, lon, lat = dataset_elevation(ds)
    fields = terrain_derivatives(elevation, lon, lat; variables = variables,
                                 window = window, range_options = range_options)
    # Record the requested order, not `keys(fields)`: a Dict's iteration order is
    # arbitrary, so the attribute would not describe what was asked for.
    return _terrain_dataset(fields, lon, lat;
                            attrs = Dict{String, Any}(
                                "source" => ds.source,
                                "terrain_variables" => join(string.(variables), ",")))
end

"""
    add_terrain!(ds::TethysDataset; variables = TERRAIN_VARIABLES,
                 window = 3, range_options = NamedTuple()) -> TethysDataset

Compute the requested terrain fields and add them to `ds` in place, recording
the names and window in its attributes. `range_options` is forwarded to
`local_spatial_range`. Existing variables of the same name are replaced.
"""
function add_terrain!(ds::TethysDataset; variables = TERRAIN_VARIABLES,
                      window::Int = 3,
                      range_options::NamedTuple = NamedTuple())
    derived = terrain_derivatives(ds; variables = variables, window = window,
                                  range_options = range_options)
    for (name, variable) in derived.variables
        ds.variables[name] = variable
    end
    # Accumulate: a later call that adds one field must not erase the record of
    # the fields added earlier.
    existing = isempty(get(ds.attrs, "terrain_variables", "")) ? String[] :
               split(String(ds.attrs["terrain_variables"]), ',')
    ds.attrs["terrain_variables"] =
        join(unique(vcat(existing, string.(variables))), ",")
    ds.attrs["terrain_window"] = window
    return ds
end

"""
    ensure_terrain!(repo, key; variables = TERRAIN_VARIABLES, window = 3,
                    range_options = NamedTuple(), force = false,
                    verbose = true) -> BathyProduct

Make sure the stored product `key` carries the requested terrain fields,
computing and re-storing them when any are absent (or when `force`). The
product keeps its key, tier, and metadata; its variable list and checksum are
updated. `range_options` is forwarded to `local_spatial_range`.
"""
function ensure_terrain!(
    repo::BathyRepository,
    key::Symbol;
    variables = TERRAIN_VARIABLES,
    window::Int = 3,
    range_options::NamedTuple = NamedTuple(),
    force::Bool = false,
    verbose::Bool = true,
)
    product = load_product(repo, key)
    missing = [name for name in variables
               if !haskey(product.data.variables, string(name))]
    if isempty(missing) && !force
        return product
    end
    targets = force ? Tuple(Symbol.(variables)) : Tuple(missing)
    verbose && println("TethysBathy: computing terrain $(targets) for $(key)")
    add_terrain!(product.data; variables = targets, window = window,
                 range_options = range_options)
    meta = _replace_meta(product.meta; variables = dataset_variables(product.data))
    entry = product_entry(repo, key)
    return store_product!(repo, BathyProduct(meta, product.data);
                          overwrite = true, priority = entry.priority)
end

"""
    request_terrain(repo, region; variables = TERRAIN_VARIABLES, source = nothing,
                    window = 3, range_options = NamedTuple(),
                    verbose = true) -> NamedTuple

Terrain fields for a region, precomputed where possible.

The best stored product covering `region` is sliced to it; a product is
acquired first (`resolve_bathymetry`) when none covers it. Fields already
stored in the product are read directly; missing ones are computed from the
sliced elevation without rewriting the store. `range_options` is forwarded to
`local_spatial_range` when a range field is requested (for example
`(method = :tile_fft, tile_size = 41)`). Returns
`(lon, lat, fields::Dict{Symbol, Matrix{Float64}})`.
"""
function request_terrain(
    repo::BathyRepository,
    region::BathyRegion;
    variables = TERRAIN_VARIABLES,
    source = nothing,
    window::Int = 3,
    range_options::NamedTuple = NamedTuple(),
    verbose::Bool = true,
)
    region_n = normalize_region(region)
    requested = Tuple(Symbol.(variables))
    entry = _best_covering_entry(
        repo, region_n; kind = :gridded,
        source = source === nothing ? nothing : _source_key(source))
    ds = if entry === nothing
        resolve_bathymetry(region = region_n, source = source, repo = repo,
                           verbose = verbose)
    else
        _slice_to_region(load_product(repo, entry.key).data, region_n)
    end

    elevation, lon, lat = dataset_elevation(ds)
    fields = Dict{Symbol, Matrix{Float64}}()
    missing = Symbol[]
    for name in requested
        if haskey(ds.variables, string(name))
            fields[name] = Float64.(ds.variables[string(name)].data)
        else
            push!(missing, name)
        end
    end
    if !isempty(missing)
        verbose && println("TethysBathy: computing $(Tuple(missing)) on the " *
                           "requested subset")
        merge!(fields, terrain_derivatives(elevation, lon, lat;
                                           variables = missing, window = window,
                                           range_options = range_options))
    end
    return (lon = lon, lat = lat, fields = fields)
end

# ==============================================================================
# Local spatial range of depth
# ==============================================================================

const KM_PER_DEGREE_LATITUDE = 110.57
const KM_PER_DEGREE_LONGITUDE_EQUATOR = 111.32

"""
    _integral_image(field) -> Matrix{Float64}

Summed-area table with a zero first row and column, so a window sum is four
array accesses.
"""
function _integral_image(field::AbstractMatrix)
    n_x, n_y = size(field)
    table = zeros(Float64, n_x + 1, n_y + 1)
    table[2:end, 2:end] = cumsum(cumsum(Float64.(field); dims = 1); dims = 2)
    return table
end

"""
    _box_sum(table, radius) -> Matrix{Float64}

Window sums of the original field from its integral image, clipped at edges.
The four corner lookups are gathered by array indexing, so the whole window
convolution is one vectorized expression per lag rather than a scalar loop.
"""
function _box_sum(table::AbstractMatrix, radius::Int)
    n_x = size(table, 1) - 1
    n_y = size(table, 2) - 1
    i0 = [max(1, i - radius) for i in 1:n_x]       # first row of the window
    i1 = [min(n_x, i + radius) + 1 for i in 1:n_x] # exclusive upper row
    j0 = [max(1, j - radius) for j in 1:n_y]
    j1 = [min(n_y, j + radius) + 1 for j in 1:n_y]
    return table[i1, j1] .- table[i0, j1] .- table[i1, j0] .+ table[i0, j0]
end

"""
    _lag_vectors(max_radius) -> Vector{Tuple{Int, Int}}

Half-disc of integer lags up to `max_radius`, each unordered pair counted once.
"""
function _lag_vectors(max_radius::Int)
    lags = Tuple{Int, Int}[]
    for dx in 0:max_radius, dy in -max_radius:max_radius
        (dx == 0 && dy <= 0) && continue
        dx * dx + dy * dy <= max_radius^2 || continue
        push!(lags, (dx, dy))
    end
    return lags
end

"""
    _kilometres_per_degree(lon, lat) -> (km_lon, km_lat)

Per-row zonal and scalar meridional cell spacing in kilometres.
"""
function _kilometres_per_degree(lon, lat)
    d_lon = median(abs.(diff(Float64.(collect(lon)))))
    d_lat = median(abs.(diff(Float64.(collect(lat)))))
    km_lon = [KM_PER_DEGREE_LONGITUDE_EQUATOR * cosd(φ) * d_lon for φ in lat]
    km_lat = KM_PER_DEGREE_LATITUDE * d_lat
    return (km_lon, km_lat)
end

"""
    _window_variance(depth, radius) -> Matrix{Float64}

Population variance of finite depth values in the window of the given radius;
`NaN` where fewer than two values are present.
"""
function _window_variance(depth::AbstractMatrix, radius::Int)
    values = [isfinite(v) ? v : 0.0 for v in depth]
    present = Float64.(isfinite.(depth))
    sum_z = _box_sum(_integral_image(values), radius)
    sum_z2 = _box_sum(_integral_image(values .^ 2), radius)
    sum_n = _box_sum(_integral_image(present), radius)
    out = fill(NaN, size(depth))
    for j in axes(depth, 2), i in axes(depth, 1)
        n = sum_n[i, j]
        n >= 2 || continue
        m = sum_z[i, j] / n
        out[i, j] = max(0.0, sum_z2[i, j] / n - m * m)
    end
    return out
end

"""
    _binned_semivariance(depth, km_lon, km_lat, radius, n_bins, lags)

Accumulated half squared differences and pair counts per distance bin for one
window radius. Returns `(acc, cnt, width)` where `acc[i, j, b]` is the sum of
`0.5 (z_k - z_l)^2` over pairs assigned to bin `b` within the window of cell
`(i, j)`, `cnt` the pair count, and `width` the bin width in kilometres.
"""
function _binned_semivariance(depth, km_lon, km_lat, radius, n_bins, lags)
    n_x, n_y = size(depth)
    max_h = radius * hypot(maximum(km_lon), km_lat)
    width = max_h / n_bins
    acc = zeros(Float64, n_x, n_y, n_bins)
    cnt = zeros(Int32, n_x, n_y, n_bins)
    d2 = zeros(Float64, n_x, n_y)
    mask = zeros(Float64, n_x, n_y)
    for (dx, dy) in lags
        max(dx, abs(dy)) <= radius || continue
        fill!(d2, 0.0)
        fill!(mask, 0.0)
        i_hi = n_x - dx
        j_lo = max(1, 1 - dy)
        j_hi = min(n_y, n_y - dy)
        (i_hi < 1 || j_lo > j_hi) && continue
        for j in j_lo:j_hi, i in 1:i_hi
            Δ = depth[i, j] - depth[i + dx, j + dy]
            if isfinite(Δ)
                d2[i, j] = Δ * Δ
                mask[i, j] = 1.0
            end
        end
        box_d = _box_sum(_integral_image(d2), radius)
        box_m = _box_sum(_integral_image(mask), radius)
        for j in 1:n_y
            h = hypot(dx * km_lon[j], dy * km_lat)
            h > max_h && continue
            b = min(n_bins, max(1, floor(Int, h / width) + 1))
            for i in 1:n_x
                pairs = box_m[i, j]
                pairs > 0 || continue
                acc[i, j, b] += 0.5 * box_d[i, j]
                cnt[i, j, b] += Int32(round(pairs))
            end
        end
    end
    return (acc, cnt, width)
end

"""
    _matern_correlation(t, ν) -> Float64

Matérn correlation at `t = √ν h / ρ`: `2^{1-ν}/Γ(ν) t^ν K_ν(t)`.
"""
function _matern_correlation(t, ν)
    t <= 0 && return 1.0
    return (2.0^(1.0 - ν) / gamma(ν)) * t^ν * besselk(ν, t)
end

"""
    _matern_gamma(h, ρ, ν) -> Float64

Matérn semivariogram with unit sill.
"""
_matern_gamma(h, ρ, ν) = 1.0 - _matern_correlation(sqrt(ν) * h / ρ, ν)

"""
    _matern_t95(ν) -> Float64

Dimensionless `t` at which the Matérn correlation falls to 0.05, found by
bisection. The practical range is `ρ t95 / √ν`.
"""
function _matern_t95(ν)
    lo, hi = 1e-3, 100.0
    for _ in 1:80
        mid = 0.5 * (lo + hi)
        _matern_correlation(mid, ν) > 0.05 ? (lo = mid) : (hi = mid)
    end
    return 0.5 * (lo + hi)
end

"""
    _crossing(hs, gs, threshold) -> Union{Float64, Nothing}

Distance at which an empirical semivariogram first reaches `threshold`, by
linear interpolation between bins.
"""
function _crossing(hs, gs, threshold)
    isempty(hs) && return nothing
    # γ(0) = 0, so a first bin already above the threshold brackets the crossing
    # in [0, hs[1]]; the earlier loop, starting at k = 2, reported no asymptote.
    if gs[1] >= threshold
        return gs[1] > 0.0 ? (threshold / gs[1]) * hs[1] : hs[1]
    end
    for k in 2:length(hs)
        if gs[k - 1] < threshold <= gs[k]
            w = (threshold - gs[k - 1]) / (gs[k] - gs[k - 1])
            return hs[k - 1] + w * (hs[k] - hs[k - 1])
        end
    end
    return nothing
end

"""
    local_spatial_range(depth, lon, lat; radii = (2, 4, 8, 12), n_bins = 12,
                        threshold = 0.95, nu_candidates = (0.5, 1.0, 1.5, 2.5),
                        tolerance = 0.15, min_pairs = 10) -> NamedTuple

Per-cell spatial range of depth from the local semivariogram.

At each cell the window radius grows over `radii`. Inside the window the
empirical semivariogram is binned by distance,

```math
\\hat\\gamma(h) = \\frac{1}{2N(h)}\\sum_{|x_i - x_j| \\in h} (z_i - z_j)^2,
```

and normalized by the window variance
\$\\hat\\sigma^2 = \\overline{z^2} - \\bar z^2\$ (the total variance inside the
window). A Matérn correlation with smoothness \$\\nu\$ and range \$\\rho\$ is
fitted; the practical range is the distance where the normalized
semivariogram reaches `threshold` (0.95 by default), i.e. where the
correlation has decayed to 0.05. The radius grows until this range changes by
less than `tolerance` relative to the previous radius and the largest
populated bin exceeds 0.9, which is the asymptote criterion.

Returns `(range_km, matern_nu, local_variance, local_sd)`, each a matrix the
shape of `depth`; `NaN` where no asymptote was found, or where the window has
no variance.

# Arguments
- `depth::AbstractMatrix`: water depth in metres, `(lon, lat)` ordered.
- `lon::AbstractVector`, `lat::AbstractVector`: ascending axes (a regular grid
  is assumed; median spacings are used).

# Keyword Arguments
- `radii::Tuple`: increasing window radii in cells.
- `n_bins::Int`: distance bins per window.
- `threshold::Real`: normalized semivariogram level defining the range.
- `nu_candidates`: smoothness values tried by the least-squares Matérn fit.
- `tolerance::Real`: relative range stability between radii.
- `min_pairs::Int`: minimum pairs per bin for a bin to contribute.
- `method::Symbol`: `:box` for the exact per-cell sliding window, or
  `:tile_fft` for the tile autocorrelation estimator.
- `tile_size::Union{Nothing, Int}`: tile side in cells for `:tile_fft`
  (default `2R + 1`). The tile estimate is assigned to the tile centre and
  spread to cells by nearest centre, so it is smooth at tile resolution rather
  than per cell.

The `:tile_fft` method computes each tile's full autocorrelation with one 2D
FFT pair, `C(\\mathbf{h}) = \\mathcal{F}^{-1}(|\\mathcal{F}(z)|^2)`, valid-pair
counts from the transform of the tile mask, and
`\\gamma(\\mathbf{h}) = C(\\mathbf{0}) - C(\\mathbf{h})` normalized by the tile
variance. On a stationary field it agrees with the exact estimator while
replacing the per-lag box passes with two transforms per tile.

Lags are binned by distance alone, so on a strongly anisotropic field the
reported range is the direction-averaged practical range rather than the
range along the axis of maximum continuity.

The sliding-window semivariance is a box convolution, evaluated here with
summed-area tables: constant cost per cell per lag. The total cost is
\$\\mathcal{O}(N \\cdot R^2 \\cdot \\#r)\$ for \$N\$ cells and maximum radius
\$R\$, so it is meant for requested subsets rather than a whole basin. For
ranges of a hundred kilometres or more the exact lag set becomes impractical;
use `method = :tile_fft` with a `tile_size` of at least `2R + 1` cells, which
replaces the per-lag passes with two transforms per tile. In that mode only
`maximum(radii)` sets the window; the incremental radii and `tolerance` used by
the exact estimator are not consulted.
"""
function local_spatial_range(
    depth::AbstractMatrix,
    lon::AbstractVector,
    lat::AbstractVector;
    radii = (2, 4, 8, 12),
    n_bins::Int = 12,
    threshold::Real = 0.95,
    nu_candidates = (0.5, 1.0, 1.5, 2.5),
    tolerance::Real = 0.15,
    min_pairs::Int = 10,
    method::Symbol = :box,
    tile_size::Union{Nothing, Int} = nothing,
)
    size(depth) == (length(lon), length(lat)) || throw(ArgumentError(
        "Depth grid $(size(depth)) does not match axes " *
        "($(length(lon)), $(length(lat)))."))
    all(r -> isinteger(r), radii) || throw(ArgumentError(
        "radii must be integers in cells; got $(radii)."))
    window_radii = sort!(unique(Int.(collect(radii))))
    isempty(window_radii) && throw(ArgumentError("radii must not be empty."))
    all(>(0), window_radii) || throw(ArgumentError("radii must be positive."))
    n_bins >= 3 || throw(ArgumentError("n_bins must be at least 3."))
    0.0 < threshold < 1.0 || throw(ArgumentError(
        "threshold must lie in (0, 1); got $(threshold)."))
    nus = Float64.(collect(nu_candidates))
    isempty(nus) && throw(ArgumentError("nu_candidates must not be empty."))
    method in (:box, :tile_fft) || throw(ArgumentError(
        "Unknown range method $(repr(method)). Accepted: :box, :tile_fft."))

    if method === :tile_fft
        return _local_range_tile_fft(
            depth, lon, lat;
            radii = window_radii, n_bins = n_bins, threshold = threshold,
            nu_candidates = nus, min_pairs = min_pairs, tile_size = tile_size)
    end

    z = Float64.(depth)
    km_lon, km_lat = _kilometres_per_degree(lon, lat)
    lags = _lag_vectors(maximum(window_radii))
    t95 = Dict(ν => _matern_t95(ν) for ν in nus)

    n_x, n_y = size(z)
    range_km = fill(NaN, n_x, n_y)
    matern_nu = fill(NaN, n_x, n_y)
    local_variance = fill(NaN, n_x, n_y)
    previous = fill(NaN, n_x, n_y)

    for radius in window_radii
        acc, cnt, width = _binned_semivariance(z, km_lon, km_lat, radius,
                                              n_bins, lags)
        variance = _window_variance(z, radius)
        for j in 1:n_y, i in 1:n_x
            isfinite(range_km[i, j]) && continue
            σ2 = variance[i, j]
            (isfinite(σ2) && σ2 > 0) || continue

            hs = Float64[]
            gs = Float64[]
            for b in 1:n_bins
                c = cnt[i, j, b]
                c >= min_pairs || continue
                push!(hs, (b - 0.5) * width)
                push!(gs, acc[i, j, b] / c / σ2)
            end
            length(hs) >= 3 || continue
            maximum(gs) >= 0.9 || continue
            h95 = _crossing(hs, gs, threshold)
            h95 === nothing && continue

            best_nu = NaN
            best_sse = Inf
            for ν in nus
                ρ = h95 * sqrt(ν) / t95[ν]
                sse = sum((gs[k] - _matern_gamma(hs[k], ρ, ν))^2
                          for k in eachindex(hs))
                if sse < best_sse
                    best_sse = sse
                    best_nu = ν
                end
            end

            if isfinite(previous[i, j]) &&
               abs(h95 - previous[i, j]) / previous[i, j] <= tolerance
                range_km[i, j] = h95
                matern_nu[i, j] = best_nu
                local_variance[i, j] = σ2
            else
                previous[i, j] = h95
            end
        end
    end

    return (
        range_km = range_km,
        matern_nu = matern_nu,
        local_variance = local_variance,
        local_sd = sqrt.(local_variance),
    )
end

# ==============================================================================
# Tile-FFT estimator
# ==============================================================================

"""
    _tile_ranges(n, side) -> Vector{UnitRange{Int}}

Cover `1:n` with ranges of length `side`, shifting the last range back so the
cover is complete without exceeding the domain.
"""
function _tile_ranges(n::Int, side::Int)
    width = min(side, n)
    starts = collect(1:width:max(1, n - width + 1))
    last(starts) == n - width + 1 || push!(starts, n - width + 1)
    return [s:(s + width - 1) for s in unique(starts)]
end

"""
    _local_range_tile_fft(depth, lon, lat; radii, n_bins, threshold,
                          nu_candidates, min_pairs, tile_size) -> NamedTuple

Tile-FFT implementation of `local_spatial_range`: partition the grid into
tiles, obtain each tile's full semivariogram from one 2D autocorrelation, fit
the Matérn practical range, assign it to the tile centre, and spread the tile
values to cells by nearest centre. Returns the same `(range_km, matern_nu,
local_variance, local_sd)` fields as the exact estimator.
"""
function _local_range_tile_fft(
    depth::AbstractMatrix,
    lon::AbstractVector,
    lat::AbstractVector;
    radii,
    n_bins::Int,
    threshold::Real,
    nu_candidates,
    min_pairs::Int,
    tile_size::Union{Nothing, Int},
)
    n_x, n_y = size(depth)
    max_radius = maximum(radii)
    side = tile_size === nothing ? 2 * max_radius + 1 : tile_size
    side = min(side, n_x, n_y)
    side >= max_radius + 2 || throw(ArgumentError(
        "tile_size $(side) must be at least max(radii) + 2 = $(max_radius + 2)."))

    d_lon = median(abs.(diff(Float64.(collect(lon)))))
    d_lat = median(abs.(diff(Float64.(collect(lat)))))
    t95 = Dict(ν => _matern_t95(ν) for ν in nu_candidates)

    x_ranges = _tile_ranges(n_x, side)
    y_ranges = _tile_ranges(n_y, side)
    centre_x = [round(Int, (first(r) + last(r)) / 2) for r in x_ranges]
    centre_y = [round(Int, (first(r) + last(r)) / 2) for r in y_ranges]
    range_tiles = fill(NaN, length(x_ranges), length(y_ranges))
    nu_tiles = fill(NaN, size(range_tiles))
    var_tiles = fill(NaN, size(range_tiles))
    padded = nextpow(2, 2 * side)

    for (a, xr) in enumerate(x_ranges), (b, yr) in enumerate(y_ranges)
        tile = Float64.(depth[xr, yr])
        valid = isfinite.(tile)
        count(valid) >= min_pairs || continue
        μ = mean(tile[valid])
        # Population variance, matching `_window_variance` in the exact path and
        # the zero-lag covariance of the CENTRED field below.
        σ2 = mean(abs2, tile[valid] .- μ)
        (isfinite(σ2) && σ2 > 0) || continue

        values = zeros(Float64, padded, padded)
        weights = zeros(Float64, padded, padded)
        for j in axes(tile, 2), i in axes(tile, 1)
            if valid[i, j]
                # Centring is required: without it C(0) is the mean square, so a
                # field with |mean| >> sd (abyssal depth) gives a noise-dominated,
                # possibly negative semivariogram.
                values[i, j] = tile[i, j] - μ
                weights[i, j] = 1.0
            end
        end
        transform_values = fft(values)
        transform_weights = fft(weights)
        products = real(ifft(transform_values .* conj(transform_values)))
        pairs = real(ifft(transform_weights .* conj(transform_weights)))
        c0 = pairs[1, 1] > 0 ? products[1, 1] / pairs[1, 1] : NaN
        (isfinite(c0) && c0 > 0) || continue

        kx = KM_PER_DEGREE_LONGITUDE_EQUATOR * cosd(lat[centre_y[b]]) * d_lon
        ky = KM_PER_DEGREE_LATITUDE * d_lat
        max_h = max_radius * hypot(kx, ky)
        width = max_h / n_bins

        gamma = zeros(Float64, n_bins)
        weight = zeros(Int, n_bins)
        for dx in 0:max_radius, dy in -max_radius:max_radius
            (dx == 0 && dy <= 0) && continue
            dx * dx + dy * dy <= max_radius^2 || continue
            pair_count = pairs[dx + 1, mod(dy, padded) + 1]
            pair_count >= min_pairs || continue
            h = hypot(dx * kx, dy * ky)
            bin = min(n_bins, max(1, floor(Int, h / width) + 1))
            covariance = products[dx + 1, mod(dy, padded) + 1] / pair_count
            gamma[bin] += c0 - covariance
            weight[bin] += 1
        end

        hs = Float64[]
        gs = Float64[]
        for bin in 1:n_bins
            weight[bin] == 0 && continue
            push!(hs, (bin - 0.5) * width)
            push!(gs, gamma[bin] / weight[bin] / σ2)
        end
        length(hs) >= 3 || continue
        maximum(gs) >= 0.9 || continue
        h95 = _crossing(hs, gs, threshold)
        h95 === nothing && continue

        best_nu = NaN
        best_sse = Inf
        for ν in nu_candidates
            ρ = h95 * sqrt(ν) / t95[ν]
            sse = sum((gs[k] - _matern_gamma(hs[k], ρ, ν))^2 for k in eachindex(hs))
            if sse < best_sse
                best_sse = sse
                best_nu = ν
            end
        end
        range_tiles[a, b] = h95
        nu_tiles[a, b] = best_nu
        var_tiles[a, b] = σ2
    end

    i_x = [_nearest_index(centre_x, i) for i in 1:n_x]
    i_y = [_nearest_index(centre_y, j) for j in 1:n_y]
    range_km = [range_tiles[i_x[i], i_y[j]] for i in 1:n_x, j in 1:n_y]
    matern_nu = [nu_tiles[i_x[i], i_y[j]] for i in 1:n_x, j in 1:n_y]
    local_variance = [var_tiles[i_x[i], i_y[j]] for i in 1:n_x, j in 1:n_y]
    return (
        range_km = range_km,
        matern_nu = matern_nu,
        local_variance = local_variance,
        local_sd = sqrt.(local_variance),
    )
end
