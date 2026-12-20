"""
    quality.jl

Quality control of assimilated bathymetry: spike removal against neighbour
medians, physical depth bounds, and gap filling. Every corrective action is
counted and reported; nothing is changed silently.
"""

# ==============================================================================
# Spikes
# ==============================================================================

"""
    _neighbour_median(elev, i, j) -> Float64

Median of the finite 8-neighbour values around `(i, j)`, or `NaN` when none
are available.
"""
function _neighbour_median(elev::AbstractMatrix, i::Int, j::Int)
    values = Float64[]
    for jj in max(1, j - 1):min(size(elev, 2), j + 1)
        for ii in max(1, i - 1):min(size(elev, 1), i + 1)
            (ii == i && jj == j) && continue
            v = elev[ii, jj]
            isfinite(v) && push!(values, v)
        end
    end
    return isempty(values) ? NaN : median(values)
end

"""
    despike_bathymetry(elev; threshold) -> NamedTuple

Replace isolated spikes: a finite cell whose value deviates from the median of
its finite neighbours by more than `threshold` metres is set to that median.
`threshold <= 0` disables the test.

Returns `(elevation, replaced, n_replaced)` where `replaced` is the boolean
mask of corrected cells. The comparison uses the input field throughout, so
the result does not depend on traversal order.
"""
function despike_bathymetry(elev::AbstractMatrix; threshold::Real = 0.0)
    field = Float64.(collect(elev))
    replaced = falses(size(field))
    0 < threshold || return (elevation = field, replaced = replaced, n_replaced = 0)
    source = copy(field)
    for j in axes(source, 2), i in axes(source, 1)
        value = source[i, j]
        isfinite(value) || continue
        med = _neighbour_median(source, i, j)
        isfinite(med) || continue
        if abs(value - med) > threshold
            field[i, j] = med
            replaced[i, j] = true
        end
    end
    return (elevation = field, replaced = replaced, n_replaced = count(replaced))
end

# ==============================================================================
# Depth bounds
# ==============================================================================

"""
    enforce_depth_limits(elev; min_depth = 0.0, max_depth = Inf,
                         on_violation = :mask) -> NamedTuple

Apply the physical depth envelope.

Cells above sea level (`elev > 0`) are set to `0.0` and counted as land. For
the remaining cells the water depth is `-elev`; depths below `min_depth` or
above `max_depth` are violations. `on_violation` decides what happens to them:
`:mask` sets them to `NaN`, `:keep` leaves them and only reports, `:error`
raises with the counts. Unknown modes are rejected.

Returns `(elevation, report)` with `report` holding `n_land_clamped`,
`n_too_shallow`, `n_too_deep`, and `n_masked`.
"""
function enforce_depth_limits(
    elev::AbstractMatrix;
    min_depth::Real = 0.0,
    max_depth::Real = Inf,
    on_violation::Symbol = :mask,
)
    on_violation in (:mask, :keep, :error) || throw(ArgumentError(
        "Unknown on_violation mode $(repr(on_violation)). Accepted: :mask, " *
        ":keep, :error."))
    0.0 <= min_depth < max_depth || throw(ArgumentError(
        "Depth bounds must satisfy 0 <= min_depth < max_depth; got " *
        "$(min_depth), $(max_depth)."))

    field = Float64.(collect(elev))
    n_land = 0
    n_shallow = 0
    n_deep = 0
    n_masked = 0
    for j in axes(field, 2), i in axes(field, 1)
        value = field[i, j]
        isfinite(value) || continue
        if value > 0.0
            # Land is a separate correction; it has no water depth to test.
            field[i, j] = 0.0
            n_land += 1
            continue
        end
        depth = -value
        violated = if depth < min_depth
            n_shallow += 1
            true
        elseif depth > max_depth
            n_deep += 1
            true
        else
            false
        end
        if violated && on_violation === :mask
            field[i, j] = NaN
            n_masked += 1
        end
    end

    if on_violation === :error && (n_shallow + n_deep) > 0
        throw(ArgumentError(
            "Bathymetry violates the depth envelope [$(min_depth), $(max_depth)] m: " *
            "$(n_shallow) cells too shallow, $(n_deep) cells too deep. " *
            "Inspect the source or widen the bounds explicitly."))
    end

    return (
        elevation = field,
        report = (
            n_land_clamped = n_land,
            n_too_shallow = n_shallow,
            n_too_deep = n_deep,
            n_masked = n_masked,
        ),
    )
end

# ==============================================================================
# Gap filling
# ==============================================================================

"""
    fill_missing_elevation(elev; max_passes = 100) -> NamedTuple

Fill `NaN` cells with the mean of their finite neighbours, iteratively from
the gaps' edges inward.

Returns `(elevation, n_filled)`. A field with no finite value at all is an
error, as is a field that still has gaps after `max_passes`.
"""
function fill_missing_elevation(elev::AbstractMatrix; max_passes::Int = 100)
    field = Float64.(collect(elev))
    any(isfinite, field) || throw(ArgumentError(
        "Cannot fill a field with no finite values."))
    n_missing = count(!isfinite, field)
    n_missing == 0 && return (elevation = field, n_filled = 0)

    filled_total = 0
    for _ in 1:max_passes
        updated = copy(field)
        n_pass = 0
        for j in axes(field, 2), i in axes(field, 1)
            isfinite(field[i, j]) && continue
            values = Float64[]
            for jj in max(1, j - 1):min(size(field, 2), j + 1)
                for ii in max(1, i - 1):min(size(field, 1), i + 1)
                    v = field[ii, jj]
                    isfinite(v) && push!(values, v)
                end
            end
            if !isempty(values)
                updated[i, j] = mean(values)
                n_pass += 1
            end
        end
        field = updated
        filled_total += n_pass
        n_pass == 0 && break
        all(isfinite, field) && break
    end

    remaining = count(!isfinite, field)
    remaining == 0 || throw(ArgumentError(
        "Gap filling left $(remaining) of $(n_missing) cells unfilled after " *
        "$(max_passes) passes; the gaps are unreachable from any finite value."))
    return (elevation = field, n_filled = filled_total)
end

# ==============================================================================
# Combined quality control
# ==============================================================================

"""
    qa_bathymetry(elev; min_depth = 0.0, max_depth = Inf,
                  despike_threshold = 0.0, fill_missing = true,
                  on_violation = :mask) -> NamedTuple

Run spike removal, depth bounding, and optional gap filling in that order,
returning `(elevation, report)`.

The report records every count (`n_despiked`, `n_land_clamped`,
`n_too_shallow`, `n_too_deep`, `n_masked`, `n_filled`) and the coverage
fraction before and after, so a caller can decide whether the product is fit
to store.

Note that gap filling runs after the depth envelope: when `fill_missing` is
true, cells masked as depth violations are also refilled from their neighbours.
The counts keep the two operations distinguishable, but `on_violation = :mask`
combined with `fill_missing = true` does not leave a hole.
"""
function qa_bathymetry(
    elev::AbstractMatrix;
    min_depth::Real = 0.0,
    max_depth::Real = Inf,
    despike_threshold::Real = 0.0,
    fill_missing::Bool = true,
    on_violation::Symbol = :mask,
)
    field = Float64.(collect(elev))
    coverage_before = mean(isfinite, field)

    spike = despike_bathymetry(field; threshold = despike_threshold)
    field = spike.elevation

    limits = enforce_depth_limits(field; min_depth = min_depth,
                                  max_depth = max_depth,
                                  on_violation = on_violation)
    field = limits.elevation

    n_filled = 0
    if fill_missing
        # fill_missing_elevation errors on a field with no finite value; do not
        # bypass that error with an `any(isfinite)` guard.
        filled = fill_missing_elevation(field)
        field = filled.elevation
        n_filled = filled.n_filled
    end

    report = (
        n_despiked = spike.n_replaced,
        n_land_clamped = limits.report.n_land_clamped,
        n_too_shallow = limits.report.n_too_shallow,
        n_too_deep = limits.report.n_too_deep,
        n_masked = limits.report.n_masked,
        n_filled = n_filled,
        coverage_before = coverage_before,
        coverage_after = mean(isfinite, field),
    )
    return (elevation = field, report = report)
end
