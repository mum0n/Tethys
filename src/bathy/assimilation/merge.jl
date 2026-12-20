"""
    merge.jl

Overlap resolution: combine harmonized elevation layers from several sources
into one field while recording which source contributed to each cell.
"""

# ==============================================================================
# Layer container
# ==============================================================================

"""
    BathyLayer

One harmonized source layer.

# Fields
- `key::Symbol`: source key.
- `elevation::Matrix{Float64}`: `(lon, lat)`-ordered elevation in metres;
  `NaN` marks cells the source does not cover.
- `priority::Int`: preference on overlap, larger wins.
- `weight::Float64`: relative weight for `:weighted` blending.
- `datum::String`: vertical datum of the layer after offsetting.
"""
struct BathyLayer
    key::Symbol
    elevation::Matrix{Float64}
    priority::Int
    weight::Float64
    datum::String

    function BathyLayer(key::Symbol, elevation::AbstractMatrix, priority::Int,
                        weight::Float64, datum::AbstractString)
        weight >= 0.0 || throw(ArgumentError(
            "Layer $(key) has negative weight $(weight)."))
        return new(key, Float64.(elevation), priority, Float64(weight), String(datum))
    end
end

"""
    _check_layer_shapes(layers)

Raise unless every layer is a matrix of the same shape.
"""
function _check_layer_shapes(layers)
    isempty(layers) && throw(ArgumentError("At least one layer is required."))
    shape = size(first(layers).elevation)
    for layer in layers
        size(layer.elevation) == shape || throw(ArgumentError(
            "Layer $(layer.key) has shape $(size(layer.elevation)); expected " *
            "$(shape) from layer $(first(layers).key). Harmonize before merging."))
    end
    return shape
end

# ==============================================================================
# Merging
# ==============================================================================

"""
    merge_layers(layers; blend = :priority) -> NamedTuple

Combine layers into `(elevation, source_index, counts, keys)`.

- `:priority`: the available layer with the highest `priority` wins each
  cell; ties keep the earlier layer.
- `:weighted`: weight-normalized mean of the available layers with positive
  weight. A cell where every available layer has zero weight is an error.
- `:mean`: unweighted mean of the available layers.
- `:maximum_depth`: the deepest (most negative) available elevation.
- `:minimum_depth`: the shallowest available elevation.

`source_index[i, j]` is the position in `layers` that determined the cell, or
`0` where no layer covers it. It is filled for `:priority` (the winning layer)
and for `:maximum_depth`/`:minimum_depth`; the averaging blends (`:weighted`,
`:mean`) have no single determining layer and leave it `0`. `counts` maps each
source key to the number of cells it contributed to (positive-weight layers
only, for `:weighted`). Cells no layer covers are `NaN`.
"""
function merge_layers(layers::AbstractVector{BathyLayer}; blend::Symbol = :priority)
    shape = _check_layer_shapes(layers)
    blend in (:priority, :weighted, :mean, :maximum_depth, :minimum_depth) ||
        throw(ArgumentError("Unknown blend method $(repr(blend))."))

    n_lon, n_lat = shape
    merged = fill(NaN, shape)
    source_index = zeros(Int, shape)
    counts = Dict{Symbol, Int}(layer.key => 0 for layer in layers)

    if blend === :priority
        best_priority = fill(typemin(Int), shape)
        for (idx, layer) in enumerate(layers)
            for j in 1:n_lat, i in 1:n_lon
                value = layer.elevation[i, j]
                isfinite(value) || continue
                if layer.priority > best_priority[i, j]
                    best_priority[i, j] = layer.priority
                    merged[i, j] = value
                    source_index[i, j] = idx
                end
            end
        end
        for idx in source_index
            idx > 0 && (counts[layers[idx].key] += 1)
        end
    elseif blend === :weighted
        weight_sum = zeros(shape)
        value_sum = zeros(shape)
        for layer in layers
            for j in 1:n_lat, i in 1:n_lon
                value = layer.elevation[i, j]
                (isfinite(value) && layer.weight > 0.0) || continue
                weight_sum[i, j] += layer.weight
                value_sum[i, j] += layer.weight * value
            end
        end
        for j in 1:n_lat, i in 1:n_lon
            if weight_sum[i, j] > 0.0
                merged[i, j] = value_sum[i, j] / weight_sum[i, j]
            elseif any(isfinite(l.elevation[i, j]) for l in layers)
                throw(ArgumentError(
                    "Weighted blend at cell ($(i), $(j)) has available sources " *
                    "but all weights are zero. Assign a positive weight."))
            end
        end
        for layer in layers
            # Only cells the layer actually contributed to: a zero-weight layer
            # is excluded from the blend and must not be counted as a source.
            layer.weight > 0.0 &&
                (counts[layer.key] += count(isfinite, layer.elevation))
        end
    elseif blend === :mean
        value_sum = zeros(shape)
        n_sum = zeros(Int, shape)
        for layer in layers
            for j in 1:n_lat, i in 1:n_lon
                value = layer.elevation[i, j]
                isfinite(value) || continue
                value_sum[i, j] += value
                n_sum[i, j] += 1
            end
        end
        for j in 1:n_lat, i in 1:n_lon
            n_sum[i, j] > 0 && (merged[i, j] = value_sum[i, j] / n_sum[i, j])
        end
        for layer in layers
            counts[layer.key] += count(isfinite, layer.elevation)
        end
    else
        # maximum_depth keeps the smallest elevation; minimum_depth the largest.
        for (idx, layer) in enumerate(layers)
            for j in 1:n_lat, i in 1:n_lon
                value = layer.elevation[i, j]
                isfinite(value) || continue
                if !isfinite(merged[i, j])
                    merged[i, j] = value
                    source_index[i, j] = idx
                elseif blend === :maximum_depth
                    if value < merged[i, j]
                        merged[i, j] = value
                        source_index[i, j] = idx
                    end
                else
                    if value > merged[i, j]
                        merged[i, j] = value
                        source_index[i, j] = idx
                    end
                end
            end
        end
        for layer in layers
            counts[layer.key] += count(isfinite, layer.elevation)
        end
    end

    return (
        elevation = merged,
        source_index = source_index,
        counts = counts,
        keys = [layer.key for layer in layers],
    )
end

"""
    coverage_fraction(layers) -> Float64

Fraction of the merged grid covered by at least one layer.
"""
function coverage_fraction(layers::AbstractVector{BathyLayer})
    shape = _check_layer_shapes(layers)
    covered = falses(shape)
    for layer in layers
        covered .|= isfinite.(layer.elevation)
    end
    return mean(covered)
end
