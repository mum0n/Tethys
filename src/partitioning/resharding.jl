"""
    resharding.jl

Cross-mesh field transfer and posterior sample summaries: linear resharding
operators applied to fields, draw matrices, and summary tables. Consolidated
from TethysPath and TethysBayes, which carried identical copies.
"""

"""
    summarize_sample_matrix(samples; alpha = 0.05) -> NamedTuple

Empirical posterior summary of each row of a draw matrix.

# Arguments
- `samples::AbstractMatrix{<:Real}`: matrix of shape
  \$(N_{\\text{units}} \\times N_{\\text{draws}})\$.
- `alpha::Real`: significance level of the equal-tailed interval.

# Returns
`(mean, median, std, lower, upper, samples)`, each a vector over units except
`samples`, which is returned unchanged.
"""
function summarize_sample_matrix(
    samples::AbstractMatrix{<:Real};
    alpha::Real = 0.05
)::NamedTuple
    n_units, n_samples = size(samples)
    means = vec(Statistics.mean(samples, dims = 2))
    stds = vec(Statistics.std(samples, dims = 2))
    medians = [quantile(samples[i, :], 0.5) for i in 1:n_units]
    lowers = [quantile(samples[i, :], alpha / 2.0) for i in 1:n_units]
    uppers = [quantile(samples[i, :], 1.0 - alpha / 2.0) for i in 1:n_units]

    return (
        mean = means,
        median = medians,
        std = stds,
        lower = lowers,
        upper = uppers,
        samples = samples,
    )
end

"""
    reshard_spatial_field(P, values) -> Array

Apply a transfer matrix \\(P \\in \\mathbb{R}^{N_{\\mathrm{dest}} \\times N_{\\mathrm{src}}}\\)
to a source field, \\(\\mathbf{u}_{\\mathrm{dest}} = P\\,\\mathbf{u}_{\\mathrm{src}}\\).
One-, two-, and three-dimensional arrays are supported; higher dimensions are
rejected rather than silently flattened.
"""
function reshard_spatial_field(
    P::AbstractMatrix{<:Real},
    values::AbstractArray{<:Real}
)
    nd = ndims(values)
    if nd == 1
        return Vector{Float64}(P * values)
    elseif nd == 2
        return Matrix{Float64}(P * values)
    elseif nd == 3
        s1, s2, s3 = size(values)
        flat = reshape(values, s1, s2 * s3)
        res_flat = Matrix{Float64}(P * flat)
        return reshape(res_flat, size(P, 1), s2, s3)
    else
        error("Unsupported array dimensionality ($(nd)) for reshard_spatial_field.")
    end
end

"""
    reshard_spatial_field(P, vectors::Tuple) -> Tuple

Apply the operator to every array in a tuple.
"""
function reshard_spatial_field(
    P::AbstractMatrix{<:Real},
    vectors::Tuple{Vararg{AbstractArray{<:Real}}}
)
    return map(arr -> reshard_spatial_field(P, arr), vectors)
end

"""
    reshard_spatial_field(P, summary::NamedTuple; mode = :samples,
                          alpha = 0.05) -> NamedTuple

Reshard a posterior summary table.

When `mode` is `:samples` (or `:full_mc`, `:matrix`) and the summary carries
the full `samples` matrix, the operator is applied to the draws and the table
is re-summarized, which preserves skewness and multimodality. Otherwise the
moments are transferred directly:
\\(\\bar u_{\\mathrm{dest}} = P\\bar u_{\\mathrm{src}}\\) and
\\(\\sigma^2_{\\mathrm{dest}} = \\operatorname{diag}(P\\operatorname{Diag}(\\sigma^2_{\\mathrm{src}})P^\\top)\\)
for the mean and variance (exact under independent source cells; use
`mode = :samples` to propagate cross-covariances), and the quantiles are
carried by the same linear map.

A NamedTuple that is not a summary has each array field with a matching first
dimension resharded and other fields passed through.
"""
function reshard_spatial_field(
    P::AbstractMatrix{<:Real},
    nt_or_summary::NamedTuple;
    mode::Symbol = :samples,
    alpha::Real = 0.05
)
    is_summary = hasproperty(nt_or_summary, :mean) && hasproperty(nt_or_summary, :std)

    if is_summary
        if mode in (:samples, :full_mc, :matrix) && hasproperty(nt_or_summary, :samples) &&
           !isnothing(nt_or_summary.samples) && nt_or_summary.samples isa AbstractMatrix
            U_dest = Matrix{Float64}(P * nt_or_summary.samples)
            return summarize_sample_matrix(U_dest; alpha = alpha)
        end

        mean_resharded = Vector{Float64}(P * nt_or_summary.mean)
        # Var(P x) = diag(P Cov(x) P'). Under the diagonal approximation
        # Cov(x) ~ Diagonal(std.^2), so the variance is propagated exactly for
        # independent cells; mode = :samples propagates cross-covariances
        # directly through the posterior draws.
        sd_resharded = Vector{Float64}(sqrt.(diag(
            Matrix{Float64}(P) * Diagonal(Float64.(nt_or_summary.std) .^ 2) *
            Matrix{Float64}(P)')))
        # Interval transfer needs the source bounds; without them they stay
        # undefined rather than being manufactured from a distributional
        # assumption Tethys does not import.
        lower_resharded = hasproperty(nt_or_summary, :lower) ?
            Vector{Float64}(P * nt_or_summary.lower) : fill(NaN, size(P, 1))
        upper_resharded = hasproperty(nt_or_summary, :upper) ?
            Vector{Float64}(P * nt_or_summary.upper) : fill(NaN, size(P, 1))
        median_resharded = hasproperty(nt_or_summary, :median) ?
            Vector{Float64}(P * nt_or_summary.median) : mean_resharded

        return (
            mean = mean_resharded,
            median = median_resharded,
            std = sd_resharded,
            lower = lower_resharded,
            upper = upper_resharded,
            samples = nothing,
        )
    end

    res_pairs = Pair{Symbol, Any}[]
    n_src_expected = size(P, 2)
    for (k, v) in pairs(nt_or_summary)
        if v isa AbstractArray{<:Real} && size(v, 1) == n_src_expected
            push!(res_pairs, k => reshard_spatial_field(P, v))
        elseif v isa Tuple && all(x -> x isa AbstractArray{<:Real} &&
                                     size(x, 1) == n_src_expected, v)
            push!(res_pairs, k => map(x -> reshard_spatial_field(P, x), v))
        else
            push!(res_pairs, k => v)
        end
    end
    return NamedTuple(res_pairs)
end

"""
    reshard_spatial_field(values, au_src, au_dest) -> Array

Build the transfer operator between two areal-unit partitions with
`compute_network_transfer_matrix` and apply it to `values`.
"""
function reshard_spatial_field(
    values::AbstractArray{<:Real}, au_src::NamedTuple, au_dest::NamedTuple
)
    P = compute_network_transfer_matrix(au_src, au_dest)
    return reshard_spatial_field(P, values)
end

"""
    reshard_spatial_field(vectors::Tuple, au_src, au_dest) -> Tuple

Reshard every array in a tuple between two partitions.
"""
function reshard_spatial_field(
    vectors::Tuple{Vararg{AbstractArray{<:Real}}},
    au_src::NamedTuple,
    au_dest::NamedTuple
)
    P = compute_network_transfer_matrix(au_src, au_dest)
    return reshard_spatial_field(P, vectors)
end

"""
    reshard_spatial_field(summary::NamedTuple, au_src, au_dest;
                          mode = :samples, alpha = 0.05) -> NamedTuple

Reshard a posterior summary table between two partitions.
"""
function reshard_spatial_field(
    nt_or_summary::NamedTuple,
    au_src::NamedTuple,
    au_dest::NamedTuple;
    mode::Symbol = :samples,
    alpha::Real = 0.05
)
    P = compute_network_transfer_matrix(au_src, au_dest)
    return reshard_spatial_field(P, nt_or_summary; mode = mode, alpha = alpha)
end
