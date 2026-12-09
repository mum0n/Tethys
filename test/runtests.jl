# ==============================================================================
#  Tethys Test Suite Orchestrator
# ==============================================================================

using Test
using CoordRefSystems
using Dates
using DataFrames
using LinearAlgebra
using SparseArrays
using Statistics
using Tethys

const ALL_SEGMENTS = [:types, :config, :cli, :crs, :storage, :api, :partitioning]

function parse_test_segments(args::Vector{String})
    isempty(args) && return ALL_SEGMENTS
    segments = Symbol[]
    for a in args
        s = Symbol(lowercase(strip(a)))
        if s in (:all, :full)
            return ALL_SEGMENTS
        elseif s in ALL_SEGMENTS
            push!(segments, s)
        end
    end
    return isempty(segments) ? ALL_SEGMENTS : segments
end

const ACTIVE_SEGMENTS = parse_test_segments(ARGS)
println("Running Tethys test segments: ", join(ACTIVE_SEGMENTS, ", "))

@testset "Tethys Test Suite" begin
    include("test_core.jl")
    include("test_storage.jl")
    include("test_api.jl")
    include("test_partitioning.jl")
end
