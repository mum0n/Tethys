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

# Segment name -> file. The former per-package suites are merged under
# test/climatedata, test/plots and test/bathy.
const ALL_SEGMENTS = [:core, :storage, :api, :partitioning, :climatedata, :plots, :bathy]

const SEGMENT_FILES = Dict{Symbol, String}(
    :core         => "test_core.jl",
    :storage      => "test_storage.jl",
    :api          => "test_api.jl",
    :partitioning => "test_partitioning.jl",
    :climatedata  => joinpath("climatedata", "runtests.jl"),
    :plots        => joinpath("plots", "runtests.jl"),
    :bathy        => joinpath("bathy", "runtests.jl"),
)

# Historical segment names of the pre-merge core suite all map to :core.
const SEGMENT_ALIASES = Dict(:types => :core, :config => :core, :cli => :core, :crs => :core)

function parse_test_segments(args::Vector{String})
    isempty(args) && return ALL_SEGMENTS
    segments = Symbol[]
    for a in args
        s = Symbol(lowercase(strip(a)))
        if s in (:all, :full)
            return ALL_SEGMENTS
        end
        s = get(SEGMENT_ALIASES, s, s)
        if s in ALL_SEGMENTS
            push!(segments, s)
        else
            @warn "Unknown test segment '$a'; available: " *
                  join(sort!(string.(ALL_SEGMENTS)), ", ")
        end
    end
    return isempty(segments) ? ALL_SEGMENTS : unique(segments)
end

const ACTIVE_SEGMENTS = parse_test_segments(ARGS)
println("Running Tethys test segments: ", join(ACTIVE_SEGMENTS, ", "))

@testset "Tethys Test Suite" begin
    for seg in ACTIVE_SEGMENTS
        include(SEGMENT_FILES[seg])
    end
end
