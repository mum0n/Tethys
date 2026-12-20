"""
    makie.jl

Makie entry points for the bathymetry and coastline primitives.

The concrete methods live in the `TethysPlotsMakieExt` extension and become
available when Makie is loaded. The fallbacks below explain that requirement
instead of failing with a bare `MethodError`.
"""

"""
    makie_bathymetry(args...; kwargs...)

Makie rendering of a bathymetry field. The method is provided by the
`TethysPlotsMakieExt` extension, loaded by `using Makie` (or any Makie backend
such as `CairoMakie`). Arguments mirror `plot_bathymetry`: either
`(lon, lat, elevation)` or a `TethysDataset`.
"""
makie_bathymetry(args...; kwargs...) = error(
    "makie_bathymetry requires Makie. Run `using Makie` (or a backend such as " *
    "`using CairoMakie`) before calling it, then retry.")

"""
    makie_coastline(args...; kwargs...)

Makie rendering of coastline rings. The method is provided by the
`TethysPlotsMakieExt` extension, loaded by `using Makie`.
"""
makie_coastline(args...; kwargs...) = error(
    "makie_coastline requires Makie. Run `using Makie` (or a backend such as " *
    "`using CairoMakie`) before calling it, then retry.")
