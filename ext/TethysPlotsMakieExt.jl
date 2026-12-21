"""
    TethysPlotsMakieExt

Makie methods for the bathymetry and coastline primitives declared in
TethysPlots. Loaded automatically when Makie is available.
"""
module TethysPlotsMakieExt

using Makie
using Tethys
using Tethys: TethysClimateData, TethysPlots

"""
    makie_bathymetry(lon, lat, elevation; cmap = :viridis, clims = nothing,
                     hillshade = false, contours = false, contour_levels = 8,
                     coastline = nothing, title = "Bathymetry",
                     colorbar_title = "Elevation (m)", kwargs...) -> Figure

Makie bathymetry map of an `(lon, lat)`-ordered elevation grid, with an
optional shaded-relief overlay, isobaths, and coastline. Returns a `Figure`
whose first axis holds the map and whose second column holds the colorbar.
"""
function TethysPlots.makie_bathymetry(
    lon::AbstractVector,
    lat::AbstractVector,
    elevation::AbstractMatrix;
    cmap = :viridis,
    clims = nothing,
    hillshade::Bool = false,
    contours::Bool = false,
    contour_levels::Int = 8,
    coastline = nothing,
    title::String = "Bathymetry",
    colorbar_title::Union{String, Nothing} = "Elevation (m)",
    kwargs...
)
    size(elevation) == (length(lon), length(lat)) || error(
        "Elevation grid $(size(elevation)) must have shape (lon, lat) = " *
        "($(length(lon)), $(length(lat))).")
    z = TethysPlots._float_array_nan(elevation)
    finite = filter(isfinite, z)
    isempty(finite) && error("Bathymetry grid has no finite values to plot.")
    limits = isnothing(clims) ? (minimum(finite), maximum(finite)) : clims

    fig = Makie.Figure()
    ax = Makie.Axis(
        fig[1, 1];
        title = title,
        xlabel = "Longitude",
        ylabel = "Latitude",
        aspect = Makie.DataAspect(),
    )
    hm = Makie.heatmap!(ax, lon, lat, z; colormap = cmap, colorrange = limits)

    if hillshade
        shade = TethysPlots.bathymetry_hillshade(z; lon = lon, lat = lat)
        # Mirror the Plots `:grays` overlay: lit cells are bright, shaded cells
        # are dark, both blended onto the bathymetry at constant opacity.
        Makie.heatmap!(
            ax, lon, lat, shade;
            colormap = [(0.0, 0.0, 0.0, 0.35), (1.0, 1.0, 1.0, 0.35)],
            colorrange = (0.0, 1.0),
        )
    end

    if contours
        Makie.contour!(
            ax, lon, lat, z;
            levels = contour_levels,
            color = :black,
            linewidth = 0.4,
        )
    end

    if !isnothing(coastline)
        for ring in coastline
            Makie.lines!(ax, ring.lons, ring.lats; color = :black, linewidth = 1.2)
        end
    end

    if !isnothing(colorbar_title)
        Makie.Colorbar(fig[1, 2], hm; label = colorbar_title)
    end
    return fig
end

function TethysPlots.makie_bathymetry(
    ds::TethysDataset;
    varname::AbstractString = "elevation",
    kwargs...
)
    arrays = TethysClimateData.bathymetry_arrays(ds; varname = varname)
    return TethysPlots.makie_bathymetry(arrays.lon, arrays.lat, arrays.elevation;
                                       kwargs...)
end

"""
    makie_coastline(rings; region = nothing, color = :black, linewidth = 1.0,
                    title = "Coastline", kwargs...) -> Figure

Makie map of coastline rings, one polyline per ring, optionally restricted to
a `(lon_min, lon_max, lat_min, lat_max)` window.
"""
function TethysPlots.makie_coastline(
    rings;
    region = nothing,
    color = :black,
    linewidth::Real = 1.0,
    title::String = "Coastline",
    kwargs...
)
    isempty(rings) && error("No coastline rings to plot.")
    if region !== nothing
        rings = [ring for ring in rings
                 if !(maximum(ring.lons) < region[1] || minimum(ring.lons) > region[2] ||
                      maximum(ring.lats) < region[3] || minimum(ring.lats) > region[4])]
        isempty(rings) && error("No coastline rings intersect region $(region).")
    end

    fig = Makie.Figure()
    ax = Makie.Axis(
        fig[1, 1];
        title = title,
        xlabel = "Longitude",
        ylabel = "Latitude",
        aspect = Makie.DataAspect(),
    )
    for ring in rings
        Makie.lines!(ax, ring.lons, ring.lats; color = color,
                     linewidth = linewidth, kwargs...)
    end
    if region !== nothing
        Makie.xlims!(ax, region[1], region[2])
        Makie.ylims!(ax, region[3], region[4])
    end
    return fig
end

end # module
