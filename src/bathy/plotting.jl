"""
    plotting.jl

Plotting entry points. The graphics themselves are TethysPlots methods; this
file only adds product- and repository-level methods to those functions and a
multi-product overview.
"""

import ..TethysPlots: plot_bathymetry, plot_coastline, makie_bathymetry, makie_coastline

"""
    plot_bathymetry(product::BathyProduct; kwargs...) -> Plots.Plot

Plot a stored gridded product. Forwards to `TethysPlots.plot_bathymetry` on
the product's dataset.
"""
function plot_bathymetry(product::BathyProduct; kwargs...)
    product.meta.kind === :coastline && throw(ArgumentError(
        "Product $(product.meta.key) is a coastline; use plot_coastline."))
    return TethysPlots.plot_bathymetry(product.data; kwargs...)
end

"""
    plot_bathymetry(repo::BathyRepository, key::Symbol; kwargs...) -> Plots.Plot

Load `key` from the repository and plot it.
"""
plot_bathymetry(repo::BathyRepository, key::Symbol; kwargs...) =
    plot_bathymetry(load_product(repo, key); kwargs...)

"""
    plot_coastline(product::BathyProduct; kwargs...) -> Plots.Plot

Plot a stored coastline product as rings.
"""
function plot_coastline(product::BathyProduct; kwargs...)
    product.meta.kind === :coastline || throw(ArgumentError(
        "Product $(product.meta.key) is a $(product.meta.kind) product, not a coastline."))
    return TethysPlots.plot_coastline(coastline_rings(product.data); kwargs...)
end

"""
    plot_coastline(repo::BathyRepository, key::Symbol; kwargs...) -> Plots.Plot

Load `key` from the repository and plot its rings.
"""
plot_coastline(repo::BathyRepository, key::Symbol; kwargs...) =
    plot_coastline(load_product(repo, key); kwargs...)

"""
    makie_bathymetry(product::BathyProduct; kwargs...)

Makie bathymetry figure for a product; available once Makie is loaded.
"""
function makie_bathymetry(product::BathyProduct; kwargs...)
    product.meta.kind === :coastline && throw(ArgumentError(
        "Product $(product.meta.key) is a coastline; use makie_coastline."))
    return TethysPlots.makie_bathymetry(product.data; kwargs...)
end

"""
    makie_coastline(product::BathyProduct; kwargs...)

Makie coastline figure for a product; available once Makie is loaded.
"""
makie_coastline(product::BathyProduct; kwargs...) =
    TethysPlots.makie_coastline(coastline_rings(product.data); kwargs...)

"""
    plot_repository(repo; tier = nothing, region = nothing, kwargs...) -> NamedTuple

Plot every gridded product in the repository (optionally filtered by tier or
region) as a named collection of `Plots.Plot` objects. Coastline products are
skipped; plot them with `plot_coastline`.
"""
function plot_repository(repo::BathyRepository; tier = nothing, region = nothing,
                         kwargs...)
    plots = NamedTuple[]
    for entry in list_products(repo; tier = tier, region = region)
        # Only coastline tables are excluded; soundings, multibeam, trackline and
        # point products are Zarr elevation fields that plot_bathymetry handles.
        kind = String(get(entry.attributes, "kind", ""))
        (kind == "coastline" || entry.format === :geoparquet) && continue
        product = load_product(repo, entry.key)
        push!(plots, NamedTuple{(entry.key,)}((plot_bathymetry(product; kwargs...),)))
    end
    isempty(plots) && throw(ArgumentError(
        "No gridded products to plot in $(repo.root)."))
    return length(plots) == 1 ? plots[1] : merge(plots...)
end
