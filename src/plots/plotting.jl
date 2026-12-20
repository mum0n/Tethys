"""
    plotting.jl

Unified static and interactive plotting library for the Tethys modeling ecosystem.
Provides publication-grade spatial maps, discrete tessellation choropleths, continuous
random field surfaces, vector drift fields, hydrodynamic water-column diagnostics, and
time series credible interval ribbons.
"""

# =============================================================================
# Section 1: Geometric & Theme Helpers
# =============================================================================

# Canonical polygon decomposition and centroid extraction routines are provided by Tethys

# Color scheme resolution (_get_cscheme, _map_color_from_range) and Markov stationary
# distribution (_stationary_distribution) are shared with leaflet.jl.

# Continuous plotting paths mask non-finite entries, so `missing` in a numeric
# field is normalized to NaN rather than raising a MethodError.
_missing_to_nan(v) = (v === missing || v === nothing) ? NaN : v

function _float_array_nan(a)
    return Float64[_missing_to_nan(v) for v in a]
end

# Areal-unit containers may be NamedTuples or Dicts; both spellings are accepted.
function _au_get(au, key::Symbol, default = nothing)
    if au isa AbstractDict
        return get(au, key, default)
    elseif au !== nothing && hasproperty(au, key)
        return getproperty(au, key)
    end
    return default
end

function _au_first(au, keys)
    for k in keys
        v = _au_get(au, k)
        !isnothing(v) && return v
    end
    return nothing
end

function _normalize_lonlat_axis(v::Symbol, name::AbstractString)
    v in (:lon, :longitude) && return :lon
    v in (:lat, :latitude) && return :lat
    throw(ArgumentError(
        "$name must be :lon, :longitude, :lat or :latitude; got $(repr(v))."))
end

# Physical depth magnitude: TethysFlow stores depths as negative elevations,
# deepest first, so z <= 0 is flipped to positive-downward depth.
function _depth_metric(z::AbstractVector)
    zf = _float_array_nan(z)
    finite = filter(isfinite, zf)
    isempty(finite) && return zf
    if all(v -> v <= 0.0, finite)
        return abs.(zf)
    elseif all(v -> v >= 0.0, finite)
        return zf
    end
    throw(ArgumentError(
        "Depth coordinates mix positive and negative values: $(zf). " *
        "Use one sign convention (elevation <= 0 or depth >= 0)."
    ))
end

# Ascending positive-downward depth plus the permutation from sorted position
# to stored index, so level 1 is always the shallowest stored level.
function _sorted_depth_axis(z::AbstractVector)
    metric = _depth_metric(z)
    order = sortperm(metric)
    return metric[order], order
end

"""
    _resolve_static_aspect_ratio(ys; is_geo = nothing, au = nothing, aspect_ratio = nothing)

Determines the plot aspect ratio for static spatial maps. When `aspect_ratio` is
explicitly provided, it is returned unchanged. When geographic coordinates are
declared (`is_geo = true` or WGS84 WKT metadata in `au`), returns `1 / cosd(mean_lat)`
so east-west and north-south physical distances match at the domain's mean latitude.
Otherwise defaults to `:equal`.
"""
function _resolve_static_aspect_ratio(
    ys::AbstractVector{<:Real};
    is_geo::Union{Nothing, Bool} = nothing,
    au = nothing,
    aspect_ratio = nothing
)
    if !isnothing(aspect_ratio)
        return aspect_ratio
    end
    geo_flag = if !isnothing(is_geo)
        is_geo
    elseif !isnothing(au)
        wkt = extract_wkt(au)
        !isnothing(wkt) && is_wgs84_wkt(wkt)
    else
        false
    end
    if geo_flag
        finite_ys = Float64[y for y in ys if isfinite(_missing_to_nan(y))]
        if !isempty(finite_ys)
            c = cosd(mean(finite_ys))
            if c > 1e-3
                return 1.0 / c
            end
        end
    end
    return :equal
end

"""
    create_theme(; fontsize=10, titlefontsize=12, font="DejaVu Sans", size=(900,600))

Returns a `NamedTuple` of standard plotting attributes for pass-through to Plots functions.
"""
function create_theme(;
    fontsize::Int = 10,
    titlefontsize::Int = 12,
    font::String = "DejaVu Sans",
    size::Tuple{Int, Int} = (900, 600)
)
    return (;
        legendfontsize = fontsize,
        guidefontsize = fontsize,
        tickfontsize = max(8, fontsize - 1),
        titlefontsize = titlefontsize,
        fontfamily = font,
        size = size
    )
end

# =============================================================================
# Section 2: Spatial Primitives (Choropleth, Mesh, Surface)
# =============================================================================

"""
    _nice_scale_length(target::Real) -> Float64

Rounds `target` to the nearest 1, 2, or 5 times a power of ten, for scale-bar
and axis lengths. Non-finite or non-positive targets return `1.0`.
"""
function _nice_scale_length(target::Real)::Float64
    t = Float64(target)
    if !isfinite(t) || t <= 0.0
        return 1.0
    end
    exp10 = floor(log10(t))
    base = 10.0^exp10
    frac = t / base
    nice = if frac < 1.5
        1.0
    elseif frac < 3.5
        2.0
    elseif frac < 7.5
        5.0
    else
        10.0
    end
    return nice * base
end

"""
    add_scale_bar!(p::Plots.Plot; is_geo::Bool = false, units::String = "",
                   position::Symbol = :bottomleft, fraction::Real = 0.2,
                   color = :black, fontsize::Int = 9)

Draws a cartographic scale bar in a corner of an existing static `Plots.Plot`.
When `is_geo = true`, horizontal degrees are converted to kilometres at the plot's
mean latitude (`111.32 * cosd(mean_lat)` km per degree).
"""
function add_scale_bar!(
    p::Plots.Plot;
    is_geo::Bool = false,
    units::String = "",
    position::Symbol = :bottomleft,
    fraction::Real = 0.2,
    color = :black,
    fontsize::Int = 9
)
    if !(position in (:bottomleft, :bottomright, :topleft, :topright))
        throw(ArgumentError(
            "position must be :bottomleft, :bottomright, :topleft, or :topright; got $(repr(position))."
        ))
    end
    if !(0.02 <= fraction <= 0.6)
        throw(ArgumentError("fraction must lie in [0.02, 0.6], got $fraction."))
    end

    xl = Plots.xlims(p)
    yl = Plots.ylims(p)
    dx = Float64(xl[2] - xl[1])
    dy = Float64(yl[2] - yl[1])
    if dx <= 0.0 || dy <= 0.0
        return p
    end

    if is_geo
        mean_lat = 0.5 * (Float64(yl[1]) + Float64(yl[2]))
        km_per_deg = max(111.32 * cosd(mean_lat), 1e-6)
        target_km = dx * Float64(fraction) * km_per_deg
        if target_km < 1.0
            nice_m = _nice_scale_length(target_km * 1000.0)
            bar_dx = (nice_m / 1000.0) / km_per_deg
            lbl = "$(round(Int, nice_m)) m"
        else
            nice_km = _nice_scale_length(target_km)
            bar_dx = nice_km / km_per_deg
            lbl = nice_km >= 1.0 && isinteger(nice_km) ? "$(Int(nice_km)) km" : "$(_format_scalar(nice_km)) km"
        end
    else
        nice_len = _nice_scale_length(dx * Float64(fraction))
        bar_dx = nice_len
        num_str = isinteger(nice_len) && abs(nice_len) < 1e6 ? string(Int(nice_len)) : _format_scalar(nice_len)
        lbl = isempty(units) ? num_str : "$num_str $units"
    end

    pad_x = 0.05 * dx
    pad_y = 0.06 * dy
    tick_h = 0.015 * dy

    x0 = (position == :bottomleft || position == :topleft) ?
        Float64(xl[1]) + pad_x : Float64(xl[2]) - pad_x - bar_dx
    x1 = x0 + bar_dx
    y0 = (position == :bottomleft || position == :bottomright) ?
        Float64(yl[1]) + pad_y : Float64(yl[2]) - pad_y - 2.0 * tick_h

    Plots.plot!(p, [x0, x1], [y0, y0]; color = color, lw = 2.2, label = nothing)
    Plots.plot!(p, [x0, x0], [y0 - tick_h, y0 + tick_h]; color = color, lw = 1.4, label = nothing)
    Plots.plot!(p, [x1, x1], [y0 - tick_h, y0 + tick_h]; color = color, lw = 1.4, label = nothing)
    Plots.annotate!(
        p, 0.5 * (x0 + x1), y0 + 2.2 * tick_h,
        Plots.text(lbl, fontsize, color, :center)
    )
    return p
end

"""
    add_north_arrow!(p::Plots.Plot; position::Symbol = :topright,
                     color = :black, fontsize::Int = 10)

Draws a proportional north arrow and `"N"` indicator in a corner of an existing
static `Plots.Plot`.
"""
function add_north_arrow!(
    p::Plots.Plot;
    position::Symbol = :topright,
    color = :black,
    fontsize::Int = 10
)
    if !(position in (:bottomleft, :bottomright, :topleft, :topright))
        throw(ArgumentError(
            "position must be :bottomleft, :bottomright, :topleft, or :topright; got $(repr(position))."
        ))
    end
    xl = Plots.xlims(p)
    yl = Plots.ylims(p)
    dx = Float64(xl[2] - xl[1])
    dy = Float64(yl[2] - yl[1])
    if dx <= 0.0 || dy <= 0.0
        return p
    end

    pad_x = 0.07 * dx
    pad_y = 0.08 * dy
    ah = 0.08 * dy
    aw = 0.022 * dx

    cx = (position == :topright || position == :bottomright) ?
        Float64(xl[2]) - pad_x : Float64(xl[1]) + pad_x
    cy_base = (position == :topright || position == :topleft) ?
        Float64(yl[2]) - pad_y - ah : Float64(yl[1]) + pad_y

    xs_poly = [cx, cx + aw, cx, cx - aw, cx]
    ys_poly = [cy_base + ah, cy_base, cy_base + 0.25 * ah, cy_base, cy_base + ah]
    Plots.plot!(
        p, xs_poly, ys_poly;
        seriestype = :shape,
        fillcolor = color,
        linecolor = color,
        lw = 0.8,
        label = nothing
    )
    Plots.annotate!(
        p, cx, cy_base + ah + 0.03 * dy,
        Plots.text("N", fontsize, color, :center)
    )
    return p
end

"""
    _choropleth_categorical_impl(polygons, values; cmap = :tab10, levels = nothing,
                                 title = "", border_color = :black, lw = 0.4,
                                 closed = true, is_geo = nothing, au = nothing,
                                 aspect_ratio = nothing, show_scale_bar = false,
                                 show_north_arrow = false, theme_kwargs = NamedTuple(),
                                 kwargs...)

Internal rendering function generating a static categorical choropleth with a discrete
legend using Plots.jl.
"""
function _choropleth_categorical_impl(
    polygons,
    values;
    cmap = :tab10,
    levels = nothing,
    title::String = "",
    border_color = :black,
    lw::Real = 0.4,
    closed::Bool = true,
    is_geo::Union{Nothing, Bool} = nothing,
    au = nothing,
    aspect_ratio = nothing,
    show_scale_bar::Bool = false,
    show_north_arrow::Bool = false,
    theme_kwargs = NamedTuple(),
    kwargs...
)
    n = length(polygons)
    @assert length(values) == n "length(values) ($(length(values))) must equal length(polygons) ($n)"

    cat_info = _prepare_categorical_field(values, cmap; levels = levels)

    all_ys = Float64[]
    for poly in polygons, pt in poly
        if length(pt) >= 2
            y = _missing_to_nan(pt[2])
            isfinite(y) && push!(all_ys, Float64(y))
        end
    end
    eff_aspect = _resolve_static_aspect_ratio(
        all_ys; is_geo = is_geo, au = au, aspect_ratio = aspect_ratio
    )

    p = Plots.plot(
        aspect_ratio = eff_aspect,
        title = title,
        legend = :outertopright;
        theme_kwargs...,
        kwargs...
    )

    labeled = Set{String}()
    missing_labeled = false

    for (i, poly) in enumerate(polygons)
        length(poly) < 3 && continue
        xs, ys = poly_xy(poly)
        if closed && !isempty(xs) && (xs[1], ys[1]) != (xs[end], ys[end])
            push!(xs, xs[1])
            push!(ys, ys[1])
        end
        isempty(xs) && continue

        cat_val = cat_info.cats[i]
        if isnothing(cat_val)
            lbl = missing_labeled ? nothing : "No data"
            missing_labeled = true
            fillcolor = RGB(0.9, 0.9, 0.9)
        else
            lbl = (cat_val in labeled) ? nothing : cat_val
            push!(labeled, cat_val)
            fillcolor = cat_info.level_rgb[cat_val]
        end

        Plots.plot!(
            p, xs, ys,
            seriestype = :shape,
            fillcolor = fillcolor,
            linecolor = border_color,
            lw = lw,
            alpha = 0.95,
            label = lbl
        )
    end

    geo_flag = is_geo === true || (!isnothing(au) && is_wgs84_wkt(extract_wkt(au)))
    show_scale_bar && add_scale_bar!(p; is_geo = geo_flag)
    show_north_arrow && add_north_arrow!(p)

    return p
end

"""
    _choropleth_impl(polygons, values; cmap=:viridis, vmin=nothing, vmax=nothing,
                     clims=nothing, center_zero=false, show_colorbar=true,
                     title="", border_color=:black, border_alpha=0.6,
                     lw=0.4, closed=true, theme_kwargs=NamedTuple(),
                     colorbar_label=nothing, kwargs...)

Internal rendering function generating a static polygon choropleth figure using Plots.jl.
Dispatches to the categorical renderer when `values` is non-numeric (or
`categorical = true`), otherwise prepares the continuous field through
`_prepare_continuous_field`.
"""
function _choropleth_impl(
    polygons,
    values;
    cmap = :viridis,
    vmin = nothing,
    vmax = nothing,
    clims = nothing,
    center_zero::Bool = false,
    scale::Symbol = :linear,
    categorical::Bool = false,
    levels = nothing,
    values_sd = nothing,
    uncertainty_mode::Symbol = :alpha,
    show_colorbar::Bool = true,
    title::String = "",
    border_color = :black,
    border_alpha::Real = 0.6,
    lw::Real = 0.4,
    closed::Bool = true,
    is_geo::Union{Nothing, Bool} = nothing,
    au = nothing,
    aspect_ratio = nothing,
    show_scale_bar::Bool = false,
    show_north_arrow::Bool = false,
    theme_kwargs = NamedTuple(),
    colorbar_label::Union{Nothing, String} = nothing,
    kwargs...
)
    if _is_categorical_values(values, categorical)
        return _choropleth_categorical_impl(
            polygons, values;
            cmap = cmap,
            levels = levels,
            title = title,
            border_color = border_color,
            lw = lw,
            closed = closed,
            is_geo = is_geo,
            au = au,
            aspect_ratio = aspect_ratio,
            show_scale_bar = show_scale_bar,
            show_north_arrow = show_north_arrow,
            theme_kwargs = theme_kwargs,
            kwargs...
        )
    end

    n = length(polygons)
    @assert length(values) == n "length(values) ($(length(values))) must equal length(polygons) ($n)"

    if !(uncertainty_mode in (:alpha, :side_by_side))
        throw(ArgumentError(
            "uncertainty_mode must be :alpha or :side_by_side, got $(repr(uncertainty_mode))."
        ))
    end

    sd_values = isnothing(values_sd) ? nothing : _float_array_nan(values_sd)

    if !isnothing(sd_values) && uncertainty_mode == :side_by_side
        _prepare_uncertainty_alphas(sd_values, n)
        p_main = _choropleth_impl(
            polygons, values;
            cmap = cmap, vmin = vmin, vmax = vmax, clims = clims,
            center_zero = center_zero, scale = scale,
            show_colorbar = show_colorbar,
            title = isempty(title) ? "Estimate" : title,
            border_color = border_color, border_alpha = border_alpha,
            lw = lw, closed = closed, is_geo = is_geo, au = au,
            aspect_ratio = aspect_ratio, show_scale_bar = show_scale_bar,
            show_north_arrow = show_north_arrow, theme_kwargs = theme_kwargs,
            colorbar_label = colorbar_label, kwargs...
        )
        p_sd = _choropleth_impl(
            polygons, values_sd;
            cmap = :YlOrRd, clims = :extrema,
            show_colorbar = show_colorbar,
            title = "Uncertainty (SD)",
            border_color = border_color, border_alpha = border_alpha,
            lw = lw, closed = closed, is_geo = is_geo, au = au,
            aspect_ratio = aspect_ratio, theme_kwargs = theme_kwargs,
            colorbar_label = "SD", kwargs...
        )
        return Plots.plot(p_main, p_sd; layout = (1, 2), size = (1200, 500))
    end

    field = _prepare_continuous_field(
        _float_array_nan(values); clims = clims, vmin = vmin, vmax = vmax,
        center_zero = center_zero, scale = scale
    )
    work_vals = field.work_vals
    mask = field.mask
    vmin_w, vmax_w = field.vmin, field.vmax

    sd_info = _prepare_uncertainty_alphas(sd_values, n; min_alpha = 0.25, max_alpha = 0.95)

    all_ys = Float64[]
    for poly in polygons, pt in poly
        if length(pt) >= 2
            y = _missing_to_nan(pt[2])
            isfinite(y) && push!(all_ys, Float64(y))
        end
    end
    eff_aspect = _resolve_static_aspect_ratio(
        all_ys; is_geo = is_geo, au = au, aspect_ratio = aspect_ratio
    )
    geo_flag = is_geo === true || (!isnothing(au) && is_wgs84_wkt(extract_wkt(au)))

    if !any(mask)
        p = Plots.plot(
            aspect_ratio = eff_aspect,
            title = title,
            legend = false;
            theme_kwargs...,
            kwargs...
        )
        for poly in polygons
            if length(poly) < 3
                continue
            end
            xs, ys = poly_xy(poly)
            if closed && !isempty(xs) && (xs[1], ys[1]) != (xs[end], ys[end])
                push!(xs, xs[1])
                push!(ys, ys[1])
            end
            if !isempty(xs)
                Plots.plot!(
                    p, xs, ys,
                    seriestype = :shape,
                    fillcolor = :white,
                    linecolor = border_color,
                    lw = lw,
                    alpha = border_alpha,
                    label = nothing
                )
            end
        end
        show_scale_bar && add_scale_bar!(p; is_geo = geo_flag)
        show_north_arrow && add_north_arrow!(p)
        return p
    end

    effective_cmap = (center_zero && cmap === :viridis) ? :RdBu : cmap
    cs = _get_cscheme(effective_cmap)
    cb_grad = Plots.cgrad(cs.colors)

    p = Plots.plot(
        aspect_ratio = eff_aspect,
        title = title,
        legend = false;
        theme_kwargs...,
        kwargs...
    )

    for (i, poly) in enumerate(polygons)
        if length(poly) < 3
            continue
        end
        xs, ys = poly_xy(poly)
        if closed && !isempty(xs) && (xs[1], ys[1]) != (xs[end], ys[end])
            push!(xs, xs[1])
            push!(ys, ys[1])
        end
        if !isempty(xs)
            fillcolor = mask[i] ?
                _map_color_from_range(cs, work_vals[i], vmin_w, vmax_w) :
                RGB(0.9, 0.9, 0.9)
            fill_a = mask[i] ? sd_info.alphas[i] : 0.95
            Plots.plot!(
                p, xs, ys,
                seriestype = :shape,
                fillcolor = fillcolor,
                linecolor = border_color,
                lw = lw,
                fillalpha = fill_a,
                label = nothing
            )
        end
    end

    if show_colorbar && abs(vmax_w - vmin_w) > 1e-12
        Plots.scatter!(
            p, [NaN], [NaN],
            zcolor = [vmin_w],
            clims = (vmin_w, vmax_w),
            markersize = 0,
            markeralpha = 0,
            c = cb_grad,
            colorbar = true,
            label = nothing
        )
        eff_cb_lbl = if scale == :log10
            isnothing(colorbar_label) ? "log10(value)" : "log10($colorbar_label)"
        else
            colorbar_label
        end
        if eff_cb_lbl !== nothing
            Plots.plot!(p, colorbar_title = eff_cb_lbl)
        end
    end

    show_scale_bar && add_scale_bar!(p; is_geo = geo_flag)
    show_north_arrow && add_north_arrow!(p)

    return p
end

"""
    choropleth(polygons, values; mode=:plots, kwargs...)
    choropleth(values, polygons; mode=:plots, kwargs...)

Creates a high-quality choropleth map from spatial `polygons` and aligned numeric `values`.
Supports automated percentile-based scaling, divergent center-zero palettes, custom themes,
and interactive Leaflet HTML dashboard generation via `mode=:leaflet`.

# Inputs
- `polygons`: Collection of polygon vertex sequences.
- `values`: Numerical vector aligned with `polygons`.

# Keyword Arguments
- `mode::Symbol`: Backend mode (`:plots` for static vector graphic, `:leaflet` for HTML).
- `cmap::Symbol`: Colormap symbol (e.g. `:viridis`, `:plasma`, `:RdBu`).
- `clims::Tuple`: Explicit value limits `(vmin, vmax)`.
- `center_zero::Bool`: When `true`, symmetrically centers colormap about 0.
- `show_colorbar::Bool`: Whether to render a value colorbar.
- `title::String`: Plot title.

# Outputs
- `Plots.Plot` or `LeafletMap`.
"""
function choropleth(
    polygons::AbstractVector{<:AbstractVector},
    values::AbstractVector;
    mode::Symbol = :plots,
    kwargs...
)
    if mode == :leaflet || mode == :html
        return leaflet_choropleth(polygons, values; kwargs...)
    end
    return _choropleth_impl(polygons, values; kwargs...)
end

function choropleth(
    values::AbstractVector{<:Real},
    polygons::AbstractVector{<:AbstractVector};
    mode::Symbol = :plots,
    kwargs...
)
    if mode == :leaflet || mode == :html
        return leaflet_choropleth(polygons, values; kwargs...)
    end
    return _choropleth_impl(polygons, values; kwargs...)
end

# Canonical spatial domain grid and continuous surface interpolation routines are provided by Tethys

"""
    plot_spatial_surface(coords, values; grid_res=150, ext_factor=0.05,
                         length_scale=nothing, cmap=:viridis, show_points=true,
                         show_contours=false,
                         title="Continuous Spatial Random Field",
                         colorbar_title=nothing, polygons=nothing,
                         point_color=:white, point_size=2.5, point_alpha=0.6,
                         clims=nothing, is_geo=nothing, aspect_ratio=nothing,
                         theme_kwargs=NamedTuple(), kwargs...)

Renders a smooth continuous random surface over the spatial domain as a high-resolution
heatmap, with optional contour lines, boundary polygon overlays, and observation markers.

`length_scale` sets the Matérn correlation length of the surface reconstruction (auto
estimated when `nothing`); `is_geo` declares whether coordinates are longitudes and
latitudes, and `aspect_ratio` overrides the resulting axis aspect (default `:equal`, or
`1 / cosd(mean_lat)` for geographic coordinates).
"""
function plot_spatial_surface(
    coords::AbstractMatrix{<:Real},
    values::AbstractVector{<:Real};
    grid_res::Int = 150,
    ext_factor::Real = 0.05,
    length_scale::Union{Real, Nothing} = nothing,
    cmap = :viridis,
    show_points::Bool = true,
    show_contours::Bool = false,
    title::String = "Continuous Spatial Random Field",
    colorbar_title::Union{String, Nothing} = nothing,
    polygons = nothing,
    point_color = :white,
    point_size::Real = 2.5,
    point_alpha::Real = 0.6,
    clims = nothing,
    is_geo::Union{Nothing, Bool} = nothing,
    aspect_ratio = nothing,
    theme_kwargs = NamedTuple(),
    kwargs...
)
    c_mat = Matrix{Float64}(coords)
    v_vec = vec(_float_array_nan(values))

    recon = reconstruct_spatial_surface(
        c_mat, v_vec;
        grid_res = grid_res,
        ext_factor = ext_factor,
        length_scale = length_scale
    )
    grid_x, grid_y, Z = recon.grid_x, recon.grid_y, recon.surface

    c_limits = if !isnothing(clims)
        clims
    else
        valid_z = filter(isfinite, Z)
        !isempty(valid_z) ? (minimum(valid_z), maximum(valid_z)) : (0.0, 1.0)
    end

    cs = _get_cscheme(cmap)
    cb_grad = Plots.cgrad(cs.colors)
    eff_aspect = _resolve_static_aspect_ratio(
        grid_y; is_geo = is_geo, aspect_ratio = aspect_ratio
    )

    p = Plots.heatmap(
        grid_x, grid_y, Z';
        c = cb_grad,
        clims = c_limits,
        title = title,
        xlabel = "Coordinate X",
        ylabel = "Coordinate Y",
        aspect_ratio = eff_aspect,
        colorbar = true,
        colorbar_title = colorbar_title,
        theme_kwargs...,
        kwargs...
    )

    if show_contours
        # GR.contour expects size(z) == (length(x), length(y)), the opposite of
        # heatmap; Z already has that orientation from reconstruct_spatial_surface.
        Plots.contour!(p, grid_x, grid_y, Z, color = :black, alpha = 0.35, lw = 0.6)
    end

    if !isnothing(polygons)
        for poly in polygons
            if length(poly) >= 3
                xs, ys = poly_xy(poly)
                if !isempty(xs)
                    Plots.plot!(
                        p, xs, ys,
                        linecolor = :black,
                        lw = 0.8,
                        alpha = 0.7,
                        label = nothing
                    )
                end
            end
        end
    end

    if show_points && size(c_mat, 1) > 0
        Plots.scatter!(
            p, c_mat[:, 1], c_mat[:, 2],
            markersize = point_size,
            markercolor = point_color,
            markeralpha = point_alpha,
            markerstrokewidth = 0.4,
            markerstrokecolor = :black,
            label = nothing
        )
    end

    return p
end

function plot_spatial_surface(
    coords::AbstractVector,
    values::AbstractVector{<:Real};
    kwargs...
)
    xs, ys = centroids_xy(coords)
    return plot_spatial_surface([xs ys], values; kwargs...)
end

function plot_spatial_surface(
    df::DataFrame,
    values::AbstractVector{<:Real};
    x::Union{Symbol, AbstractString, Nothing} = nothing,
    y::Union{Symbol, AbstractString, Nothing} = nothing,
    kwargs...
)
    col_x, col_y = _resolve_df_coords(df; x = x, y = y)
    coords_mat = Matrix{Float64}(df[!, [col_x, col_y]])
    return plot_spatial_surface(coords_mat, values; kwargs...)
end

"""
    _resolve_df_coords(df; x=nothing, y=nothing)

Internal coordinate resolver checking DataFrame column names.
"""
function _resolve_df_coords(df::DataFrame; x = nothing, y = nothing)
    if !isnothing(x) && !isnothing(y)
        return Symbol(x), Symbol(y)
    end
    for (cx, cy) in [
        (:s_x, :s_y), (:plon, :plat), (:lon, :lat), (:longitude, :latitude),
        (:easting, :northing), (:x, :y)
    ]
        if hasproperty(df, cx) && hasproperty(df, cy)
            return cx, cy
        end
    end
    error("Could not automatically detect 2D spatial coordinate columns in DataFrame.")
end

# =============================================================================
# Section 3: Spatial Partitioning & Network Graph Visualizations
# =============================================================================

"""
    spatial_graph_plot(centroids, g; polygons=nothing, hull_coords=nothing, pts=nothing,
                       node_size=3, node_color=:black, edge_color=:red, edge_alpha=0.6,
                       title="Spatial Partitioning", theme_kwargs=NamedTuple(), mode=:plots,
                       kwargs...)

Plots spatial partitioning structures: polygons, adjacency graph edges, centroids,
boundary hulls, and raw data points. Supports `mode=:plots` (Plots.jl) or
`mode=:leaflet` (interactive HTML).
"""
function spatial_graph_plot(au::NamedTuple, g; kwargs...)
    polys = extract_polygons(au)
    cents = extract_centroids(au)
    return spatial_graph_plot(cents, g; polygons = polys, kwargs...)
end

function spatial_graph_plot(
    centroids,
    g;
    polygons = nothing,
    hull_coords = nothing,
    pts = nothing,
    node_size = 3,
    node_color = :black,
    edge_color = :red,
    edge_alpha = 0.6,
    title::String = "Spatial Partitioning",
    theme_kwargs = NamedTuple(),
    mode::Symbol = :plots,
    kwargs...
)
    # If first argument is vector of polygons and centroids is in kwargs
    if !isnothing(centroids) && !isempty(centroids) &&
       (centroids[1] isa AbstractVector) && length(centroids[1]) > 2 &&
       haskey(kwargs, :centroids)
        actual_polys = centroids
        actual_cents = kwargs[:centroids]
        filtered_kwargs = pairs(Base.structdiff((; kwargs...), (; centroids = nothing)))
        return spatial_graph_plot(
            actual_cents, g;
            polygons = actual_polys,
            hull_coords = hull_coords,
            pts = pts,
            node_size = node_size,
            node_color = node_color,
            edge_color = edge_color,
            edge_alpha = edge_alpha,
            title = title,
            theme_kwargs = theme_kwargs,
            mode = mode,
            filtered_kwargs...
        )
    end

    if mode == :leaflet || mode == :html
        return leaflet_spatial_graph(
            centroids, g;
            polygons = polygons,
            hull_coords = hull_coords,
            pts = pts,
            title = title,
            kwargs...
        )
    end
    p = Plots.plot(
        aspect_ratio = :equal,
        title = title,
        legend = false;
        theme_kwargs...,
        kwargs...
    )

    if !isnothing(polygons)
        for poly in polygons
            if length(poly) > 2
                xs, ys = poly_xy(poly)
                if !isempty(xs) && (xs[1], ys[1]) != (xs[end], ys[end])
                    push!(xs, xs[1])
                    push!(ys, ys[1])
                end
                if !isempty(xs)
                    Plots.plot!(
                        p, xs, ys,
                        seriestype = :shape,
                        fillalpha = 0.1,
                        linecolor = :black,
                        lw = 0.5,
                        label = nothing
                    )
                end
            end
        end
    end

    if !isnothing(g)
        edges_list, _ = extract_graph_edges_and_degrees(g, length(centroids))
        for (u, v) in edges_list
            if u <= length(centroids) && v <= length(centroids)
                p1, p2 = centroids[u], centroids[v]
                Plots.plot!(
                    p, [p1[1], p2[1]], [p1[2], p2[2]],
                    color = edge_color,
                    lw = 1.5,
                    alpha = edge_alpha,
                    label = nothing
                )
            end
        end
    end

    if !isnothing(pts)
        Plots.scatter!(
            p, [pt[1] for pt in pts], [pt[2] for pt in pts],
            markersize = 1,
            color = :gray,
            alpha = 0.3,
            label = "Points"
        )
    end

    if !isnothing(centroids) && !isempty(centroids)
        xs, ys = centroids_xy(centroids)
        Plots.scatter!(
            p, xs, ys,
            markersize = node_size,
            color = node_color,
            markerstrokecolor = :white,
            label = "Centroids"
        )
    end

    if !isnothing(hull_coords) && length(hull_coords) > 2
        bx, by = poly_xy(hull_coords)
        if !isempty(bx)
            Plots.plot!(p, bx, by, color = :black, lw = 2, ls = :dash, label = nothing)
        end
    end

    return p
end

function spatial_graph_plot(;
    au = nothing,
    pts = nothing,
    plot_title = "Spatial Partitioning",
    title = plot_title,
    mode::Symbol = :plots,
    kwargs...
)
    if !isnothing(au)
        if mode == :leaflet || mode == :html
            return leaflet_spatial_graph(au; pts = pts, title = title, kwargs...)
        end
        polygons = _au_first(au, (:polygons_lonlat, :polygons, :polygons_km))
        centroids = _au_first(au, (:centroids_lonlat, :centroids, :centroids_km))
        g = _au_get(au, :graph)
        hull = _au_get(au, :hull_coords)
        if isnothing(polygons) && isnothing(centroids)
            throw(ArgumentError(
                "Could not extract polygons or centroids from au " *
                "($(typeof(au))). Expected a NamedTuple, Dict, or object with " *
                ":polygons[_lonlat]/:centroids[_lonlat] fields."))
        end
        return spatial_graph_plot(
            centroids, g;
            polygons = polygons,
            hull_coords = hull,
            pts = pts,
            title = title,
            mode = mode,
            kwargs...
        )
    else
        error("spatial_graph_plot requires either (centroids, graph) or `au=(...)`.")
    end
end

"""
    plot_partition(au; title="Spatial Partitioning", mode=:plots, kwargs...)

Canonical visualization of a spatial tessellation structure (areal units, hexagonal
mesh, boundary hulls, and adjacency graph).
"""
function plot_partition(
    au;
    title::String = "Spatial Partitioning",
    mode::Symbol = :plots,
    kwargs...
)
    return spatial_graph_plot(; au = au, title = title, mode = mode, kwargs...)
end

"""
    plot_kde_simple(s_coord_tuple; grid_res=150, title="Spatial Intensity (KDE)")
    plot_kde_simple(df::DataFrame; x=nothing, y=nothing, grid_res=150,
                    title="Spatial Intensity (KDE)")

Generates a 2D intensity heatmap of spatial observation locations using Gaussian kernel
density evaluation.

Bandwidths follow Silverman's rule, `h = 1.06 * std * n^(-1/5)`, floored at 5% of the
corresponding data span. A degenerate axis (single point or zero variance) borrows the
other axis' span, or a unit window, so the density remains finite.
"""
function plot_kde_simple(
    s_coord_tuple;
    grid_res::Int = 150,
    title::String = "Spatial Intensity (KDE)"
)
    xs = Float64[_missing_to_nan(p[1]) for p in s_coord_tuple]
    ys = Float64[_missing_to_nan(p[2]) for p in s_coord_tuple]
    n_pts = length(xs)

    n_pts == 0 && throw(ArgumentError(
        "plot_kde_simple requires at least one coordinate pair."))
    grid_res >= 2 || throw(ArgumentError(
        "grid_res must be at least 2, got $grid_res."))
    (all(isfinite, xs) && all(isfinite, ys)) || throw(ArgumentError(
        "plot_kde_simple requires finite coordinates; got $(count(!isfinite, xs)) " *
        "non-finite x and $(count(!isfinite, ys)) non-finite y values."))

    span_x = maximum(xs) - minimum(xs)
    span_y = maximum(ys) - minimum(ys)
    # Degenerate axes borrow the other axis' span (or a unit window) so the
    # Gaussian bandwidth is finite and positive instead of NaN or zero.
    win_x = span_x > 0 ? span_x : (span_y > 0 ? span_y : 1.0)
    win_y = span_y > 0 ? span_y : (span_x > 0 ? span_x : 1.0)

    h_x = 1.06 * std(xs) * n_pts^(-0.2)
    h_y = 1.06 * std(ys) * n_pts^(-0.2)
    h_x = isfinite(h_x) ? max(h_x, 0.05 * win_x) : 0.05 * win_x
    h_y = isfinite(h_y) ? max(h_y, 0.05 * win_y) : 0.05 * win_y

    gx = range(minimum(xs) - 0.1 * win_x, maximum(xs) + 0.1 * win_x,
               length = grid_res)
    gy = range(minimum(ys) - 0.1 * win_y, maximum(ys) + 0.1 * win_y,
               length = grid_res)

    dens = zeros(Float64, length(gx), length(gy))
    inv_2h2_x = 1.0 / (2.0 * h_x^2)
    inv_2h2_y = 1.0 / (2.0 * h_y^2)

    for (j, y_val) in enumerate(gy)
        for (i, x_val) in enumerate(gx)
            s = 0.0
            for k in 1:n_pts
                s += exp(-(x_val - xs[k])^2 * inv_2h2_x - (y_val - ys[k])^2 * inv_2h2_y)
            end
            dens[i, j] = s / (2.0 * pi * h_x * h_y * n_pts)
        end
    end

    p = Plots.heatmap(
        gx, gy, dens';
        c = :viridis,
        title = title,
        aspect_ratio = :equal,
        xlabel = "X",
        ylabel = "Y"
    )
    Plots.scatter!(
        p, xs, ys,
        markersize = 2,
        markercolor = :white,
        markeralpha = 0.5,
        label = "Observations"
    )
    return p
end

function plot_kde_simple(
    df::DataFrame;
    x = nothing,
    y = nothing,
    grid_res::Int = 150,
    title::String = "Spatial Intensity (KDE)"
)
    col_x, col_y = _resolve_df_coords(df; x = x, y = y)
    s_coord_tuple = tuple.(df[!, col_x], df[!, col_y])
    return plot_kde_simple(s_coord_tuple; grid_res = grid_res, title = title)
end

"""
    render_paths!(p::Plots.Plot, paths; au=nothing, centroids=nothing, polygons=nothing,
                  labels=nothing, color=:black, lw=1.0, markersize=2.0)

Overlays trajectory paths across spatial units or coordinates onto an existing plot.
"""
function render_paths!(
    p::Plots.Plot,
    paths;
    au = nothing,
    centroids = nothing,
    polygons = nothing,
    labels = nothing,
    color = :black,
    lw::Real = 1.0,
    markersize::Real = 2.0
)
    poly_list = if !isnothing(au)
        _au_first(au, (:polygons_lonlat, :polygons, :polygons_km))
    elseif !isnothing(polygons)
        polygons
    else
        nothing
    end

    if !isnothing(poly_list)
        for poly in poly_list
            if length(poly) > 2
                px, py = poly_xy(poly)
                Plots.plot!(
                    p, px, py,
                    seriestype = :shape,
                    fillalpha = 0.03,
                    linecolor = :gray,
                    linewidth = 0.3,
                    label = nothing
                )
            end
        end
    end

    cents = if !isnothing(au)
        _au_first(au, (:centroids_lonlat, :centroids, :centroids_km))
    elseif !isnothing(centroids)
        centroids
    else
        nothing
    end

    if isa(paths, AbstractMatrix)
        if isnothing(cents)
            error("When `paths` is an integer unit matrix, `au` or `centroids` must be provided.")
        end
        n_indiv, n_steps = size(paths)
        for i in 1:n_indiv
            xs = Float64[cents[paths[i, t]][1] for t in 1:n_steps]
            ys = Float64[cents[paths[i, t]][2] for t in 1:n_steps]
            lab = (labels === nothing || i > length(labels)) ? nothing : labels[i]
            Plots.plot!(
                p, xs, ys,
                marker = :circle,
                markersize = markersize,
                lw = lw,
                label = lab,
                color = color
            )
        end
        return p
    end

    if isa(paths, AbstractVector) && !isempty(paths) && !isa(paths[1], Number) && isa(paths[1], AbstractVector)
        for (i, path) in enumerate(paths)
            xs = [Float64(pt[1]) for pt in path]
            ys = [Float64(pt[2]) for pt in path]
            lab = (labels === nothing || i > length(labels)) ? nothing : labels[i]
            Plots.plot!(
                p, xs, ys,
                marker = :circle,
                markersize = markersize,
                lw = lw,
                label = lab,
                color = color
            )
        end
        return p
    end
    error("render_paths! expects paths as Matrix of unit indices or Vector of Vector of (x,y) points.")
end

"""
    map_point_occupancy(polygons, centroids, id::Integer, step::Integer=1;
                        highlight_color=:red, title="")

Highlights the specific spatial polygon unit occupied by index `id` on a map.
"""
function map_point_occupancy(
    polygons,
    centroids,
    id::Integer,
    step::Integer = 1;
    highlight_color = :red,
    title::String = ""
)
    title_str = isempty(title) ? "Occupancy (Unit $id, Step $step)" : title
    p = Plots.plot(aspect_ratio = :equal, legend = false, title = title_str)

    if !isnothing(polygons)
        for poly in polygons
            if length(poly) > 2
                xs, ys = poly_xy(poly)
                if !isempty(xs)
                    Plots.plot!(
                        p, xs, ys,
                        seriestype = :shape,
                        fillcolor = :white,
                        linecolor = :gray,
                        lw = 0.3,
                        alpha = 0.6,
                        label = nothing
                    )
                end
            end
        end
    end

    if !isnothing(polygons) && 1 <= id <= length(polygons)
        poly = polygons[id]
        if length(poly) > 2
            xs, ys = poly_xy(poly)
            if !isempty(xs)
                Plots.plot!(
                    p, xs, ys,
                    seriestype = :shape,
                    fillcolor = highlight_color,
                    linecolor = :black,
                    lw = 0.8,
                    alpha = 0.5,
                    label = nothing
                )
            end
        end
    end

    if !isnothing(centroids) && !isempty(centroids)
        xs, ys = centroids_xy(centroids)
        Plots.scatter!(p, xs, ys, markersize = 3, color = :black, label = nothing)
    end

    return p
end

"""
    map_individual_occupancy(tracts, id::Integer, step::Integer, au_context)

Highlights the spatial unit occupied by individual `id` at `step`, where
`tracts[id, step]` is the unit index and `au_context` supplies `:polygons` and
`:centroids` (NamedTuple or Dict, including the `*_lonlat` spellings).
"""
function map_individual_occupancy(tracts, id::Integer, step::Integer, au_context)
    polys = _au_first(au_context, (:polygons_lonlat, :polygons, :polygons_km))
    cents = _au_first(au_context, (:centroids_lonlat, :centroids, :centroids_km))
    unit_idx = tracts[id, step]
    return map_point_occupancy(
        polys, cents, unit_idx, step;
        title = "Occupancy of Mark $id at Step $step"
    )
end

# =============================================================================
# Section 4: Specialized Spatial & Movement Fields
# =============================================================================

"""
    plot_hexagonal_field(values, au; mode=:plots, cmap=:viridis, title="Hexagonal Field",
                         colorbar_label=nothing, clims=nothing, center_zero=false, kwargs...)

Renders a spatial scalar field across polygonal areal units, specifically designed
for regular hexagonal lattices (e.g. constructed via `build_hex_mesh`).
"""
function plot_hexagonal_field(
    values::AbstractVector{<:Real},
    au;
    mode::Symbol = :plots,
    cmap = :viridis,
    title::String = "Hexagonal Spatial Field",
    colorbar_label::Union{Nothing, String} = nothing,
    clims = nothing,
    center_zero::Bool = false,
    kwargs...
)
    polys = extract_polygons(au)
    n_p = length(polys)
    n_v = length(values)
    if n_p != n_v
        throw(DimensionMismatch(
            "Dimension mismatch: length(values) ($n_v) != length(polygons) ($n_p)."
        ))
    end

    if mode == :leaflet || mode == :html
        cb_lbl = isnothing(colorbar_label) ? "Value" : colorbar_label
        return leaflet_choropleth(
            polys, values;
            au = au,
            cmap = cmap,
            title = title,
            colorbar_label = cb_lbl,
            clims = clims,
            center_zero = center_zero,
            kwargs...
        )
    else
        return _choropleth_impl(
            polys, values;
            au = au,
            cmap = cmap,
            title = title,
            colorbar_label = colorbar_label,
            clims = clims,
            center_zero = center_zero,
            kwargs...
        )
    end
end

"""
    plot_hsi_choropleth(hsi, au; title="Habitat Suitability Index (HSI)",
                        cmap=:viridis, show_centroids=false, show_hull=true,
                        show_colorbar=true, border_color=:gray, lw=0.4, kwargs...)

Renders a spatial polygon choropleth map of the Habitat Suitability Index (HSI)
over the tessellated spatial domain.
"""
function plot_hsi_choropleth(
    hsi::AbstractVector{<:Real},
    au;
    mode::Symbol = :plots,
    title::String = "Habitat Suitability Index (HSI)",
    cmap = :viridis,
    show_centroids::Bool = false,
    show_hull::Bool = true,
    show_colorbar::Bool = true,
    border_color = :gray,
    lw::Real = 0.4,
    kwargs...
)
    if mode == :leaflet || mode == :html
        return leaflet_hsi_map(
            hsi, au;
            title = title,
            cmap = cmap,
            show_centroids = show_centroids,
            show_hull = show_hull,
            kwargs...
        )
    end
    polys = extract_polygons(au)
    p = _choropleth_impl(
        polys, hsi;
        title = title,
        cmap = cmap,
        show_colorbar = show_colorbar,
        colorbar_label = "HSI",
        border_color = border_color,
        lw = lw,
        au = au,
        kwargs...
    )

    if show_centroids
        cents = extract_centroids(au)
        xs = [c[1] for c in cents]
        ys = [c[2] for c in cents]
        Plots.scatter!(
            p, xs, ys,
            markersize = 2.5,
            color = :black,
            markerstrokecolor = :white,
            markerstrokewidth = 0.5,
            label = nothing
        )
    end

    hull = _au_get(au, :hull_coords)
    if show_hull && !isnothing(hull)
        bx, by = poly_xy(hull)
        if !isempty(bx)
            Plots.plot!(p, bx, by, color = :black, lw = 1.5, ls = :dash, label = nothing)
        end
    end

    return p
end

"""
    plot_diffusion_map(diffusion, au; title="Spatial Diffusion / Dispersal Field",
                       cmap=:plasma, show_colorbar=true, border_color=:gray, lw=0.4, kwargs...)

Renders a polygon choropleth map representing the spatial distribution of
dispersal or diffusion rates across spatial units.
"""
function plot_diffusion_map(
    diffusion::Union{Real, AbstractVector{<:Real}},
    au;
    mode::Symbol = :plots,
    title::String = "Spatial Diffusion / Dispersal Field",
    cmap = :plasma,
    show_colorbar::Bool = true,
    border_color = :gray,
    lw::Real = 0.4,
    kwargs...
)
    if mode == :leaflet || mode == :html
        return leaflet_diffusion_map(
            diffusion, au;
            title = title,
            cmap = cmap,
            kwargs...
        )
    end
    polys = extract_polygons(au)
    S = length(polys)
    diff_vec = diffusion isa Real ? fill(Float64(diffusion), S) : Float64.(diffusion)

    return _choropleth_impl(
        polys, diff_vec;
        title = title,
        cmap = cmap,
        show_colorbar = show_colorbar,
        colorbar_label = "Diffusion (D)",
        border_color = border_color,
        lw = lw,
        au = au,
        kwargs...
    )
end

"""
    plot_residence_time_map(Gamma, au; title="Stationary Residence Distribution (π)",
                            cmap=:inferno, show_colorbar=true, kwargs...)

Computes and maps the stationary distribution ``\\pi`` satisfying ``\\pi \\Gamma = \\pi``,
reflecting long-term spatial occupancy and residence probabilities under a Markov transition kernel.
"""
function plot_residence_time_map(
    Gamma::AbstractMatrix{<:Real},
    au;
    mode::Symbol = :plots,
    title::String = "Stationary Residence Distribution (π)",
    cmap = :inferno,
    show_colorbar::Bool = true,
    kwargs...
)
    if mode == :leaflet || mode == :html
        return leaflet_residence_time_map(
            Gamma, au;
            title = title,
            cmap = cmap,
            kwargs...
        )
    end
    pi_vec = _stationary_distribution(Gamma)

    polys = extract_polygons(au)
    return _choropleth_impl(
        polys, pi_vec;
        title = title,
        cmap = cmap,
        show_colorbar = show_colorbar,
        colorbar_label = "Stationary π",
        au = au,
        kwargs...
    )
end

"""
    plot_advection_arrows(au; hsi=nothing, velocity=1.0, Gamma=nothing,
                          relationship=:exponential, arrow_scale=1.0,
                          arrow_color=:white, background=:hsi, cmap=:viridis,
                          title="Advection Drift & Velocity Field",
                          min_speed_quantile=0.05, kwargs...)

Generates a spatial vector field (quiver plot) depicting directed movement across
spatial units. When `hsi` is provided, vectors represent one-sided uphill habitat
gradient-ascent drift (vanishing at local suitability maxima). When `Gamma` is
provided, vectors represent the expected one-step Markov displacement across units.
"""
function plot_advection_arrows(
    au;
    mode::Symbol = :plots,
    hsi::Union{Nothing, AbstractVector{<:Real}} = nothing,
    velocity::Real = 1.0,
    Gamma::Union{Nothing, AbstractMatrix{<:Real}} = nothing,
    relationship::Symbol = :exponential,
    arrow_scale::Real = 1.0,
    arrow_color = :white,
    background::Symbol = :hsi,
    cmap = :viridis,
    title::String = "Advection Drift & Velocity Field",
    min_speed_quantile::Real = 0.05,
    kwargs...
)
    if mode == :leaflet || mode == :html
        col_str = arrow_color isa Symbol ? string(arrow_color) : string(arrow_color)
        return leaflet_advection_arrows(
            au;
            hsi = hsi,
            velocity = velocity,
            Gamma = Gamma,
            relationship = relationship,
            arrow_scale = arrow_scale,
            arrow_color = col_str,
            background = background,
            cmap = cmap,
            title = title,
            min_speed_quantile = min_speed_quantile,
            kwargs...
        )
    end

    cents = extract_centroids(au)
    S = length(cents)
    vx = zeros(Float64, S)
    vy = zeros(Float64, S)

    W = _au_get(au, :W)
    if !isnothing(hsi) && !isnothing(W)
        size(W, 1) == S && size(W, 2) == S || throw(DimensionMismatch(
            "W is $(size(W)) but there are $S spatial units."
        ))
        length(hsi) == S || throw(DimensionMismatch(
            "length(hsi) ($(length(hsi))) must match the number of spatial units ($S)."
        ))
        # W is a weight matrix with w_ij at row i, column j. A CSC matrix
        # iterates columns, so transpose it to iterate rows of W.
        Wt = SparseArrays.permutedims(W)
        rows = SparseArrays.rowvals(Wt)
        vals = SparseArrays.nonzeros(Wt)
        hsi_vec = Float64.(hsi)

        for i in 1:S
            ci = cents[i]
            for j_idx in SparseArrays.nzrange(Wt, i)
                j = rows[j_idx]
                i == j && continue
                cj = cents[j]
                dh = hsi_vec[j] - hsi_vec[i]
                if dh > 0.0
                    dx = cj[1] - ci[1]
                    dy = cj[2] - ci[2]
                    dist = sqrt(dx^2 + dy^2) + 1e-9
                    weight = if relationship == :exponential
                        vals[j_idx] * exp(dh)
                    elseif relationship == :logistic
                        vals[j_idx] / (1.0 + exp(-4.0 * dh))
                    elseif relationship == :linear
                        vals[j_idx] * dh
                    else
                        throw(ArgumentError(
                            "relationship must be :exponential, :logistic or :linear; " *
                            "got $(repr(relationship))."
                        ))
                    end
                    vx[i] += weight * (dx / dist)
                    vy[i] += weight * (dy / dist)
                end
            end
        end
        vx .*= Float64(velocity)
        vy .*= Float64(velocity)
    elseif !isnothing(Gamma)
        for i in 1:S
            ci = cents[i]
            for j in 1:S
                i == j && continue
                cj = cents[j]
                p_ij = Gamma[i, j]
                vx[i] += p_ij * (cj[1] - ci[1])
                vy[i] += p_ij * (cj[2] - ci[2])
            end
        end
    end

    p = if background == :hsi && !isnothing(hsi)
        plot_hsi_choropleth(
            hsi, au;
            title = title,
            cmap = cmap,
            border_color = :gray40,
            lw = 0.3,
            show_centroids = false,
            kwargs...
        )
    elseif background == :polygons
        polys = extract_polygons(au)
        p_base = Plots.plot(aspect_ratio = :equal, title = title, legend = false; kwargs...)
        for poly in polys
            if length(poly) > 2
                xs, ys = poly_xy(poly)
                Plots.plot!(
                    p_base, xs, ys,
                    seriestype = :shape,
                    fillcolor = :white,
                    linecolor = :gray60,
                    lw = 0.4,
                    label = nothing
                )
            end
        end
        p_base
    else
        Plots.plot(aspect_ratio = :equal, title = title, legend = false; kwargs...)
    end

    speeds = sqrt.(vx.^2 .+ vy.^2)
    max_sp = isempty(speeds) ? 0.0 : maximum(speeds)

    if min_speed_quantile < 0.0 || min_speed_quantile > 1.0
        throw(ArgumentError(
            "min_speed_quantile must reside within [0.0, 1.0], got $(min_speed_quantile)"
        ))
    end

    if max_sp > 1e-12
        avg_spacing = if S > 1
            dists = Float64[]
            for i in 1:min(S, 20)
                ci = cents[i]
                nn_d = minimum([
                    sqrt((cj[1] - ci[1])^2 + (cj[2] - ci[2])^2)
                    for (j, cj) in enumerate(cents) if j != i
                ])
                push!(dists, nn_d)
            end
            isempty(dists) ? 10.0 : mean(dists)
        else
            1.0
        end
        target_max_arrow = avg_spacing * 0.75 * arrow_scale
        scale_fac = target_max_arrow / max_sp
        speed_cutoff = quantile(speeds, Float64(min_speed_quantile))

        xs_arr = Float64[]
        ys_arr = Float64[]
        qx = Float64[]
        qy = Float64[]

        for i in 1:S
            if speeds[i] >= speed_cutoff
                push!(xs_arr, cents[i][1])
                push!(ys_arr, cents[i][2])
                push!(qx, vx[i] * scale_fac)
                push!(qy, vy[i] * scale_fac)
            end
        end

        if !isempty(xs_arr)
            Plots.quiver!(
                p, xs_arr, ys_arr,
                quiver = (qx, qy),
                color = arrow_color,
                lw = 1.5,
                label = nothing
            )
            Plots.scatter!(
                p, xs_arr, ys_arr,
                markersize = 1.8,
                color = arrow_color,
                label = nothing
            )
        end
    end

    return p
end

"""
    plot_advection_arrows(au, vx::AbstractVector{<:Real}, vy::AbstractVector{<:Real};
                          arrow_scale=1.0, arrow_color=:navy, title="Velocity Vectors",
                          background=:polygons, kwargs...)

Renders directed velocity arrows `(vx, vy)` located at unit centroids over spatial units `au`.
"""
function plot_advection_arrows(
    au,
    vx::AbstractVector{<:Real},
    vy::AbstractVector{<:Real};
    arrow_scale::Real = 1.0,
    arrow_color = :navy,
    title::String = "Velocity Vectors",
    background::Symbol = :polygons,
    kwargs...
)
    polys = extract_polygons(au)
    cents = haskey(kwargs, :centroids) ? kwargs[:centroids] : extract_centroids(au)
    plot_kwargs = pairs(Base.structdiff((; kwargs...), (; centroids = nothing)))
    S = length(cents)
    @assert length(vx) == S && length(vy) == S "length(vx) and length(vy) must equal length(centroids) ($S)"

    p_base = if background == :polygons
        p_b = Plots.plot(aspect_ratio = :equal, title = title, legend = false;
                         plot_kwargs...)
        for poly in polys
            if length(poly) > 2
                xs, ys = poly_xy(poly)
                Plots.plot!(
                    p_b, xs, ys,
                    seriestype = :shape,
                    fillcolor = :white,
                    linecolor = :gray60,
                    lw = 0.4,
                    label = nothing
                )
            end
        end
        p_b
    else
        Plots.plot(aspect_ratio = :equal, title = title, legend = false;
                   plot_kwargs...)
    end

    speeds = sqrt.(vx.^2 .+ vy.^2)
    max_sp = isempty(speeds) ? 0.0 : maximum(speeds)
    if max_sp > 1e-12
        avg_spacing = if S > 1
            dists = Float64[]
            for i in 1:min(S, 20)
                ci = cents[i]
                nn_d = minimum([
                    sqrt((cj[1] - ci[1])^2 + (cj[2] - ci[2])^2)
                    for (j, cj) in enumerate(cents) if j != i
                ])
                push!(dists, nn_d)
            end
            isempty(dists) ? 10.0 : mean(dists)
        else
            1.0
        end
        target_max_arrow = avg_spacing * 0.75 * arrow_scale
        scale_fac = target_max_arrow / max_sp

        xs_arr = Float64[]
        ys_arr = Float64[]
        us_arr = Float64[]
        vs_arr = Float64[]
        for i in 1:S
            ci = cents[i]
            push!(xs_arr, float(ci[1]))
            push!(ys_arr, float(ci[2]))
            push!(us_arr, float(vx[i]) * scale_fac)
            push!(vs_arr, float(vy[i]) * scale_fac)
        end

        Plots.quiver!(
            p_base, xs_arr, ys_arr,
            quiver = (us_arr, vs_arr),
            color = arrow_color,
            lw = 1.4
        )
    end
    return p_base
end


# =============================================================================
# Section 5: Hydrodynamic Diagnostics
# =============================================================================

"""
    plot_hydrodynamic_stratification(hydro_data, au; depth_level=1, mode=:plots,
                                     title="Ocean Stratification Diagnostics", kwargs...)

Generates multi-panel hydrographic stratification diagnostics, visualizing the
squared Brunt-Väisälä buoyancy frequency (\$N^2\$), practical salinity (\$S\$), and
representative vertical water-column profiles across depth levels.

`depth_level` indexes water-column levels from the shallowest (1) to the deepest.
Stored levels are reordered accordingly, and negative elevations (TethysFlow's
deepest-first convention) are normalized to positive downward depth for display.
"""
function plot_hydrodynamic_stratification(
    hydro_data::NamedTuple,
    au;
    depth_level::Integer = 1,
    mode::Symbol = :plots,
    title::String = "Ocean Stratification Diagnostics",
    kwargs...
)
    if mode == :leaflet || mode == :html
        return leaflet_hydrodynamic_dashboard(
            hydro_data, au;
            depth_level = depth_level,
            title = title,
            kwargs...
        )
    end

    n2_mat = hydro_data.N2
    sal_mat = hydro_data.salinity

    z_raw = hasproperty(hydro_data, :depth_levels) ?
        collect(Float64, hydro_data.depth_levels) : [0.0]
    z_coords, z_order = _sorted_depth_axis(z_raw)
    n_z = length(z_coords)

    if depth_level < 1 || depth_level > n_z
        throw(BoundsError(z_coords, depth_level))
    end
    stored_level = z_order[depth_level]
    z_val = z_coords[depth_level]

    if ndims(n2_mat) >= 2 && size(n2_mat, 2) != n_z
        throw(DimensionMismatch(
            "N2 has $(size(n2_mat, 2)) depth levels but depth_levels has $n_z."))
    end
    if ndims(sal_mat) >= 2 && size(sal_mat, 2) != n_z
        throw(DimensionMismatch(
            "salinity has $(size(sal_mat, 2)) depth levels but depth_levels has $n_z."))
    end

    n2_slice = ndims(n2_mat) >= 2 ? vec(n2_mat[:, stored_level]) : vec(n2_mat)
    sal_slice = ndims(sal_mat) >= 2 ? vec(sal_mat[:, stored_level]) : vec(sal_mat)

    p_a = plot_hexagonal_field(
        n2_slice, au;
        title = "(A) Buoyancy Freq N² (z=$(round(z_val, digits=1))m)",
        cmap = :viridis,
        colorbar_label = "N² (s⁻²)"
    )

    p_b = plot_hexagonal_field(
        sal_slice, au;
        title = "(B) Salinity S (z=$(round(z_val, digits=1))m)",
        cmap = :haline,
        colorbar_label = "Salinity (PSU)"
    )

    p_c = Plots.plot(
        title = "(C) Mean Water-Column Profile",
        xlabel = "Value",
        ylabel = "Depth (m)",
        yflip = true,
        legend = :bottomright
    )

    if ndims(n2_mat) >= 2 && n_z > 1
        mean_n2 = [Statistics.mean(filter(!isnan, n2_mat[:, k])) for k in z_order]
        mean_sal = [Statistics.mean(filter(!isnan, sal_mat[:, k])) for k in z_order]

        Plots.plot!(
            p_c, mean_n2 .* 1e4, z_coords,
            lw = 2.4, color = :darkblue, label = "N² × 10⁴ (s⁻²)"
        )
        Plots.plot!(
            p_c, mean_sal, z_coords,
            lw = 2.2, color = :darkgreen, linestyle = :dash, label = "Salinity (PSU)"
        )
    else
        Plots.scatter!(
            p_c, [Statistics.mean(filter(!isnan, n2_slice)) * 1e4], [z_val],
            color = :darkblue, markersize = 6, label = "N² × 10⁴"
        )
    end

    layout_spec = Plots.@layout [a{0.38w} b{0.38w} c{0.24w}]
    return Plots.plot(
        p_a, p_b, p_c;
        layout = layout_spec,
        size = (1250, 440),
        plot_title = title,
        kwargs...
    )
end

"""
    plot_hydrodynamic_diffusion(hydro_data, au; depth_level=1, mode=:plots,
                                title="Turbulent Eddy Diffusivity & Viscosity", kwargs...)

Visualizes turbulent vertical eddy diffusivity \$\\kappa_v\$ (\$m^2/s\$) and eddy viscosity
\$\\nu_v\$ (\$m^2/s\$) across hexagonal units and vertical water-column profiles.

`depth_level` indexes water-column levels from the shallowest (1) to the deepest;
negative elevations are normalized to positive downward depth for display.
"""
function plot_hydrodynamic_diffusion(
    hydro_data::NamedTuple,
    au;
    depth_level::Integer = 1,
    mode::Symbol = :plots,
    title::String = "Turbulent Eddy Diffusivity & Viscosity",
    kwargs...
)
    if mode == :leaflet || mode == :html
        return leaflet_hydrodynamic_dashboard(
            hydro_data, au;
            depth_level = depth_level,
            title = title,
            kwargs...
        )
    end

    kv_mat = hydro_data.kappa_v
    nv_mat = hydro_data.nu_v

    z_raw = hasproperty(hydro_data, :depth_levels) ?
        collect(Float64, hydro_data.depth_levels) : [0.0]
    z_coords, z_order = _sorted_depth_axis(z_raw)
    n_z = length(z_coords)

    if depth_level < 1 || depth_level > n_z
        throw(BoundsError(z_coords, depth_level))
    end
    stored_level = z_order[depth_level]
    z_val = z_coords[depth_level]

    if ndims(kv_mat) >= 2 && size(kv_mat, 2) != n_z
        throw(DimensionMismatch(
            "kappa_v has $(size(kv_mat, 2)) depth levels but depth_levels has $n_z."))
    end
    if ndims(nv_mat) >= 2 && size(nv_mat, 2) != n_z
        throw(DimensionMismatch(
            "nu_v has $(size(nv_mat, 2)) depth levels but depth_levels has $n_z."))
    end

    kv_slice = ndims(kv_mat) >= 2 ? vec(kv_mat[:, stored_level]) : vec(kv_mat)
    nv_slice = ndims(nv_mat) >= 2 ? vec(nv_mat[:, stored_level]) : vec(nv_mat)

    p_a = plot_hexagonal_field(
        kv_slice, au;
        title = "(A) Eddy Diffusivity κ_v (z=$(round(z_val, digits=1))m)",
        cmap = :plasma,
        colorbar_label = "κ_v (m²/s)"
    )

    p_b = plot_hexagonal_field(
        nv_slice, au;
        title = "(B) Eddy Viscosity ν_v (z=$(round(z_val, digits=1))m)",
        cmap = :cividis,
        colorbar_label = "ν_v (m²/s)"
    )

    p_c = Plots.plot(
        title = "(C) Vertical Diffusion Profile",
        xlabel = "log₁₀(Coefficient) [m²/s]",
        ylabel = "Depth (m)",
        yflip = true,
        legend = :bottomright
    )

    if ndims(kv_mat) >= 2 && n_z > 1
        mean_kv = [
            Statistics.mean(filter(x -> !isnan(x) && x > 0, kv_mat[:, k]))
            for k in z_order
        ]
        mean_nv = [
            Statistics.mean(filter(x -> !isnan(x) && x > 0, nv_mat[:, k]))
            for k in z_order
        ]

        Plots.plot!(
            p_c, log10.(max.(mean_kv, 1e-8)), z_coords,
            lw = 2.4, color = :purple, label = "log₁₀(κ_v)"
        )
        Plots.plot!(
            p_c, log10.(max.(mean_nv, 1e-8)), z_coords,
            lw = 2.2, color = :teal, linestyle = :dash, label = "log₁₀(ν_v)"
        )
    else
        val_kv = Statistics.mean(filter(x -> !isnan(x) && x > 0, kv_slice))
        Plots.scatter!(
            p_c, [log10(max(val_kv, 1e-8))], [z_val],
            color = :purple, markersize = 6, label = "log₁₀(κ_v)"
        )
    end

    layout_spec = Plots.@layout [a{0.38w} b{0.38w} c{0.24w}]
    return Plots.plot(
        p_a, p_b, p_c;
        layout = layout_spec,
        size = (1250, 440),
        plot_title = title,
        kwargs...
    )
end

"""
    plot_hydrodynamic_section(hydro_data, au; var=:temperature, coordinate=:lon,
                              along=nothing, z_coords=nothing, slice_val=nothing,
                              tolerance=nothing, cmap=nothing, title=nothing,
                              kwargs...)

Renders a 2D vertical hydrographic cross-section (depth \$z\$ versus horizontal position)
along a transect corridor, overlaid with seafloor bathymetry bedrock masking.

`coordinate` names the axis held fixed at `slice_val` (default: the median coordinate);
`along` instead names the axis the section runs along and overrides `coordinate`.
Stations within `tolerance` of the target coordinate are aggregated, and when none
match, the nearest station is used. `z_coords` gives the field's depth coordinates and
is required for multi-level fields when `hydro_data` declares neither `:depth_levels`
nor `:depths_vec`.
"""
function plot_hydrodynamic_section(
    hydro_data::NamedTuple,
    au;
    var::Symbol = :temperature,
    coordinate::Symbol = :lon,
    along::Union{Nothing, Symbol} = nothing,
    z_coords = nothing,
    slice_val::Union{Nothing, Real} = nothing,
    tolerance::Union{Nothing, Real} = nothing,
    cmap = nothing,
    title = nothing,
    kwargs...
)
    cents = extract_centroids(au)
    lons = [Float64(c[1]) for c in cents]
    lats = [Float64(c[2]) for c in cents]

    fixed_coord = if isnothing(along)
        _normalize_lonlat_axis(coordinate, "coordinate")
    else
        _normalize_lonlat_axis(along, "along") == :lon ? :lat : :lon
    end
    varying_coord = fixed_coord == :lon ? :lat : :lon
    fixed = fixed_coord == :lon ? lons : lats
    varying = fixed_coord == :lon ? lats : lons
    along_label = fixed_coord == :lon ? "Latitude (°N)" : "Longitude (°E)"

    target_val = !isnothing(slice_val) ? Float64(slice_val) : Statistics.median(fixed)

    tol = if !isnothing(tolerance)
        Float64(tolerance)
    else
        u_fixed = sort(unique(fixed))
        spacing = length(u_fixed) > 1 ? Statistics.median(diff(u_fixed)) : 0.2
        max(0.04, 1.25 * spacing)
    end

    matched_idx = findall(abs.(fixed .- target_val) .<= tol)
    if isempty(matched_idx)
        matched_idx = [argmin(abs.(fixed .- target_val))]
    end

    perm = sortperm(varying[matched_idx])
    matched_idx = matched_idx[perm]
    raw_x = varying[matched_idx]

    field_mat = getproperty(hydro_data, var)

    z_coords_vec = if !isnothing(z_coords)
        collect(Float64, z_coords)
    elseif hasproperty(hydro_data, :depth_levels)
        collect(Float64, hydro_data.depth_levels)
    elseif hasproperty(hydro_data, :depths_vec)
        collect(Float64, hydro_data.depths_vec)
    elseif ndims(field_mat) >= 2
        throw(ArgumentError(
            "$(var) has $(size(field_mat, 2)) depth levels but hydro_data declares no " *
            ":depth_levels or :depths_vec; pass z_coords explicitly."
        ))
    else
        [0.0]
    end
    n_z = length(z_coords_vec)

    if ndims(field_mat) >= 2 && size(field_mat, 2) != n_z
        throw(DimensionMismatch(
            "Length of z_coords ($n_z) does not match depth dimension of $(var) ($(size(field_mat, 2)))."
        ))
    end
    if size(field_mat, 1) < maximum(matched_idx)
        throw(DimensionMismatch(
            "Spatial dimension of $(var) ($(size(field_mat, 1))) is smaller than matched station index ($(maximum(matched_idx)))."
        ))
    end

    # Normalize negative elevation convention (e.g. Oceananigans z <= 0) to
    # positive downward depth, then order shallow to deep.
    z_coords_vec = _depth_metric(z_coords_vec)
    z_perm = sortperm(z_coords_vec)
    z_coords_vec = z_coords_vec[z_perm]

    seafloor_raw = if hasproperty(hydro_data, :seafloor)
        Float64.(hydro_data.seafloor[matched_idx])
    elseif hasproperty(hydro_data, :depths)
        Float64.(hydro_data.depths[matched_idx])
    else
        nothing
    end
    if !isnothing(seafloor_raw)
        seafloor_raw = _depth_metric(seafloor_raw)
    end

    # Aggregate stations sharing duplicate varying coordinates so heatmap x_coords are strictly increasing
    groups = Vector{Vector{Int}}()
    x_coords = Float64[]
    for (pos, xv) in enumerate(raw_x)
        if isempty(x_coords) || abs(xv - x_coords[end]) > 1e-9
            push!(x_coords, xv)
            push!(groups, [pos])
        else
            push!(groups[end], pos)
        end
    end

    n_stn = length(x_coords)
    sec_data = fill(NaN, n_stn, n_z)
    seafloor_vals = isnothing(seafloor_raw) ? nothing : fill(NaN, n_stn)

    for (si, grp) in enumerate(groups)
        if !isnothing(seafloor_vals)
            sf_fin = [seafloor_raw[g] for g in grp if isfinite(seafloor_raw[g])]
            if !isempty(sf_fin)
                seafloor_vals[si] = Statistics.mean(sf_fin)
            end
        end
        for zi in 1:n_z
            orig_zi = z_perm[zi]
            # Mask sub-seafloor cells so bedrock is excluded from the water-column heatmap
            if !isnothing(seafloor_vals) && isfinite(seafloor_vals[si]) &&
               z_coords_vec[zi] > seafloor_vals[si]
                sec_data[si, zi] = NaN
                continue
            end
            vals_grp = Float64[]
            for g in grp
                s_idx = matched_idx[g]
                val = ndims(field_mat) >= 2 ? Float64(field_mat[s_idx, orig_zi]) : Float64(field_mat[s_idx])
                if isfinite(val)
                    push!(vals_grp, val)
                end
            end
            sec_data[si, zi] = isempty(vals_grp) ? NaN : Statistics.mean(vals_grp)
        end
    end

    cs = if !isnothing(cmap)
        cmap
    elseif var in [:temp, :temperature, :bottom_temp]
        :thermal
    elseif var in [:sal, :salinity]
        :haline
    elseif var in [:N2, :buoyancy]
        :viridis
    else
        :plasma
    end

    fig_title = !isnothing(title) ? title :
        "Vertical Transect: $var along $(varying_coord) at " *
        "$(fixed_coord)=$(round(target_val, digits=2))"

    p = Plots.heatmap(
        x_coords, z_coords_vec, sec_data';
        c = cs,
        title = fig_title,
        xlabel = along_label,
        ylabel = "Depth (m)",
        yflip = true,
        colorbar = true,
        colorbar_title = string(var),
        size = (900, 480),
        kwargs...
    )

    if !isnothing(seafloor_vals)
        Plots.plot!(
            p, x_coords, seafloor_vals,
            color = :black,
            lw = 2.5,
            label = "Seafloor Bedrock"
        )
    end

    return p
end

# =============================================================================
# Section 6: Timeseries & Export Primitives
# =============================================================================

"""
    timeseries_ci(x, mean, lower, upper; color=:royalblue, title="", xlabel="", ylabel="",
                  theme_kwargs=NamedTuple(), kwargs...)

Plots a timeseries or 1D effect with a shaded credible/confidence interval ribbon.
If `x` is empty or nothing, defaults to integer indices `1:length(mean)`.
Validates equal lengths and interval ordering (`lower <= mean <= upper`) on all
finite observations; non-finite entries are rendered as gaps.
"""
function timeseries_ci(
    x,
    mean,
    lower,
    upper;
    color = :royalblue,
    title::String = "",
    xlabel::String = "",
    ylabel::String = "",
    theme_kwargs = NamedTuple(),
    kwargs...
)
    meanv = _float_array_nan(mean)
    lowv = _float_array_nan(lower)
    upv = _float_array_nan(upper)

    n = length(meanv)
    if n == 0
        throw(ArgumentError("timeseries_ci requires non-empty input vectors."))
    end
    if length(lowv) != n || length(upv) != n
        throw(DimensionMismatch(
            "Length mismatch in timeseries_ci: length(mean)=$n, length(lower)=$(length(lowv)), length(upper)=$(length(upv))."
        ))
    end

    xvals = (isnothing(x) || isempty(x)) ? collect(1:n) : x
    if length(xvals) != n
        throw(DimensionMismatch(
            "Length mismatch in timeseries_ci: length(x)=$(length(xvals)) != length(mean)=$n."
        ))
    end

    rib_low = Vector{Float64}(undef, n)
    rib_up = Vector{Float64}(undef, n)
    mean_clean = Vector{Float64}(undef, n)
    for i in 1:n
        m_i, l_i, u_i = meanv[i], lowv[i], upv[i]
        if isfinite(m_i) && isfinite(l_i) && isfinite(u_i)
            if l_i > m_i + 1e-12 || m_i > u_i + 1e-12
                throw(ArgumentError(
                    "Invalid interval ordering at index $i: lower=$l_i, mean=$m_i, upper=$u_i (expected lower <= mean <= upper)."
                ))
            end
            mean_clean[i] = m_i
            rib_low[i] = max(0.0, m_i - l_i)
            rib_up[i] = max(0.0, u_i - m_i)
        else
            mean_clean[i] = NaN
            rib_low[i] = NaN
            rib_up[i] = NaN
        end
    end

    return Plots.plot(
        xvals, mean_clean,
        ribbon = (rib_low, rib_up),
        color = color,
        lw = 2,
        fillalpha = 0.2,
        legend = false,
        title = title,
        xlabel = xlabel,
        ylabel = ylabel;
        theme_kwargs...,
        kwargs...
    )
end

"""
    save_plot(p::Union{Plots.Plot, LeafletMap}, path::AbstractString; fmt=nothing, dpi::Integer=150)

Saves plot `p` (either a `Plots.Plot` figure or an interactive `LeafletMap` HTML document)
to file path `path`, creating parent directories as needed, and returns the written path.
When `fmt` is specified and `path` already ends with a known graphics extension, that
extension is replaced rather than appended. A `LeafletMap` is always written as HTML, so
any other `fmt` is an error. `dpi` sets the raster resolution of `Plots` output for
backends that honour it (e.g. GR) without permanently changing the figure.
"""
function save_plot(
    p::Union{Plots.Plot, LeafletMap},
    path::AbstractString;
    fmt = nothing,
    dpi::Integer = 150
)
    dpi > 0 || throw(ArgumentError("dpi must be positive, got $dpi."))
    known_exts = (".png", ".pdf", ".svg", ".eps", ".ps", ".html", ".htm", ".jpg", ".jpeg")

    if p isa LeafletMap
        if isnothing(fmt)
            return save_html(p, path)
        end
        ext = "." * lowercase(string(lstrip(string(fmt), '.')))
        ext in (".html", ".htm") || throw(ArgumentError(
            "LeafletMap can only be saved as HTML, got fmt=$(repr(fmt))."))
        stem, cur_ext = splitext(String(path))
        out_path = lowercase(cur_ext) in known_exts ? stem * ext : String(path)
        endswith(lowercase(out_path), ext) || (out_path *= ext)
        return save_html(p, out_path)
    end

    dir = dirname(path)
    if !isempty(dir)
        isdir(dir) || mkpath(dir)
    end
    out_path = String(path)
    if !isnothing(fmt)
        ext = "." * lowercase(string(lstrip(string(fmt), '.')))
        stem, cur_ext = splitext(out_path)
        if lowercase(cur_ext) in known_exts
            out_path = stem * ext
        elseif !endswith(lowercase(out_path), ext)
            out_path = out_path * ext
        end
    end
    # Raster backends read p[:dpi] at save time; restore it afterwards so
    # saving does not mutate the caller's figure.
    old_dpi = p[:dpi]
    p[:dpi] = dpi
    try
        Plots.savefig(p, out_path)
    finally
        p[:dpi] = old_dpi
    end
    return out_path
end

"""
    save_plots(plots_obj, save_dir::AbstractString; prefix::String="", fmt::String="png",
               dpi::Integer=150)

Saves all plots in a `NamedTuple`, `Dict`, or container to `save_dir`.
Automatically saves `Plots.Plot` objects as `fmt` and `LeafletMap` objects as `.html`.
"""
function save_plots(
    plots_obj,
    save_dir::AbstractString;
    prefix::String = "",
    fmt::String = "png",
    dpi::Integer = 150
)
    if !isdir(save_dir)
        mkpath(save_dir)
    end

    plots_to_save = hasproperty(plots_obj, :plots) ? plots_obj.plots : plots_obj
    saved_paths = String[]
    clean_fmt = lowercase(string(lstrip(fmt, '.')))

    for (k, p) in pairs(plots_to_save)
        if p isa LeafletMap
            fn = isempty(prefix) ? "$(k).html" : "$(prefix)_$(k).html"
            out_path = joinpath(save_dir, fn)
            save_html(p, out_path)
            push!(saved_paths, out_path)
        elseif p isa Plots.Plot
            fn = isempty(prefix) ? "$(k).$(clean_fmt)" : "$(prefix)_$(k).$(clean_fmt)"
            out_path = joinpath(save_dir, fn)
            save_plot(p, out_path; fmt = nothing, dpi = dpi)
            push!(saved_paths, out_path)
        elseif p isa NamedTuple || p isa Dict
            for (sub_k, sub_p) in pairs(p)
                if sub_p isa LeafletMap
                    fn = isempty(prefix) ? "$(k)_$(sub_k).html" : "$(prefix)_$(k)_$(sub_k).html"
                    out_path = joinpath(save_dir, fn)
                    save_html(sub_p, out_path)
                    push!(saved_paths, out_path)
                elseif sub_p isa Plots.Plot
                    fn = isempty(prefix) ? "$(k)_$(sub_k).$(clean_fmt)" : "$(prefix)_$(k)_$(sub_k).$(clean_fmt)"
                    out_path = joinpath(save_dir, fn)
                    save_plot(sub_p, out_path; fmt = nothing, dpi = dpi)
                    push!(saved_paths, out_path)
                end
            end
        end
    end
    return saved_paths
end

# =============================================================================
# Section 8: Bathymetry and Coastline Primitives
# =============================================================================

"""
    bathymetry_hillshade(elevation; lon = nothing, lat = nothing, dx = nothing,
                         dy = nothing, azimuth = 315.0, altitude = 45.0)
    -> Matrix{Float64}

Hillshade of an elevation grid in `(lon, lat)` order.

The surface gradient is computed with central differences over finite cells.
Cell spacings are metric: explicit `dx`/`dy` (in metres) take precedence,
otherwise `lon`/`lat` degree coordinates are converted to metres with the
longitude spacing weighted by `cosd(mean(lat))`; with neither, grid indices are
treated as unit spacing. The shading is the standard illumination model

```math
I = \\sin\\alpha \\cos s + \\cos\\alpha \\sin s \\cos(A - a),
```

where \$s\$ is the surface slope, \$A\$ the downhill aspect (bearing clockwise
from north), \$a\$ the sun azimuth, and \$\\alpha\$ the sun altitude. Non-finite
cells are ignored and returned as `NaN`. Values lie in \$[0, 1]\$, with 1
facing the light.
"""
function bathymetry_hillshade(
    elevation::AbstractMatrix;
    lon::Union{Nothing, AbstractVector} = nothing,
    lat::Union{Nothing, AbstractVector} = nothing,
    dx::Union{Nothing, Real} = nothing,
    dy::Union{Nothing, Real} = nothing,
    azimuth::Real = 315.0,
    altitude::Real = 45.0,
)
    z = _float_array_nan(elevation)
    n_x, n_y = size(z)
    shade = fill(NaN, size(z))
    (n_x < 3 || n_y < 3) && return shade
    cell_x, cell_y = _hillshade_spacing(z, lon, lat, dx, dy)
    az = deg2rad(azimuth)
    alt = deg2rad(altitude)
    for j in 2:(n_y - 1), i in 2:(n_x - 1)
        z_ij = z[i, j]
        neighbours = (z[i - 1, j], z[i + 1, j], z[i, j - 1], z[i, j + 1])
        all(isfinite, neighbours) && isfinite(z_ij) || continue
        dz_dx = (z[i + 1, j] - z[i - 1, j]) / (2 * cell_x)
        dz_dy = (z[i, j + 1] - z[i, j - 1]) / (2 * cell_y)
        slope = atan(hypot(dz_dx, dz_dy))
        # Downhill bearing clockwise from north: the gradient points uphill.
        aspect = atan(-dz_dx, -dz_dy)
        shade[i, j] = clamp(
            sin(alt) * cos(slope) + cos(alt) * sin(slope) * cos(az - aspect),
            0.0, 1.0,
        )
    end
    return shade
end

# Metric cell spacing for the hillshade gradient (metres per grid step).
function _hillshade_spacing(z, lon, lat, dx, dy)
    n_x, n_y = size(z)
    mean_lat = lat === nothing ? 0.0 : Statistics.mean(_float_array_nan(lat))
    m_per_deg = deg2rad(1.0) * 6_371_000.0
    cell_x = if dx !== nothing
        Float64(dx)
    elseif lon !== nothing
        length(lon) == n_x || throw(DimensionMismatch(
            "lon has $(length(lon)) values but the elevation grid has $n_x rows."))
        _coordinate_spacing(lon) * m_per_deg * cosd(mean_lat)
    else
        1.0
    end
    cell_y = if dy !== nothing
        Float64(dy)
    elseif lat !== nothing
        length(lat) == n_y || throw(DimensionMismatch(
            "lat has $(length(lat)) values but the elevation grid has $n_y columns."))
        _coordinate_spacing(lat) * m_per_deg
    else
        1.0
    end
    (isfinite(cell_x) && cell_x > 0.0) || throw(ArgumentError(
        "Longitude cell spacing must be positive and finite; got $cell_x m " *
        "(mean latitude $mean_lat)."))
    (isfinite(cell_y) && cell_y > 0.0) || throw(ArgumentError(
        "Latitude cell spacing must be positive and finite; got $cell_y m."))
    return cell_x, cell_y
end

function _coordinate_spacing(v::AbstractVector)
    length(v) >= 2 || throw(ArgumentError(
        "A coordinate vector used for gradient spacing needs at least two values."))
    s = Statistics.median(abs.(diff(Float64.(v))))
    s > 0.0 || throw(ArgumentError("Coordinate vector has zero spacing."))
    return s
end

"""
    plot_bathymetry(lon, lat, elevation; ...)
    plot_bathymetry(ds::TethysDataset; varname = "elevation", ...)

Static bathymetry map of an elevation grid in metres (positive up).

# Keyword Arguments
- `cmap`: Colour scheme symbol or `ColorScheme`; defaults to `:viridis`.
- `clims::Union{Nothing, Tuple}`: Value limits; defaults to the finite
  elevation range.
- `hillshade::Bool`: Overlay a shaded-relief layer derived from metric gradients
  (longitude spacing weighted by `cos(lat)`).
- `contours::Bool`, `contour_levels::Int`, `contour_color`: Optional isobaths.
- `coastline`: Ring collection (or `nothing`) drawn over the field.
- `title`, `colorbar_title`, `xlabel`, `ylabel`: Labels.
- `aspect_ratio`: Plot aspect; defaults to the geographic ratio
  \$1/\\cos\\bar\\varphi\$.
- `theme_kwargs`: NamedTuple of additional Plots attributes.
- `kwargs...`: Forwarded to `Plots.heatmap`.

# Returns
- `Plots.Plot`.

The dataset method reads the field through `TethysClimateData.bathymetry_arrays`, so
variable spelling and orientation are resolved exactly as elsewhere in the
ecosystem.
"""
function plot_bathymetry(
    lon::AbstractVector,
    lat::AbstractVector,
    elevation::AbstractMatrix;
    cmap = :viridis,
    clims = nothing,
    hillshade::Bool = false,
    contours::Bool = false,
    contour_levels::Int = 8,
    contour_color = :black,
    coastline = nothing,
    title::String = "Bathymetry",
    colorbar_title::Union{String, Nothing} = "Elevation (m)",
    xlabel::String = "Longitude",
    ylabel::String = "Latitude",
    aspect_ratio = nothing,
    theme_kwargs = NamedTuple(),
    kwargs...
)
    size(elevation) == (length(lon), length(lat)) || error(
        "Elevation grid $(size(elevation)) must have shape (lon, lat) = " *
        "($(length(lon)), $(length(lat))).")
    z = _float_array_nan(elevation)
    finite = filter(isfinite, z)
    isempty(finite) && error("Bathymetry grid has no finite values to plot.")
    limits = isnothing(clims) ? (minimum(finite), maximum(finite)) : clims

    cs = _get_cscheme(cmap)
    cb_grad = Plots.cgrad(cs.colors)
    eff_aspect = _resolve_static_aspect_ratio(
        lat; is_geo = true, aspect_ratio = aspect_ratio
    )

    p = Plots.heatmap(
        lon, lat, z';
        c = cb_grad,
        clims = limits,
        title = title,
        xlabel = xlabel,
        ylabel = ylabel,
        aspect_ratio = eff_aspect,
        colorbar = true,
        colorbar_title = colorbar_title,
        theme_kwargs...,
        kwargs...
    )

    if hillshade
        shade = bathymetry_hillshade(z; lon = lon, lat = lat)
        Plots.heatmap!(
            p, lon, lat, shade';
            c = :grays,
            alpha = 0.35,
            colorbar = false,
            label = nothing
        )
    end

    if contours
        # GR.contour expects size(z) == (length(x), length(y)), the opposite of
        # heatmap; z is already in (lon, lat) order.
        Plots.contour!(
            p, lon, lat, z;
            levels = contour_levels,
            color = contour_color,
            alpha = 0.45,
            linewidth = 0.6,
            label = nothing
        )
    end

    if !isnothing(coastline)
        for ring in coastline
            Plots.plot!(
                p, ring.lons, ring.lats;
                linecolor = :black,
                linewidth = 0.9,
                label = nothing
            )
        end
    end

    return p
end

function plot_bathymetry(
    ds::TethysDataset;
    varname::AbstractString = "elevation",
    kwargs...
)
    arrays = bathymetry_arrays(ds; varname = varname)
    return plot_bathymetry(arrays.lon, arrays.lat, arrays.elevation; kwargs...)
end

"""
    plot_coastline(rings; region = nothing, color = :black, linewidth = 1.0,
                   title = "Coastline", aspect_ratio = nothing, kwargs...) -> Plots.Plot

Static map of coastline rings, one polyline per ring.

`region` restricts both the drawn rings and the axis limits to a
`(lon_min, lon_max, lat_min, lat_max)` window; rings crossing the window are
drawn whole. `kwargs...` are forwarded to every `Plots.plot!` call.
"""
function plot_coastline(
    rings;
    region = nothing,
    color = :black,
    linewidth::Real = 1.0,
    title::String = "Coastline",
    aspect_ratio = nothing,
    kwargs...
)
    isempty(rings) && error("No coastline rings to plot.")
    if region !== nothing
        rings = [ring for ring in rings
                 if !(maximum(ring.lons) < region[1] || minimum(ring.lons) > region[2] ||
                      maximum(ring.lats) < region[3] || minimum(ring.lats) > region[4])]
        isempty(rings) && error("No coastline rings intersect region $(region).")
    end

    lons = reduce(vcat, ring.lons for ring in rings)
    lats = reduce(vcat, ring.lats for ring in rings)
    eff_aspect = _resolve_static_aspect_ratio(
        lats; is_geo = true, aspect_ratio = aspect_ratio
    )
    p = Plots.plot(
        title = title,
        xlabel = "Longitude",
        ylabel = "Latitude",
        aspect_ratio = eff_aspect,
        legend = false,
        framestyle = :box
    )
    for ring in rings
        Plots.plot!(p, ring.lons, ring.lats;
                    linecolor = color, linewidth = linewidth,
                    label = nothing, kwargs...)
    end
    if region !== nothing
        Plots.xlims!(p, region[1], region[2])
        Plots.ylims!(p, region[3], region[4])
    end
    return p
end

# =============================================================================
# Section 9: Habitat Suitability
# =============================================================================

"""
    plot_habitat_suitability(lon, lat, suitability; ...)
    plot_habitat_suitability(ds::TethysDataset; varname = "suitability", ...)

Static map of predicted habitat suitability over a grid.

# Keyword Arguments
- `captures`: Optional capture table (`lon`, `lat`, optionally `count`);
  presence records are drawn as markers sized by count.
- `cmap`: Colour scheme, default `:viridis`.
- `clims`: Value limits; default `[0, 1]` for probability-like values,
  otherwise the finite range.
- `coastline`: Optional ring collection drawn in black.
- `time_index`: Slice of the `:time` axis when `suitability` is a cube; required
  when the cube holds more than one time slice.
- `title`, `colorbar_title`, `xlabel`, `ylabel`: Labels.
- `aspect_ratio`: Plot aspect; defaults to the geographic ratio.
- `theme_kwargs`: NamedTuple of additional Plots attributes.
- `kwargs...`: Forwarded to `Plots.heatmap`.

# Returns
- `Plots.Plot`.
"""
function plot_habitat_suitability(
    lon::AbstractVector,
    lat::AbstractVector,
    suitability::AbstractArray;
    captures = nothing,
    cmap = :viridis,
    clims = nothing,
    coastline = nothing,
    time_index::Union{Nothing, Int} = nothing,
    title::String = "Habitat suitability",
    colorbar_title::Union{String, Nothing} = "Suitability",
    xlabel::String = "Longitude",
    ylabel::String = "Latitude",
    aspect_ratio = nothing,
    theme_kwargs = NamedTuple(),
    kwargs...
)
    z = if ndims(suitability) == 3
        n_time = size(suitability, 3)
        k = if time_index === nothing
            n_time == 1 || throw(ArgumentError(
                "suitability is a 3-D cube with $n_time time slices; " *
                "pass time_index to select one."))
            1
        else
            time_index
        end
        1 <= k <= n_time || throw(BoundsError(size(suitability, 3), k))
        @view suitability[:, :, k]
    elseif ndims(suitability) == 2
        suitability
    else
        throw(ArgumentError(
            "suitability must be 2-D (lon, lat) or 3-D (lon, lat, time); " *
            "got $(ndims(suitability)) dimensions."))
    end
    z = _float_array_nan(z)
    size(z) == (length(lon), length(lat)) || error(
        "Suitability grid $(size(z)) must have shape (lon, lat) = " *
        "($(length(lon)), $(length(lat))).")
    finite = filter(isfinite, z)
    isempty(finite) && error("Habitat suitability has no finite values to plot.")
    limits = if !isnothing(clims)
        clims
    elseif all(0.0 .<= finite .<= 1.0)
        (0.0, 1.0)
    else
        (minimum(finite), maximum(finite))
    end

    cs = _get_cscheme(cmap)
    cb_grad = Plots.cgrad(cs.colors)
    eff_aspect = _resolve_static_aspect_ratio(
        lat; is_geo = true, aspect_ratio = aspect_ratio)
    p = Plots.heatmap(
        lon, lat, z';
        c = cb_grad,
        clims = limits,
        title = title,
        xlabel = xlabel,
        ylabel = ylabel,
        aspect_ratio = eff_aspect,
        colorbar = true,
        colorbar_title = colorbar_title,
        theme_kwargs...,
        kwargs...
    )

    if captures !== nothing && nrow(DataFrames.DataFrame(captures)) > 0
        table = DataFrames.DataFrame(captures)
        marker_size = hasproperty(table, :count) ?
            max.(1.5, 1.5 .+ 2.5 .* log1p.(Float64.(table.count))) : 3.0
        Plots.scatter!(
            p, table.lon, table.lat;
            markersize = marker_size,
            markercolor = :white,
            markerstrokecolor = :black,
            markerstrokewidth = 0.5,
            markeralpha = 0.8,
            label = nothing
        )
    end

    if !isnothing(coastline)
        for ring in coastline
            Plots.plot!(p, ring.lons, ring.lats;
                        linecolor = :black, linewidth = 0.9, label = nothing)
        end
    end
    return p
end

function plot_habitat_suitability(
    ds::TethysDataset;
    varname::AbstractString = "suitability",
    kwargs...
)
    haskey(ds.variables, varname) || error(
        "Dataset has no $(repr(varname)) variable. Declared: " *
        join(sort!(collect(keys(ds.variables))), ", ") * ".")
    lon, _ = Tethys.axis(ds, :lon)
    lat, _ = Tethys.axis(ds, :lat)
    return plot_habitat_suitability(
        Float64.(lon), Float64.(lat), ds.variables[varname].data; kwargs...)
end

"""
    plot_partial_effect(x, y; ribbon = nothing, ...)

Line plot of a partial-dependence curve, optionally with an uncertainty
ribbon.

# Keyword Arguments
- `ribbon`: `nothing`, a half-width vector, or a matrix with lower and upper
  bounds as columns.
- `color`, `linewidth`, `marker`: line styling.
- `ribbon_alpha`: Ribbon transparency.
- `title`, `xlabel`, `ylabel`: Labels.
- `kwargs...`: Forwarded to `Plots.plot`.

# Returns
- `Plots.Plot`.
"""
function plot_partial_effect(
    x::AbstractVector{<:Real},
    y::AbstractVector{<:Real};
    ribbon = nothing,
    color = :navy,
    linewidth::Real = 1.8,
    marker = :circle,
    ribbon_alpha::Real = 0.25,
    title::String = "Partial effect",
    xlabel::String = "Covariate",
    ylabel::String = "Predicted suitability",
    kwargs...
)
    length(x) == length(y) || error(
        "x has $(length(x)) values but y has $(length(y)).")
    p = Plots.plot(
        x, y;
        color = color,
        linewidth = linewidth,
        marker = marker,
        markersize = 3,
        title = title,
        xlabel = xlabel,
        ylabel = ylabel,
        legend = false,
        kwargs...
    )
    if ribbon !== nothing
        lower, upper = if ribbon isa AbstractMatrix
            (ribbon[:, 1], ribbon[:, end])
        else
            (y .- ribbon, y .+ ribbon)
        end
        Plots.plot!(p, x, lower; linealpha = 0, fillrange = upper,
                    fillcolor = color, fillalpha = ribbon_alpha, label = nothing)
    end
    return p
end

