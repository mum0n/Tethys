using Test
using Tethys
using Tethys: TethysPlots
using ColorSchemes
using Plots
using Graphs
using DataFrames
using SparseArrays
using LinearAlgebra

# Minimal strict RFC 8259 JSON parser for validating embedded Leaflet GeoJSON
# without adding external test dependencies.
function _parse_json_strict(s::AbstractString)
    str = String(s)
    pos = firstindex(str)
    last_idx = lastindex(str)

    function skip_ws()
        while pos <= last_idx && str[pos] in (' ', '\t', '\r', '\n')
            pos = nextind(str, pos)
        end
    end

    function parse_string()
        str[pos] == '"' || error("Expected '\"' at byte $pos")
        pos = nextind(str, pos)
        buf = IOBuffer()
        while pos <= last_idx
            c = str[pos]
            if c == '"'
                pos = nextind(str, pos)
                return String(take!(buf))
            elseif c == '\\'
                pos = nextind(str, pos)
                pos <= last_idx || error("Unterminated escape")
                esc = str[pos]
                if esc == '"'
                    write(buf, '"')
                elseif esc == '\\'
                    write(buf, '\\')
                elseif esc == '/'
                    write(buf, '/')
                elseif esc == 'b'
                    write(buf, '\b')
                elseif esc == 'f'
                    write(buf, '\f')
                elseif esc == 'n'
                    write(buf, '\n')
                elseif esc == 'r'
                    write(buf, '\r')
                elseif esc == 't'
                    write(buf, '\t')
                elseif esc == 'u'
                    u_start = nextind(str, pos)
                    u_end = u_start
                    for _ in 1:3
                        u_end = nextind(str, u_end)
                    end
                    hex = str[u_start:u_end]
                    write(buf, Char(parse(UInt32, hex, base = 16)))
                    pos = u_end
                else
                    error("Invalid JSON escape '\\$esc'")
                end
                pos = nextind(str, pos)
            elseif codepoint(c) < 0x20
                error("Unescaped control character in JSON string")
            else
                write(buf, c)
                pos = nextind(str, pos)
            end
        end
        error("Unterminated JSON string")
    end

    function parse_value()
        skip_ws()
        pos <= last_idx || error("Unexpected end of JSON")
        c = str[pos]
        if c == '"'
            return parse_string()
        elseif c == '{'
            pos = nextind(str, pos)
            skip_ws()
            d = Dict{String, Any}()
            if pos <= last_idx && str[pos] == '}'
                pos = nextind(str, pos)
                return d
            end
            while true
                skip_ws()
                k = parse_string()
                skip_ws()
                str[pos] == ':' || error("Expected ':' at byte $pos")
                pos = nextind(str, pos)
                d[k] = parse_value()
                skip_ws()
                if str[pos] == '}'
                    pos = nextind(str, pos)
                    return d
                elseif str[pos] == ','
                    pos = nextind(str, pos)
                else
                    error("Expected ',' or '}' at byte $pos")
                end
            end
        elseif c == '['
            pos = nextind(str, pos)
            skip_ws()
            arr = Any[]
            if pos <= last_idx && str[pos] == ']'
                pos = nextind(str, pos)
                return arr
            end
            while true
                push!(arr, parse_value())
                skip_ws()
                if str[pos] == ']'
                    pos = nextind(str, pos)
                    return arr
                elseif str[pos] == ','
                    pos = nextind(str, pos)
                else
                    error("Expected ',' or ']' at byte $pos")
                end
            end
        elseif startswith(SubString(str, pos), "true")
            pos = nextind(str, pos, 4)
            return true
        elseif startswith(SubString(str, pos), "false")
            pos = nextind(str, pos, 5)
            return false
        elseif startswith(SubString(str, pos), "null")
            pos = nextind(str, pos, 4)
            return nothing
        elseif c == '-' || isdigit(c)
            m = match(r"^-?(?:0|[1-9]\d*)(?:\.\d+)?(?:[eE][+-]?\d+)?", SubString(str, pos))
            m === nothing && error("Invalid JSON number at byte $pos")
            num_str = m.match
            pos += ncodeunits(num_str)
            return occursin(r"[.eE]", num_str) ? parse(Float64, num_str) : parse(Int64, num_str)
        else
            error("Unexpected JSON token starting with '$c' at byte $pos")
        end
    end

    val = parse_value()
    skip_ws()
    pos > last_idx || error("Trailing content in JSON at byte $pos")
    return val
end

function _extract_js_var(html::AbstractString, varname::AbstractString)
    m = match(Regex("var\\s+" * varname * "\\s*=\\s*(.+?);\\r?\\n"), html)
    m === nothing && error("Variable $varname not found in HTML")
    return m.captures[1]
end

@testset "TethysPlots Test Suite" begin
    # 1. Synthetic Geometry & Tessellation Setup
    poly1 = [(-64.0, 44.0), (-63.0, 44.0), (-63.0, 45.0), (-64.0, 45.0)]
    poly2 = [(-63.0, 44.0), (-62.0, 44.0), (-62.0, 45.0), (-63.0, 45.0)]
    polys = [poly1, poly2]
    cents = [(-63.5, 44.5), (-62.5, 44.5)]
    g = SimpleGraph(2)
    add_edge!(g, 1, 2)
    W = spzeros(Float64, 2, 2)
    W[1, 2] = 1.0
    W[2, 1] = 1.0

    au = (
        polygons = polys,
        centroids = cents,
        graph = g,
        W = W,
        hull_coords = [(-64.0, 44.0), (-62.0, 44.0), (-62.0, 45.0), (-64.0, 45.0)]
    )

    @testset "Coordinate Transformations" begin
        # Zone 20 UTM coordinate conversion test
        lon, lat = utm_to_lonlat(500.0, 4900.0; zone = 20, is_km = true)
        @test -66.0 <= lon <= -60.0
        @test 43.0 <= lat <= 46.0

        x_km, y_km = lonlat_to_utm(lon, lat; zone = 20, is_km = true)
        @test isapprox(x_km, 500.0, atol = 1e-2)
        @test isapprox(y_km, 4900.0, atol = 1e-2)
    end

    @testset "Static Choropleth & Hexagonal Field" begin
        vals = [12.5, 18.2]
        p_choro = choropleth(polys, vals; title = "Test Choropleth")
        @test p_choro isa Plots.Plot

        p_hex = plot_hexagonal_field(vals, au; title = "Test Hex Field")
        @test p_hex isa Plots.Plot

        p_hsi = plot_hsi_choropleth([0.3, 0.8], au; show_centroids = true)
        @test p_hsi isa Plots.Plot

        p_diff = plot_diffusion_map([0.5, 1.2], au)
        @test p_diff isa Plots.Plot

        Gamma = [0.8 0.2; 0.3 0.7]
        p_res = plot_residence_time_map(Gamma, au)
        @test p_res isa Plots.Plot
    end

    @testset "Spatial Partitioning & Graph Plot" begin
        p_graph = spatial_graph_plot(cents, g; polygons = polys)
        @test p_graph isa Plots.Plot

        p_part = plot_partition(au; title = "Areal Units")
        @test p_part isa Plots.Plot
    end

    @testset "Continuous Spatial Surface" begin
        coords = [-63.5 44.5; -62.5 44.5; -63.0 44.8]
        z_vals = [2.0, 5.0, 3.5]
        p_surf = plot_spatial_surface(coords, z_vals; grid_res = 30)
        @test p_surf isa Plots.Plot

        df = DataFrame(lon = [-63.5, -62.5, -63.0], lat = [44.5, 44.5, 44.8])
        p_surf_df = plot_spatial_surface(df, z_vals; grid_res = 30)
        @test p_surf_df isa Plots.Plot
    end

    @testset "Advection & Velocity Fields" begin
        p_adv = plot_advection_arrows(au; hsi = [0.2, 0.9], velocity = 1.5)
        @test p_adv isa Plots.Plot

        p_vel = plot_advection_arrows(au; hsi = [0.2, 0.9])
        @test p_vel isa Plots.Plot
    end

    @testset "Hydrodynamic Diagnostics" begin
        hydro = (
            N2 = [1e-4 2e-4; 1.5e-4 2.5e-4],
            salinity = [31.5 32.8; 31.8 33.1],
            temperature = [14.0 6.0; 13.5 5.5],
            kappa_v = [1e-3 1e-5; 2e-3 1.2e-5],
            nu_v = [1e-2 1e-4; 1.5e-2 1.1e-4],
            depth_levels = [5.0, 50.0],
            depths = [80.0, 110.0]
        )

        p_strat = plot_hydrodynamic_stratification(hydro, au; depth_level = 1)
        @test p_strat isa Plots.Plot

        p_diff = plot_hydrodynamic_diffusion(hydro, au; depth_level = 1)
        @test p_diff isa Plots.Plot

        p_sec = plot_hydrodynamic_section(hydro, au; var = :temperature)
        @test p_sec isa Plots.Plot
    end

    @testset "Timeseries CI & Export" begin
        x = 2010:2020
        y_mean = sin.(1:11)
        y_low = y_mean .- 0.5
        y_up = y_mean .+ 0.5

        p_ci = timeseries_ci(x, y_mean, y_low, y_up; title = "Trend")
        @test p_ci isa Plots.Plot

        theme = create_theme(; fontsize = 11)
        @test theme.legendfontsize == 11

        tmp_file = joinpath(tempdir(), "test_tethys_plot.png")
        saved = save_plot(p_ci, tmp_file)
        @test isfile(saved)
        rm(saved; force = true)
    end

    @testset "Interactive Leaflet HTML Maps" begin
        vals = [12.5, 18.2]
        m_choro = choropleth(polys, vals; mode = :leaflet)
        @test m_choro isa LeafletMap
        @test occursin("<html", m_choro.html)

        m_graph = spatial_graph_plot(au = au, mode = :leaflet)
        @test m_graph isa LeafletMap

        m_hsi = plot_hsi_choropleth([0.3, 0.8], au; mode = :leaflet)
        @test m_hsi isa LeafletMap

        m_diff = plot_diffusion_map([0.5, 1.2], au; mode = :leaflet)
        @test m_diff isa LeafletMap

        Gamma = [0.8 0.2; 0.3 0.7]
        m_res = plot_residence_time_map(Gamma, au; mode = :leaflet)
        @test m_res isa LeafletMap

        m_adv = plot_advection_arrows(au; hsi = [0.2, 0.9], mode = :leaflet)
        @test m_adv isa LeafletMap

        tmp_html = joinpath(tempdir(), "test_leaflet_map.html")
        saved_html = save_html(m_choro, tmp_html)
        @test isfile(saved_html)
        rm(saved_html; force = true)
    end

    @testset "Leaflet JSON Validity, Non-Finite Values & Escaping" begin
        # Non-finite values (NaN, Inf, -Inf) must serialize as JSON null
        m_nan = choropleth(polys, [1.5, NaN]; mode = :leaflet)
        gj = _parse_json_strict(_extract_js_var(m_nan.html, "geojsonData"))
        @test gj["type"] == "FeatureCollection"
        @test length(gj["features"]) == 2
        @test gj["features"][1]["properties"]["value"] == 1.5
        @test gj["features"][2]["properties"]["value"] === nothing
        @test gj["features"][2]["properties"]["value_str"] == "No data"
        @test occursin("No data", m_nan.html)
        @test occursin("L.control.scale", m_nan.html)

        m_inf = choropleth(polys, [Inf, -Inf]; mode = :leaflet)
        gj_inf = _parse_json_strict(_extract_js_var(m_inf.html, "geojsonData"))
        @test gj_inf["features"][1]["properties"]["value"] === nothing
        @test gj_inf["features"][2]["properties"]["value"] === nothing

        # Hostile strings in title, tooltip_prefix, colorbar_label, and extra_props
        hostile = "A \"quoted\" 'label' \\ </script><script>alert(1)</script>\nline2"
        m_esc = leaflet_choropleth(
            polys, [1.0, 2.0];
            title = hostile,
            tooltip_prefix = hostile,
            colorbar_label = hostile,
            extra_props = Dict(1 => Dict("note" => hostile))
        )
        gj_esc = _parse_json_strict(_extract_js_var(m_esc.html, "geojsonData"))
        @test gj_esc["features"][1]["properties"]["note"] == hostile
        @test !occursin("<script>alert(1)</script>", m_esc.html)

        # Deterministic map IDs and TethysPlots branding
        m_a = choropleth(polys, [1.0, 2.0]; mode = :leaflet, title = "Stable Map")
        m_b = choropleth(polys, [1.0, 2.0]; mode = :leaflet, title = "Stable Map")
        @test m_a.html == m_b.html
        @test !occursin("TethysBayes", m_a.html)
        @test occursin("TethysPlots", m_a.html)

        # Spacetime map with NaN and Inf
        st_data = Dict(2020 => [1.0, NaN], 2021 => [Inf, 3.0])
        m_st = leaflet_spacetime_map([2020, 2021], st_data, au)
        td = _parse_json_strict(_extract_js_var(m_st.html, "timeData"))
        @test td["2020"]["vals"][1] == 1.0
        @test td["2020"]["vals"][2] === nothing
        @test td["2021"]["vals"][1] === nothing
        @test td["2021"]["vals"][2] == 3.0

        # Current density map with NaN
        m_cd = leaflet_current_density_map(au, [0.25, NaN])
        cd_gj = _parse_json_strict(_extract_js_var(m_cd.html, "rawGeojson"))
        @test cd_gj["features"][1]["properties"]["density"] == 0.25
        @test cd_gj["features"][2]["properties"]["density"] === nothing
        @test !occursin("TethysBayes", m_cd.html)
    end

    @testset "Unified ColorSchemes & Custom Palette Parity" begin
        custom_cs = ColorSchemes.ColorScheme([RGB(1.0, 0.0, 0.0), RGB(0.0, 0.0, 1.0)])

        for scheme in (:viridis, :RdBu, custom_cs)
            cs = TethysPlots._get_cscheme(scheme)
            for v in (0.0, 0.25, 0.5, 0.75, 1.0)
                static_hex = TethysPlots._rgb_to_hex(
                    TethysPlots._map_color_from_range(cs, v, 0.0, 1.0)
                )
                leaflet_hex = TethysPlots._map_val_to_hex(v, 0.0, 1.0, cs)
                @test static_hex == leaflet_hex
            end
        end

        # Inf and NaN both map to neutral gray in both backends
        cs_v = TethysPlots._get_cscheme(:viridis)
        @test TethysPlots._map_color_from_range(cs_v, NaN, 0.0, 1.0) == RGB(0.9, 0.9, 0.9)
        @test TethysPlots._map_color_from_range(cs_v, Inf, 0.0, 1.0) == RGB(0.9, 0.9, 0.9)
        @test TethysPlots._map_val_to_hex(NaN, 0.0, 1.0, cs_v) == "#64748b"
        @test TethysPlots._map_val_to_hex(-Inf, 0.0, 1.0, cs_v) == "#64748b"

        # Custom ColorScheme is honored by choropleth in both backends
        p_custom = choropleth(polys, [0.0, 1.0]; cmap = custom_cs, clims = (0.0, 1.0))
        @test RGB(p_custom.series_list[1][:fillcolor]) == RGB(1.0, 0.0, 0.0)
        @test RGB(p_custom.series_list[2][:fillcolor]) == RGB(0.0, 0.0, 1.0)

        m_custom = choropleth(polys, [0.0, 1.0]; mode = :leaflet, cmap = custom_cs, clims = (0.0, 1.0))
        gj_custom = _parse_json_strict(_extract_js_var(m_custom.html, "geojsonData"))
        @test gj_custom["features"][1]["properties"]["fillColor"] == "#ff0000"
        @test gj_custom["features"][2]["properties"]["fillColor"] == "#0000ff"
    end

    @testset "Static Geographic Aspect Ratio" begin
        p_planar = choropleth(polys, [1.0, 2.0])
        @test p_planar.subplots[1][:aspect_ratio] == :equal

        p_geo = choropleth(polys, [1.0, 2.0]; is_geo = true)
        @test isapprox(p_geo.subplots[1][:aspect_ratio], 1.0 / cosd(44.5); atol = 1e-6)
    end

    @testset "Hydrodynamic Section Masking, Sign Normalization & Validation" begin
        # 3 stations at same lon (-63.5): two share lat=44.5 (duplicate x) and one at lat=45.5
        au_sec = (
            polygons = [poly1, poly1, poly2],
            centroids = [(-63.5, 44.5), (-63.5, 44.5), (-63.5, 45.5)]
        )
        hydro_mask = (
            temperature = [10.0 5.0; 12.0 7.0; 14.0 8.0],
            depth_levels = [-10.0, -60.0], # negative elevation convention
            depths = [-30.0, -30.0, -100.0] # station 1&2 seafloor at 30m -> z=60m is sub-seafloor
        )
        p_sec = plot_hydrodynamic_section(hydro_mask, au_sec; var = :temperature, coordinate = :lon)
        @test p_sec isa Plots.Plot
        @test occursin("along lat at lon=", p_sec.subplots[1][:title])

        # Heatmap series is series 1: x should have 2 unique stations, z normalized to [10.0, 60.0]
        hm = p_sec.series_list[1]
        @test length(hm[:x]) == 2
        @test hm[:y] == [10.0, 60.0]
        zmat = hm[:z].surf
        @test isapprox(zmat[1, 1], 11.0; atol = 1e-12) # mean of 10.0 and 12.0
        @test isnan(zmat[2, 1])                        # masked below 30m seafloor
        @test isapprox(zmat[1, 2], 14.0; atol = 1e-12)
        @test isapprox(zmat[2, 2], 8.0; atol = 1e-12)  # above 100m seafloor

        # Dimension mismatch on z_coords must raise DimensionMismatch
        @test_throws DimensionMismatch plot_hydrodynamic_section(
            hydro_mask, au_sec; var = :temperature, z_coords = [10.0, 30.0, 60.0]
        )
    end

    @testset "Timeseries CI Validation, Save Extension & Residence Convergence" begin
        @test_throws ArgumentError timeseries_ci(Float64[], Float64[], Float64[], Float64[])
        @test_throws DimensionMismatch timeseries_ci(1:3, [1.0, 2.0], [0.5, 1.5], [1.5, 2.5])
        @test_throws DimensionMismatch timeseries_ci(1:2, [1.0, 2.0], [0.5], [1.5, 2.5])
        @test_throws ArgumentError timeseries_ci(1:2, [1.0, 2.0], [1.5, 1.5], [2.0, 2.5])
        @test_throws ArgumentError timeseries_ci(1:2, [1.0, 2.0], [0.5, 1.5], [0.8, 2.5])

        # Non-finite entries render as gaps without throwing
        p_nan_ci = timeseries_ci(1:3, [1.0, NaN, 3.0], [0.5, NaN, 2.5], [1.5, NaN, 3.5])
        @test p_nan_ci isa Plots.Plot

        # save_plot replaces existing known extension when fmt is provided
        tmp_png = joinpath(tempdir(), "test_ext_replace.png")
        saved_pdf = save_plot(p_nan_ci, tmp_png; fmt = "pdf")
        @test endswith(saved_pdf, "test_ext_replace.pdf")
        @test !endswith(saved_pdf, ".png.pdf")
        @test isfile(saved_pdf)
        rm(saved_pdf; force = true)

        # Stationary distribution convergence
        Gamma = [0.8 0.2; 0.3 0.7]
        pi_stat = TethysPlots._stationary_distribution(Gamma)
        @test isapprox(pi_stat, [0.6, 0.4]; atol = 1e-9)
        @test_throws DimensionMismatch TethysPlots._stationary_distribution([0.5 0.5])
    end

    @testset "Log-Scale, Extrema, Categorical & Uncertainty Choropleths" begin
        # clims = :extrema and scale = :log10
        p_ext = choropleth(polys, [1.0, 100.0]; clims = :extrema)
        @test p_ext isa Plots.Plot

        m_ext = choropleth(polys, [1.0, 100.0]; mode = :leaflet, clims = :extrema)
        @test m_ext.metadata[:vmin] == 1.0
        @test m_ext.metadata[:vmax] == 100.0

        p_log = choropleth(polys, [1.0, 100.0]; scale = :log10, clims = :extrema)
        @test p_log isa Plots.Plot

        m_log = choropleth(polys, [1.0, 100.0]; mode = :leaflet, scale = :log10, clims = :extrema)
        gj_log = _parse_json_strict(_extract_js_var(m_log.html, "geojsonData"))
        @test gj_log["features"][1]["properties"]["value"] == 1.0
        @test gj_log["features"][2]["properties"]["value"] == 100.0
        @test m_log.metadata[:scale] == :log10

        @test_throws ArgumentError choropleth(polys, [0.0, 10.0]; scale = :log10)
        @test_throws ArgumentError choropleth(polys, [-1.0, 10.0]; scale = :log10)
        @test_throws ArgumentError choropleth(polys, [1.0, 10.0]; scale = :log10, center_zero = true)
        @test_throws ArgumentError choropleth(polys, [1.0, 10.0]; scale = :sqrt)
        @test_throws ArgumentError choropleth(polys, [1.0, 10.0]; clims = :invalid)

        # Categorical choropleths (string, missing, integer with categorical = true)
        cats = Union{Missing, String}["Sand", missing]
        p_cat = choropleth(polys, cats; title = "Substrate")
        @test p_cat isa Plots.Plot

        m_cat = choropleth(polys, cats; mode = :leaflet, title = "Substrate")
        gj_cat = _parse_json_strict(_extract_js_var(m_cat.html, "geojsonData"))
        @test gj_cat["features"][1]["properties"]["category"] == "Sand"
        @test gj_cat["features"][2]["properties"]["category"] === nothing
        @test gj_cat["features"][2]["properties"]["value_str"] == "No data"
        @test m_cat.metadata[:categorical] == true

        p_cat_int = choropleth(polys, [1, 2]; categorical = true, levels = [1, 2])
        @test p_cat_int isa Plots.Plot
        @test_throws ArgumentError choropleth(polys, ["Sand", "Mud"]; levels = ["Sand"])

        # Uncertainty encoding (values_sd)
        p_sd_alpha = choropleth(polys, [10.0, 20.0]; values_sd = [0.5, 2.0])
        @test p_sd_alpha isa Plots.Plot
        @test p_sd_alpha.series_list[1][:fillalpha] > p_sd_alpha.series_list[2][:fillalpha]

        p_sd_side = choropleth(
            polys, [10.0, 20.0];
            values_sd = [0.5, 2.0],
            uncertainty_mode = :side_by_side
        )
        @test p_sd_side isa Plots.Plot
        @test length(p_sd_side.subplots) == 2

        m_sd = choropleth(polys, [10.0, 20.0]; mode = :leaflet, values_sd = [0.5, 2.0])
        gj_sd = _parse_json_strict(_extract_js_var(m_sd.html, "geojsonData"))
        @test gj_sd["features"][1]["properties"]["sd"] == 0.5
        @test gj_sd["features"][1]["properties"]["fillOpacity"] > gj_sd["features"][2]["properties"]["fillOpacity"]

        @test_throws ArgumentError choropleth(polys, [10.0, 20.0]; values_sd = [-0.1, 1.0])
        @test_throws DimensionMismatch choropleth(polys, [10.0, 20.0]; values_sd = [0.5])
    end

    @testset "Static Scale Bar & North Arrow" begin
        p_cart = choropleth(
            polys, [1.0, 2.0];
            is_geo = true,
            show_scale_bar = true,
            show_north_arrow = true
        )
        @test p_cart isa Plots.Plot

        p_plain = choropleth(polys, [1.0, 2.0])
        add_scale_bar!(p_plain; units = "km", position = :bottomright)
        add_north_arrow!(p_plain; position = :topleft)
        @test p_plain isa Plots.Plot

        @test_throws ArgumentError add_scale_bar!(p_plain; position = :center)
        @test_throws ArgumentError add_north_arrow!(p_plain; position = :center)
    end

    @testset "Interactive Hydrodynamic Dashboard & Particle Tracks" begin
        hydro_nan = (
            N2 = [1e-4 NaN; 1.5e-4 2.5e-4],
            salinity = [31.5 32.8; 31.8 33.1],
            temperature = [14.0 6.0; 13.5 5.5],
            kappa_v = [1e-3 1e-5; 2e-3 1.2e-5],
            nu_v = [1e-2 1e-4; 1.5e-2 1.1e-4],
            depth_levels = [5.0, 50.0]
        )
        m_strat = plot_hydrodynamic_stratification(hydro_nan, au; mode = :leaflet)
        @test m_strat isa LeafletMap
        hd = _parse_json_strict(_extract_js_var(m_strat.html, "hydroData"))
        @test haskey(hd, "temperature")
        @test hd["N2"]["slices"][2]["vals"][1] === nothing

        m_diff = plot_hydrodynamic_diffusion(hydro_nan, au; mode = :leaflet, depth_level = 2)
        @test m_diff isa LeafletMap
        @test m_diff.metadata[:depth_level] == 2

        @test_throws BoundsError leaflet_hydrodynamic_dashboard(hydro_nan, au; depth_level = 5)
        @test_throws ArgumentError leaflet_hydrodynamic_dashboard(hydro_nan, au; var = :nonexistent)

        # Coordinate vector trajectories
        coord_tracks = [[(-63.5, 44.5), (-63.0, 44.6), (-62.5, 44.5)]]
        m_tr1 = leaflet_particle_tracks(coord_tracks; au = au, labels = ["Drifter A"])
        @test m_tr1 isa LeafletMap
        td1 = _parse_json_strict(_extract_js_var(m_tr1.html, "tracksData"))
        @test length(td1["features"]) == 1
        @test td1["features"][1]["properties"]["label"] == "Drifter A"

        # Unit-index matrix trajectories
        unit_mat = [1 2 1; 2 1 2]
        m_tr2 = leaflet_particle_tracks(unit_mat; au = au)
        @test m_tr2 isa LeafletMap
        td2 = _parse_json_strict(_extract_js_var(m_tr2.html, "tracksData"))
        @test length(td2["features"]) == 2

        @test_throws ArgumentError leaflet_particle_tracks(unit_mat)
    end

    @testset "Bathymetry and Coastline Primitives" begin
        lons = collect(-64.0:0.5:-62.0)
        lats = collect(43.0:0.5:45.0)
        elev = [-(100.0 + i + j) for i in 1:5, j in 1:5]
        d_lon = Dimension(name = :lon, size = length(lons), coords = lons,
                          units = "degrees_east")
        d_lat = Dimension(name = :lat, size = length(lats), coords = lats,
                          units = "degrees_north")
        crs = CoordinateSystem(crs = "EPSG:4326")
        ga = TethysArray(elev, (d_lon, d_lat), crs, Dict{String, Any}("units" => "m"))
        ds = TethysDataset(
            Dict("elevation" => ga),
            Dict(:lon => TethysArray(lons; dims = [d_lon]),
                 :lat => TethysArray(lats; dims = [d_lat])),
            Dict(:lon => d_lon, :lat => d_lat);
            crs = crs,
        )

        ring = (name = "island", code = :island,
                lons = [0.0, 1.0, 1.0, 0.0, 0.0],
                lats = [0.0, 0.0, 1.0, 1.0, 0.0])

        @test plot_bathymetry(ds) isa Plots.Plot
        @test plot_bathymetry(ds; hillshade = true, contours = true,
                              coastline = [ring]) isa Plots.Plot
        @test plot_coastline([ring]) isa Plots.Plot
        @test plot_coastline([ring]; region = (-1.0, 2.0, -1.0, 2.0)) isa Plots.Plot
        @test_throws ErrorException plot_coastline(NamedTuple[])
        @test_throws ErrorException plot_bathymetry(lons, lats, fill(NaN, 5, 5))

        shade = bathymetry_hillshade(elev)
        @test size(shade) == size(elev)
        @test all(v -> !isfinite(v) || (0.0 <= v <= 1.0), shade)
    end

    @testset "Habitat Suitability and Partial Effect" begin
        lons = collect(-64.0:0.5:-62.0)
        lats = collect(43.0:0.5:45.0)
        suit = [0.1 + 0.02i + 0.01j for i in 1:5, j in 1:5]
        @test plot_habitat_suitability(lons, lats, suit) isa Plots.Plot

        captures = DataFrame(lon = [-63.5, -63.0], lat = [44.0, 44.5],
                             count = [1, 4])
        @test plot_habitat_suitability(lons, lats, suit; captures = captures) isa Plots.Plot

        cube = cat(suit, suit .+ 0.1; dims = 3)
        @test plot_habitat_suitability(lons, lats, cube; time_index = 2) isa Plots.Plot

        d_lon = Dimension(name = :lon, size = length(lons), coords = lons)
        d_lat = Dimension(name = :lat, size = length(lats), coords = lats)
        crs = CoordinateSystem(crs = "EPSG:4326")
        ds = TethysDataset(
            Dict("suitability" => TethysArray(suit, (d_lon, d_lat), crs)),
            Dict(:lon => TethysArray(lons; dims = [d_lon]),
                 :lat => TethysArray(lats; dims = [d_lat])),
            Dict(:lon => d_lon, :lat => d_lat);
            crs = crs,
        )
        @test plot_habitat_suitability(ds) isa Plots.Plot
        @test_throws ErrorException plot_habitat_suitability(ds; varname = "absent")

        pe = plot_partial_effect(collect(1.0:5.0), [0.2, 0.4, 0.5, 0.45, 0.3];
                                 ribbon = fill(0.05, 5))
        @test pe isa Plots.Plot
        @test_throws ErrorException plot_partial_effect([1.0, 2.0], [0.1])
    end
end
