    if :types in ACTIVE_SEGMENTS
        @testset "Types: Dimension, Array, and Dataset" begin
            d_lon = Dimension(name = :lon, size = 10, coords = range(-70.0, -60.0, length = 10))
            d_lat = Dimension(name = :lat, size = 8, coords = range(40.0, 47.0, length = 8))
            d_time = Dimension(name = :time, size = 5, dim_type = DIM_TEMPORAL)

            @test d_lon.name == :lon
            @test d_lon.size == 10
            @test d_time.dim_type == DIM_TEMPORAL

            crs = CoordinateSystem(crs = "EPSG:4326")
            @test !is_cartesian(crs)
            @test is_cartesian(CoordinateSystem())

            data = rand(10, 8)
            ga = TethysArray(data; dims = [d_lon, d_lat], crs = crs)
            @test size(ga) == (10, 8)
            @test ndims(ga) == 2
            @test ga[1, 1] == data[1, 1]

            ds = TethysDataset(
                Dict("temperature" => ga),
                Dict(:lon => TethysArray(collect(d_lon.coords); dims = [d_lon]),
                     :lat => TethysArray(collect(d_lat.coords); dims = [d_lat])),
                Dict(:lon => d_lon, :lat => d_lat),
                crs,
                Dict{String, Any}("title" => "Test Dataset"),
                nothing,
                "memory://test"
            )

            @test haskey(ds, "temperature")
            @test ds["temperature"] isa TethysArray
            @test ds.temperature isa TethysArray
            @test haskey(ds.coords, :lon)
            @test ds.dims[:lon].size == 10
        end
    end

    if :config in ACTIVE_SEGMENTS
        @testset "Config: TOML and Path Resolution" begin
            mktempdir() do tmp
                cfg_path = joinpath(tmp, "test_config.toml")
                test_dict = Dict(
                    "project" => Dict("name" => "TethysRun", "threads" => 4),
                    "storage" => Dict("store_root" => "data/lakehouse", "verify" => true)
                )
                save_config(cfg_path, test_dict)
                @test isfile(cfg_path)

                loaded = load_config(cfg_path)
                @test loaded["project"]["name"] == "TethysRun"
                @test get_config_value(loaded, "project", "threads", 1) == 4
                @test get_config_value(loaded, "project", "missing_key", 99) == 99
                @test get_config_value(loaded, "nonexistent_section", "k", "def") == "def"

                resolved = resolve_config_path(loaded, "relative/path/grid.zarr")
                @test isabspath(resolved)
                @test endswith(resolved, joinpath("relative", "path", "grid.zarr"))

                @test validate_config(loaded, ["project", "storage"])
                @test_throws ErrorException validate_config(loaded, ["required_missing"])

                parsed_strict = parse_file(cfg_path)
                proj_tbl = require_section(parsed_strict, "project", cfg_path)
                @test load_int(proj_tbl, "threads", cfg_path) == 4
                @test positive(proj_tbl, "threads", cfg_path) == 4.0
                stor_tbl = require_section(parsed_strict, "storage", cfg_path)
                @test load_bool(stor_tbl, "verify", cfg_path) == true
                @test_throws ErrorException load_int(proj_tbl, "missing", cfg_path)
            end
        end
    end

    if :cli in ACTIVE_SEGMENTS
        @testset "CLI: Argument Parsing and Formatting" begin
            args = ["--config=test.toml", "--output-dir=results", "--overwrite", "--grid"]
            opts = parse_cli_args(args; default_config = "default.toml")

            @test opts["config"] == "test.toml"
            @test opts["output_dir"] == "results"
            @test opts["overwrite"] == true
            @test opts["grid"] == true
            @test :grid in opts["actions"]

            opts_val = parse_cli_args(["--threads=8", "--grid"]; allowed_flags = ["threads", "grid"])
            @test opts_val["threads"] == "8"
            @test !(:threads in opts_val["actions"])
            @test :grid in opts_val["actions"]
            @test_throws ArgumentError parse_cli_args(["--unknown"]; allowed_flags = ["grid"])

            buf = IOBuffer()
            print_cli_help(buf, "TethysTest", "Geospatial Execution Engine",
                                Dict("grid" => "Build spatial mesh"))
            summary_str = String(take!(buf))
            @test occursin("TethysTest", summary_str)
            @test occursin("--config=FILE", summary_str)
            @test occursin("--grid", summary_str)
        end
    end

    if :crs in ACTIVE_SEGMENTS
        @testset "CRS: Resolution, Projections, and Vector Rotation" begin
            crs_wgs = resolve_crs("EPSG:4326")
            @test crs_wgs !== nothing
            @test crs_wgs <: CoordRefSystems.CRS

            # UTM zone 20N (EPSG:32620)
            proj_utm = build_projection("EPSG:32620")
            @test is_planar(proj_utm)

            # Halifax coordinates: -63.57° E, 44.65° N
            pt_xy = project_forward(proj_utm, -63.57, 44.65)
            @test pt_xy[1] > 400000.0
            @test pt_xy[2] > 4900000.0

            pt_geo = project_inverse(proj_utm, pt_xy[1], pt_xy[2])
            @test isapprox(pt_geo[1], -63.57; atol = 1e-4)
            @test isapprox(pt_geo[2], 44.65; atol = 1e-4)

            # Conformal Lambert Conic
            proj_lcc = build_projection(:lambert; lon_center = -60.0, lat_center = 45.0,
                                        lat_1 = 43.0, lat_2 = 47.0)
            @test is_planar(proj_lcc)
            lcc_xy = project_forward(proj_lcc, -60.0, 45.0)
            @test isapprox(lcc_xy[1], 0.0; atol = 1.0)
            @test isapprox(lcc_xy[2], 0.0; atol = 1.0)

            # Rotated Frame (Shelf alignment angle)
            rot = RotatedFrame(lon_center = -60.0, lat_center = 45.0, angle_deg = -30.0)
            @test rot.angle_deg == -30.0

            # Vector rotation round-trip
            u_geo, v_geo = 1.5, -0.8
            u_rot, v_rot = rotate_vector(u_geo, v_geo, 45.0)
            u_back, v_back = unrotate_vector(u_rot, v_rot, 45.0)
            @test isapprox(u_back, u_geo; atol = 1e-10)
            @test isapprox(v_back, v_geo; atol = 1e-10)
            @test isapprox(hypot(u_rot, v_rot), hypot(u_geo, v_geo); atol = 1e-10)

            @testset "Declared CRS is mandatory and drives coordinate transforms" begin
                @test_throws ArgumentError build_coordinate_transformer([(1.0, 2.0)])
                tf = build_coordinate_transformer([(500_000.0, 4_900_000.0)]; crs = "EPSG:32620")
                expected = project_inverse(proj_utm, 500_000.0, 4_900_000.0)
                actual = transform_point(tf, (500_000.0, 4_900_000.0))
                @test isapprox(actual[1], expected[1]; atol = 1e-8)
                @test isapprox(actual[2], expected[2]; atol = 1e-8)
                @test_throws ArgumentError build_projection(crs =
                    "PROJCS[\"Unregistered local CRS\",GEOGCS[\"WGS 84\"]]")
            end

            @testset "Regrid transforms target coordinates through declared CRS" begin
                source_x = [500_000.0, 600_000.0]
                source_y = [4_900_000.0, 5_000_000.0]
                source_crs = CoordinateSystem(crs = "EPSG:32620")
                dx = Dimension(name = :x, size = 2, coords = source_x, units = "m")
                dy = Dimension(name = :y, size = 2, coords = source_y, units = "m")
                values = [x + 2y for x in source_x, y in source_y]
                source = TethysDataset(
                    Dict("field" => TethysArray(values, (dx, dy), source_crs)),
                    Dict(:x => TethysArray(source_x, (dx,), source_crs),
                         :y => TethysArray(source_y, (dy,), source_crs)),
                    Dict(:x => dx, :y => dy), source_crs, Dict{String, Any}(), nothing, "utm")

                lon0, lat0 = project_inverse(proj_utm, 550_000.0, 4_950_000.0)
                target_crs = CoordinateSystem(crs = "EPSG:4326")
                dlon = Dimension(name = :lon, size = 1, coords = [lon0], units = "degrees_east")
                dlat = Dimension(name = :lat, size = 1, coords = [lat0], units = "degrees_north")
                target = TethysDataset(
                    Dict{String, TethysArray}(),
                    Dict(:lon => TethysArray([lon0], (dlon,), target_crs),
                         :lat => TethysArray([lat0], (dlat,), target_crs)),
                    Dict(:lon => dlon, :lat => dlat), target_crs,
                    Dict{String, Any}(), nothing, "wgs84_target")
                result = regrid_dataset(source, target)
                @test isapprox(result.variables["field"].data[1, 1],
                               550_000.0 + 2 * 4_950_000.0; atol = 1e-4)
                @test result.variables["field"].dims[1].name == :lon
                @test result.variables["field"].dims[2].name == :lat
            end
        end
    end


@testset "Regrid a 2D field along one axis" begin
    # Regression: _resample_linear built the trailing index tuple with vector
    # addition ([1] + [I...]) instead of concatenation, so every 2D regrid
    # raised a BoundsError on the index tuple.
    lon = [0.0, 1.0, 2.0]
    lat = [0.0, 1.0]
    dlon = Dimension(name = :lon, size = 3, coords = lon, units = "degrees_east")
    dlat = Dimension(name = :lat, size = 2, coords = lat, units = "degrees_north")
    crs = CoordinateSystem(crs = "EPSG:4326")
    values = [Float64(i + 10j) for i in 1:3, j in 1:2]
    ds = TethysDataset(
        Dict("elevation" => TethysArray(values, (dlon, dlat), crs)),
        Dict(:lon => TethysArray(lon, (dlon,), crs),
             :lat => TethysArray(lat, (dlat,), crs)),
        Dict(:lon => dlon, :lat => dlat);
        crs = crs)

    bilinear = regrid_dataset_regular(ds; lon = [0.5, 1.5], lat = [0.5])
    @test bilinear.variables["elevation"].data ≈ [16.5; 17.5;;]

    nearest = regrid_dataset_regular(ds; lon = [0.4, 1.6], lat = [0.6],
                                     method = :nearest)
    @test nearest.variables["elevation"].data ≈ [21.0; 23.0;;]
end
