# ==============================================================================
#  Tethys Test Suite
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
            proj_lcc = build_projection(:lambert; lon_0 = -60.0, lat_0 = 45.0,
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

    if :storage in ACTIVE_SEGMENTS
        @testset "Storage: Zarr, Parquet, and TethysStorage Lakehouse" begin
            mktempdir() do tmp
                # Zarr round-trip
                zarr_path = joinpath(tmp, "test_dataset.zarr")
                d_x = Dimension(name = :lon, size = 5, coords = collect(1.0:5.0))
                d_y = Dimension(name = :lat, size = 4, coords = collect(10.0:13.0))
                arr = rand(5, 4)
                ga = TethysArray(arr; dims = [d_x, d_y])
                ds = TethysDataset(
                    Dict("var1" => ga),
                    Dict(:lon => TethysArray(collect(1.0:5.0); dims = [d_x]),
                         :lat => TethysArray(collect(10.0:13.0); dims = [d_y])),
                    Dict(:lon => d_x, :lat => d_y)
                )

                save_dataset(zarr_path, ds; backend = :zarr, overwrite = true)
                @test isdir(zarr_path)

                loaded_ds = load_dataset(zarr_path; backend = :zarr)
                @test haskey(loaded_ds, "var1")
                @test size(loaded_ds["var1"]) == (5, 4)
                @test isapprox(loaded_ds["var1"][:, :], arr; atol = 1e-8)

                wkt_utm = "PROJCS[\"WGS 84 / UTM zone 20N\",GEOGCS[\"WGS 84\",DATUM[\"WGS_1984\",SPHEROID[\"WGS 84\",6378137,298.257223563]],PRIMEM[\"Greenwich\",0],UNIT[\"degree\",0.0174532925199433]],PROJECTION[\"Transverse_Mercator\"],PARAMETER[\"latitude_of_origin\",0],PARAMETER[\"central_meridian\",-63],PARAMETER[\"scale_factor\",0.9996],PARAMETER[\"false_easting\",500000],PARAMETER[\"false_northing\",0],UNIT[\"metre\",1],AUTHORITY[\"EPSG\",\"32620\"]]"
                declared_crs = CoordinateSystem(crs = "EPSG:32620", wkt = wkt_utm)
                crs_ds = TethysDataset(ds.variables, ds.coords, ds.dims, declared_crs,
                                    ds.attrs, nothing, "crs_roundtrip")

                crs_zarr_path = joinpath(tmp, "crs_dataset.zarr")
                save_dataset(crs_zarr_path, crs_ds; backend = :zarr, overwrite = true)
                loaded_crs_zarr = load_dataset(crs_zarr_path; backend = :zarr)
                @test loaded_crs_zarr.crs.crs == declared_crs.crs
                @test loaded_crs_zarr.crs.wkt == declared_crs.wkt
                @test is_planar(projection_from_crs(loaded_crs_zarr.crs))

                crs_netcdf_path = joinpath(tmp, "crs_dataset.nc")
                save_dataset(crs_netcdf_path, crs_ds; backend = :ncdatasets, overwrite = true)
                loaded_crs_netcdf = load_dataset(crs_netcdf_path; backend = :ncdatasets)
                @test loaded_crs_netcdf.crs.crs == declared_crs.crs
                @test loaded_crs_netcdf.crs.wkt == declared_crs.wkt
                @test is_planar(projection_from_crs(loaded_crs_netcdf.crs))

                # TethysStorage abstraction
                gs_path = joinpath(tmp, "archive.zarr")
                gs = open_tethys_storage(gs_path; backend = :zarr, create = true)
                create_storage_group(gs, "simulation_01")
                @test has_storage_group(gs, "simulation_01")
                write_storage_variable!(gs, "simulation_01", "pressure", [101.3, 101.5, 102.0])
                read_back = read_storage_variable(gs, "simulation_01", "pressure")
                @test read_back == [101.3, 101.5, 102.0]
                close_tethys_storage(gs)

                # Tabular simulation indicators are non-spatial Parquet, while
                # geometry-bearing tables continue through GeoParquet.
                parquet_path = joinpath(tmp, "simulation_tables")
                parquet = open_tethys_storage(
                    joinpath(parquet_path, "_collection.parquet");
                    backend = :geoparquet,
                    create = true
                )
                metrics = DataFrame(time = [1.0, 2.0], abundance = [12, 15])
                write_storage_variable!(parquet, "annual_production", metrics)
                loaded_metrics = read_storage_variable(parquet, "annual_production")
                @test isequal(loaded_metrics, metrics)
                @test isfile(joinpath(parquet_path, "annual_production.parquet"))
                close_tethys_storage(parquet)

                # TethysDataCatalog TOML serialization round-trip
                cat_file = joinpath(tmp, "catalog.toml")
                cat = TethysDataCatalog(cat_file)
                entry = DatasetEntry(
                    key = :synthetic_elevation,
                    name = "Synthetic Elevation",
                    format = :zarr,
                    location = zarr_path,
                    variables = ["var1"],
                    tier = :raw,
                    producer = "TethysTests"
                )
                pub_uuid = publish_dataset!(cat, entry; save_now = true)
                @test isfile(cat_file)

                loaded_cat = TethysDataCatalog(cat_file)
                @test haskey(loaded_cat.key_index, :synthetic_elevation)
                fetched = fetch_catalog_dataset(loaded_cat, :synthetic_elevation)
                @test fetched.uuid == pub_uuid
                @test fetched.name == "Synthetic Elevation"
                @test fetched.producer == "TethysTests"
                @test fetched.access_count == 1
                @test dataset_location(fetched) == normpath(fetched.location)

                # ArrowBackend TethysDataset round-trip
                arrow_ds_path = joinpath(tmp, "points.arrow")
                d_pts = Dimension(name = :points, size = 3)
                pts_crs = CoordinateSystem(crs = "EPSG:4326")
                pts_ds = TethysDataset(
                    Dict(
                        "lon" => TethysArray([-64.0, -63.5, -63.0], (d_pts,), pts_crs),
                        "lat" => TethysArray([43.0, 43.5, 44.0], (d_pts,), pts_crs),
                        "temp" => TethysArray([4.1, 4.5, 5.2], (d_pts,), pts_crs)
                    ),
                    Dict{Symbol, TethysArray}(),
                    Dict(:points => d_pts),
                    pts_crs,
                    Dict{String, Any}("source" => "survey"),
                    nothing,
                    "memory"
                )
                save_dataset(arrow_ds_path, pts_ds; overwrite = true)
                loaded_arrow_ds = load_dataset(arrow_ds_path)
                @test loaded_arrow_ds.crs.crs == "EPSG:4326"
                @test haskey(loaded_arrow_ds.coords, :lon)
                @test isapprox(loaded_arrow_ds["temp"][:], [4.1, 4.5, 5.2])

                # Nested-list serialization: Hierarchical Zarr & Arrow IPC
                nested_obj = Dict{String, Any}(
                    "title" => "Scotian Shelf",
                    "version" => 2,
                    "mode" => :hindcast,
                    "missing_opt" => nothing,
                    "nan_val" => NaN,
                    "date" => Date(2025, 6, 15),
                    "tags" => ["benthic", "shelf"],
                    "grid" => [1.0 2.0; 3.0 4.0],
                    "neighbors" => [[2, 3], [1], Int[]],
                    "meta" => (author = "Tethys", scale = 0.5),
                    "table" => DataFrame(id = [1, 2], vals = [10.0, 20.0])
                )

                zarr_nested = joinpath(tmp, "nested.zarr")
                write_data(zarr_nested, nested_obj; overwrite = true)
                z_back = read_data(zarr_nested)
                @test z_back["title"] == "Scotian Shelf"
                @test z_back["version"] == 2
                @test z_back["mode"] == :hindcast
                @test z_back["missing_opt"] === nothing
                @test isnan(z_back["nan_val"])
                @test z_back["date"] == Date(2025, 6, 15)
                @test z_back["tags"] == ["benthic", "shelf"]
                @test z_back["grid"] == [1.0 2.0; 3.0 4.0]
                @test z_back["neighbors"] == [[2, 3], [1], Int[]]
                @test z_back["meta"].author == "Tethys"
                @test z_back["meta"].scale == 0.5
                @test isequal(z_back["table"], DataFrame(id = [1, 2], vals = [10.0, 20.0]))

                arrow_nested = joinpath(tmp, "nested.arrow")
                write_data(arrow_nested, nested_obj; overwrite = true)
                a_back = read_data(arrow_nested)
                @test a_back["title"] == "Scotian Shelf"
                @test a_back["version"] == 2
                @test a_back["mode"] == :hindcast
                @test a_back["missing_opt"] === nothing
                @test isnan(a_back["nan_val"])
                @test a_back["tags"] == ["benthic", "shelf"]
                @test a_back["grid"] == [1.0 2.0; 3.0 4.0]
                @test a_back["neighbors"] == [[2, 3], [1], Int[]]
                @test a_back["meta"].author == "Tethys"
                @test a_back["meta"].scale == 0.5

                # Arrow IPC native ragged DataFrame round-trip (and optimal backend selection)
                ragged_df = DataFrame(
                    unit_id = [1, 2],
                    tracks = [[1.0, 2.5, 3.0], [4.5]],
                    coords = [[(x = 1.0, y = 2.0), (x = 1.5, y = 2.5)], [(x = 3.0, y = 4.0)]]
                )
                arrow_tbl_path = joinpath(tmp, "ragged_table")
                written_tbl = write_data(arrow_tbl_path, ragged_df; overwrite = true)
                @test endswith(written_tbl, ".arrow")
                ragged_back = read_data(arrow_tbl_path)
                @test ragged_back.tracks == ragged_df.tracks
                @test ragged_back.coords == ragged_df.coords

                auto_dict_path = joinpath(tmp, "auto_nested")
                written_dict = write_data(auto_dict_path, nested_obj; overwrite = true)
                @test endswith(written_dict, ".zarr")
                @test read_data(auto_dict_path)["title"] == "Scotian Shelf"

                # Bare N-D array round-trip via write_data / read_data
                bare_mat = [1.0 2.0 3.0; 4.0 5.0 6.0]
                bare_zarr = joinpath(tmp, "bare_arr")
                @test endswith(write_data(bare_zarr, bare_mat; overwrite = true), ".zarr")
                @test read_data(bare_zarr) == bare_mat
                bare_arrow = joinpath(tmp, "bare_arr.arrow")
                write_data(bare_arrow, bare_mat; overwrite = true)
                @test read_data(bare_arrow) == bare_mat
            end
        end
    end

    if :api in ACTIVE_SEGMENTS
        @testset "API: Dataset Slicing, Sampling, and Operations" begin
            lons = collect(range(-70.0, -60.0, length = 11))
            lats = collect(range(40.0, 50.0, length = 11))
            d_lon = Dimension(name = :lon, size = 11, coords = lons)
            d_lat = Dimension(name = :lat, size = 11, coords = lats)
            field = [Float64(i + 2 * j) for i in 1:11, j in 1:11]
            ga = TethysArray(field; dims = [d_lon, d_lat])

            ds = TethysDataset(
                Dict("elevation" => ga),
                Dict(:lon => TethysArray(lons; dims = [d_lon]),
                     :lat => TethysArray(lats; dims = [d_lat])),
                Dict(:lon => d_lon, :lat => d_lat)
            )

            # Only the canonical slice and sample APIs are exported.
            @test !isdefined(Tethys, :subset_dataset)
            @test !isdefined(Tethys, :subset_dataset_spatial)
            @test !isdefined(Tethys, :subset_dataset_temporal)
            @test !isdefined(Tethys, :sample_value)
            @test isdefined(Tethys, :slice_dataset_indices)
            @test isdefined(Tethys, :build_boundary_velocity_interpolators)
            @test isdefined(Tethys, :extract_grid_coordinates)
            @test !isdefined(Tethys, :slice_bathymetry)
            @test !isdefined(Tethys, :slice_wind)
            @test isdefined(Tethys, :publish_dataset!)
            @test isdefined(Tethys, :fetch_catalog_dataset)
            @test isdefined(Tethys, :dataset_location)
            @test !isdefined(Tethys, :build_boundary_velocity_interpolators_geodata)
            @test !isdefined(Tethys, :slice_bathymetry_geodata)
            @test !isdefined(Tethys, :slice_wind_geodata)
            @test !isdefined(Tethys, :extract_grid_coordinates_geodata)
            @test !isdefined(Tethys, :geopublish!)
            @test !isdefined(Tethys, :geofetch)
            @test !isdefined(Tethys, :DatasetCatalog)

            # Spatial slicing
            sliced = slice_dataset(ds; lon = (-68.0, -62.0), lat = (42.0, 48.0))
            @test haskey(sliced, "elevation")
            @test size(sliced["elevation"], 1) < 11
            @test size(sliced["elevation"], 2) < 11
            selected = slice_dataset_indices(ds, :lon, [2, 1])
            @test selected.coords[:lon].data == lons[[2, 1]]

            # Point query / sample
            vals = sample_dataset(ds, ["elevation"]; lon = -65.0, lat = 45.0)
            @test haskey(vals, "elevation")
            @test vals["elevation"] isa Real

            # Regrid utils: extract_grid_coordinates and slice_dataset
            d_z = Dimension(name = :depth, size = 1, coords = [0.0])
            ds_3d = TethysDataset(
                Dict("elevation" => ga),
                Dict(:lon => TethysArray(lons; dims = [d_lon]),
                     :lat => TethysArray(lats; dims = [d_lat]),
                     :depth => TethysArray([0.0]; dims = [d_z])),
                Dict(:lon => d_lon, :lat => d_lat, :depth => d_z)
            )
            grid_coords = extract_grid_coordinates(ds_3d)
            @test length(grid_coords.lons) == 11
            @test length(grid_coords.lats) == 11
            @test grid_coords.depths == [0.0]

            bathy_sub = slice_dataset(ds; lon = (-68.0, -62.0), lat = (42.0, 48.0))
            @test haskey(bathy_sub, "elevation")
            @test size(bathy_sub["elevation"], 1) < 11

            # merge_datasets preserves non-colliding names and renames collisions
            ds_other = TethysDataset(
                Dict("elevation" => ga, "salinity" => ga),
                ds.coords, ds.dims
            )
            merged = merge_datasets([ds, ds_other])
            @test haskey(merged, "elevation")
            @test haskey(merged, "elevation_ds2")
            @test haskey(merged, "salinity")
            @test !haskey(merged, "salinity_ds2")

            # regrid_2d_field respects declared dim_permutation even on square (lat, lon) grids
            sq_lons = [-65.0, -64.0, -63.0]
            sq_lats = [42.0, 43.0, 44.0]
            d_sq_lon = Dimension(name = :lon, size = 3, coords = sq_lons)
            d_sq_lat = Dimension(name = :lat, size = 3, coords = sq_lats)
            # Stored as (lat, lon) = i_lat + 10 * i_lon
            sq_data = [Float64(j + 10 * i) for j in 1:3, i in 1:3]
            sq_ds = TethysDataset(
                Dict("temp" => TethysArray(sq_data; dims = [d_sq_lat, d_sq_lon])),
                Dict(:lon => TethysArray(sq_lons; dims = [d_sq_lon]),
                     :lat => TethysArray(sq_lats; dims = [d_sq_lat])),
                Dict(:lon => d_sq_lon, :lat => d_sq_lat)
            )
            regridded_sq = regrid_2d_field(sq_ds, "temp", [-65.0, -63.0], [42.0, 44.0])
            @test isapprox(regridded_sq[1, 1], 11.0; atol = 1e-8)
            @test isapprox(regridded_sq[2, 1], 31.0; atol = 1e-8)
            @test isapprox(regridded_sq[1, 2], 13.0; atol = 1e-8)

            # Call-time biodata directory helpers
            @test endswith(raw_data_dir(), "raw")
            @test endswith(ingested_data_dir(), "ingested")
            @test endswith(discretized_data_dir(), "discretized")

            # Provider acquisition is part of the canonical loader API.
            @test !isdefined(Tethys, :geoget)
            received = Ref{Any}(nothing)
            register_source_provider!(:test_provider, (uri; cache_dir = nothing, bounds = nothing,
                force = false, backend = nothing, marker = nothing) -> begin
                received[] = (uri, cache_dir, bounds, force, backend, marker)
                ds
            end)
            try
                loaded = load_dataset("test_provider://fixture"; cache_dir = "cache",
                    bounds = ((-70.0, -60.0), (40.0, 50.0)), marker = 7)
                @test loaded === ds
                @test received[] == ("test_provider://fixture", "cache",
                    ((-70.0, -60.0), (40.0, 50.0)), false, nothing, 7)
            finally
                unregister_source_provider!(:test_provider)
            end
        end
    end

    if :partitioning in ACTIVE_SEGMENTS
        @testset "Partitioning: HexMesh and Spatial Graphs" begin
            # Hexagonal mesh generation
            bbox = (-65.0, -60.0, 42.0, 45.0)
            mesh = build_hex_mesh(bbox; cell_size_km = 50.0)

            @test haskey(mesh, :centroids_lonlat)
            @test haskey(mesh, :polygons_lonlat)
            @test length(mesh.centroids_lonlat) > 0
            @test length(mesh.centroids_lonlat) == length(mesh.polygons_lonlat)

            # Coordinate projection helpers
            pt_xy = lonlat_to_xy_km(-64.0, 43.5; crs = "EPSG:32620")
            @test pt_xy[1] > 400.0
            @test pt_xy[2] > 4800.0
            pt_lonlat = xy_km_to_lonlat(pt_xy[1], pt_xy[2]; crs = "EPSG:32620")
            @test isapprox(pt_lonlat[1], -64.0; atol = 1e-4)
            @test isapprox(pt_lonlat[2], 43.5; atol = 1e-4)
            @test_throws ArgumentError lonlat_to_xy_km(-64.0, 43.5; crs = "INVALID:999999")

            # Spatial weights matrix (k-nearest neighbors)
            W = spatial_weights_matrix(mesh.centroids_lonlat; method = :knn, k = 4)
            @test size(W, 1) == length(mesh.centroids_lonlat)
            @test size(W, 2) == length(mesh.centroids_lonlat)
            @test issparse(W)

            # TethysArray <: AbstractArray and TethysDataset key/iteration consistency
            d_x = Dimension(name = :x, size = 3, coords = [1.0, 2.0, 3.0])
            ta = TethysArray([1.0, 2.0, 3.0]; dims = [d_x])
            @test ta isa AbstractArray{Float64, 1}
            @test isapprox(mean(ta), 2.0; atol = 1e-12)
            tds = TethysDataset(; variables = Dict("v" => ta), coords = Dict(:x => ta), dims = Dict(:x => d_x))
            @test haskey(tds, "v")
            @test haskey(tds, "x")
            @test haskey(tds, :x)
            @test all(k -> haskey(tds, k) && tds[k] === ta, keys(tds))
            @test length(collect(tds)) == 2

            # Explicit DomainError instead of silent clamp
            @test_throws DomainError discretize_data([1.0, 2.0, 3.0]; method = "provided", brks = [1.5, 2.5])
            @test_throws DomainError Tethys.Operations._sample_rectilinear([1.0 2.0; 3.0 4.0], [0.0, 1.0], [0.0, 1.0], 2.0, 0.5, :bilinear)
            @test_throws ArgumentError Tethys.CRS._bilinear_axis_brackets([2.0, 1.0], [1.5 1.5], trues(1, 2))

            # Landmask, bathymetry smoothing, and run_state helpers
            poly_x = [0.0, 2.0, 2.0, 0.0, 0.0]
            poly_y = [0.0, 0.0, 2.0, 2.0, 0.0]
            @test point_in_polygon(1.0, 1.0, poly_x, poly_y)
            @test !point_in_polygon(3.0, 1.0, poly_x, poly_y)
            dlon, dlat = buffer_distance_to_degrees(111.32, 0.0)
            @test dlon ≈ 1.0 atol = 1e-2
            @test dlat ≈ 1.0 atol = 1e-2

            bathy_mat = [-50.0 -60.0 -70.0; -60.0 -80.0 -60.0; -70.0 -60.0 -50.0]
            smoothed = smooth_bathymetry(bathy_mat; passes = 1, alpha = 0.5)
            @test size(smoothed) == size(bathy_mat)
            itp = get_bathymetry_interpolator(bathy_mat, [0.0, 1.0, 2.0], [0.0, 1.0, 2.0])
            @test itp(1.0, 1.0) ≈ -80.0 atol = 1e-12
            @test is_point_on_land(1.0, 1.0; coastline = [(lons = poly_x, lats = poly_y)])
            @test !is_point_on_land(3.0, 1.0; coastline = [(lons = poly_x, lats = poly_y)])
            @test data_source(:bathymetry).key == :bathymetry
            @test !isempty(available_data())

            mktempdir() do tmp
                # GeoParquetBackend point round-trip via save_dataset / load_dataset
                gp_path = joinpath(tmp, "pts.parquet")
                d_pts = Dimension(name = :points, size = 2)
                gp_ds = TethysDataset(;
                    variables = Dict(
                        "lon" => TethysArray([-64.0, -63.0]; dims = [d_pts]),
                        "lat" => TethysArray([43.0, 44.0]; dims = [d_pts]),
                        "temp" => TethysArray([4.5, 5.2]; dims = [d_pts])
                    ),
                    dims = Dict(:points => d_pts),
                    crs = CoordinateSystem(crs = "EPSG:4326")
                )
                save_dataset(gp_path, gp_ds; backend = :geoparquet, overwrite = true)
                gp_back = load_dataset(gp_path; backend = :geoparquet)
                @test gp_back["temp"].data == [4.5, 5.2]

                # load_bathymetry_grid on local Zarr bathymetry dataset
                bathy_zarr = joinpath(tmp, "bathy.zarr")
                d_blon = Dimension(name = :lon, size = 3, coords = [-65.0, -64.0, -63.0])
                d_blat = Dimension(name = :lat, size = 3, coords = [42.0, 43.0, 44.0])
                bathy_ds = TethysDataset(;
                    variables = Dict("elevation" => TethysArray(bathy_mat; dims = [d_blon, d_blat])),
                    coords = Dict(
                        :lon => TethysArray([-65.0, -64.0, -63.0]; dims = [d_blon]),
                        :lat => TethysArray([42.0, 43.0, 44.0]; dims = [d_blat])
                    ),
                    dims = Dict(:lon => d_blon, :lat => d_blat),
                    crs = CoordinateSystem(crs = "EPSG:4326")
                )
                save_dataset(bathy_zarr, bathy_ds; backend = :zarr, overwrite = true)
                bathy_grid = load_bathymetry_grid(;
                    lon_range = (-65.0, -63.0),
                    lat_range = (42.0, 44.0),
                    source = bathy_zarr
                )
                @test size(bathy_grid.elevation) == (3, 3)

                # TethysStorage with :arrow backend
                as_path = joinpath(tmp, "arrow_store")
                as = open_tethys_storage(as_path; backend = :arrow, create = true)
                @test !isdir(as.uri)
                create_storage_group(as, "grp1")
                @test has_storage_group(as, "grp1")
                write_storage_variable!(as, "grp1", "tbl", DataFrame(a = [1, 2], b = [3.0, 4.0]))
                write_storage_variable!(as, "grp1", "mat", [1.0 2.0; 3.0 4.0])
                @test list_storage_variables(as; group = "grp1") == ["mat", "tbl"]
                @test read_storage_variable(as, "grp1", "tbl").a == [1, 2]
                @test read_storage_variable(as, "grp1", "mat") == [1.0 2.0; 3.0 4.0]
                write_data(as, tds)
                tds_as_root = read_data(as)
                @test tds_as_root["v"].data == tds["v"].data
                close_tethys_storage(as)

                # write_data / read_data parity across :zarr and :arrow
                parity_payload = Dict{String, Any}(
                    "sym_mat" => [:a :b; :c :a],
                    "str_mat" => ["x" "y"; "z" "w"],
                    "empty_f" => Float64[]
                )
                for (ext, be) in ((".zarr", :zarr), (".arrow", :arrow))
                    p_nest = joinpath(tmp, "parity" * ext)
                    write_data(p_nest, parity_payload; backend = be, overwrite = true)
                    loaded_nest = read_data(p_nest; backend = be)
                    @test loaded_nest["sym_mat"] == parity_payload["sym_mat"]
                    @test loaded_nest["str_mat"] == parity_payload["str_mat"]
                    @test isempty(loaded_nest["empty_f"])
                end

                # TethysDataset round-trip through write_data / read_data
                ds_nested_zarr = joinpath(tmp, "ds_nested.zarr")
                write_data(ds_nested_zarr, tds; overwrite = true)
                tds_back_zarr = read_data(ds_nested_zarr)
                @test tds_back_zarr isa TethysDataset
                @test tds_back_zarr["v"].data == tds["v"].data

                ds_nested_arrow = joinpath(tmp, "ds_nested.arrow")
                write_data(ds_nested_arrow, tds; overwrite = true)
                tds_back_arrow = read_data(ds_nested_arrow)
                @test tds_back_arrow isa TethysDataset
                @test tds_back_arrow["v"].data == tds["v"].data

                # purge_run_state removes declared stale result paths
                stale_file = joinpath(tmp, "stale.txt")
                write(stale_file, "old")
                purge_run_state(tmp; results = ["stale.txt"], confirmed = true, io = devnull)
                @test !isfile(stale_file)

                # TethysStorage NetCDF backend and full TethysDataset round-trip
                tds_meta = TethysDataset(
                    tds.variables, tds.coords, tds.dims,
                    CoordinateSystem(crs = "EPSG:4326"),
                    Dict{String, Any}("title" => "roundtrip_test"),
                    nothing, "tds_meta"
                )
                nc_st = open_tethys_storage(joinpath(tmp, "nc_store"); backend = :ncdatasets)
                @test backend_capabilities(nc_st).write
                write_storage_variable!(nc_st, "ds_grp", tds_meta)
                @test has_storage_group(nc_st, "ds_grp")
                @test read_storage_variable(nc_st, "ds_grp", "v") == tds_meta["v"].data
                tds_nc = read_data(nc_st, "ds_grp")
                @test tds_nc["v"].data == tds_meta["v"].data
                @test tds_nc.attrs["title"] == "roundtrip_test"
                @test_throws ErrorException write_storage_variable!(
                    nc_st, "bad_tbl", DataFrame(a = [1, 2])
                )
                close_tethys_storage(nc_st)

                # TethysStorage Zarr full TethysDataset + nested round-trip (group + root handle refresh)
                z_st = open_tethys_storage(joinpath(tmp, "z_ds_store"); backend = :zarr)
                write_data(z_st, "ds_grp", tds_meta)
                tds_z = read_data(z_st, "ds_grp")
                @test tds_z["v"].data == tds_meta["v"].data
                @test tds_z.attrs["title"] == "roundtrip_test"
                write_data(z_st, "nested_grp", Dict("alpha" => 1.5, "sym" => :ok))
                @test read_data(z_st, "nested_grp")["sym"] == :ok
                write_data(z_st, tds_meta)
                tds_z_root = read_data(z_st)
                @test tds_z_root["v"].data == tds_meta["v"].data
                @test tds_z_root.attrs["title"] == "roundtrip_test"
                @test "v" in list_storage_variables(z_st)
                close_tethys_storage(z_st)

                # TethysStorage NCZarr backend round-trip
                ncz_st = open_tethys_storage(joinpath(tmp, "ncz_store"); backend = :nczarr)
                write_storage_variable!(ncz_st, "ds_grp", tds_meta)
                tds_ncz = read_data(ncz_st, "ds_grp")
                @test tds_ncz["v"].data == tds_meta["v"].data
                close_tethys_storage(ncz_st)

                # Consolidated geometry predicates
                sq1 = [(0.0, 0.0), (2.0, 0.0), (2.0, 2.0), (0.0, 2.0)]
                sq2 = [(1.0, 1.0), (3.0, 1.0), (3.0, 3.0), (1.0, 3.0)]
                sq3 = [(5.0, 5.0), (6.0, 5.0), (6.0, 6.0), (5.0, 6.0)]
                @test point_in_polygon(1.0, 1.0, sq1)
                @test !point_in_polygon(4.0, 4.0, [sq1, sq3])
                @test polygons_intersect(sq1, sq2)
                @test !polygons_intersect(sq1, sq3)

                # TethysShapefileExt activation
                @test_throws ErrorException Tethys.Partitioning.load_shapefile_to_libgeos("missing.shp")
                @eval using Shapefile
                @test Base.get_extension(Tethys, :TethysShapefileExt) !== nothing
            end
        end
    end

end
