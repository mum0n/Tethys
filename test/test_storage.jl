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

