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

                # Phase 1 & 2 invariant regression tests
                @test to_positive_down([0.0, -10.0, -20.0]) == ([0.0, 10.0, 20.0], true)

                nt_order = (z_field = 1, a_field = 2)
                nt_zarr = joinpath(tmp, "nt_order.zarr")
                write_data(nt_zarr, nt_order; overwrite = true)
                nt_back = read_data(nt_zarr)
                @test keys(nt_back) == (:z_field, :a_field)

                disc = discretize_data(collect(1.0:100.0); N_cat = 5, method = "quantile_regular")
                @test length(disc.idx) == 100
                @test minimum(disc.idx) == 1 && maximum(disc.idx) == 5

                mp_coords = [
                    (0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0),
                    (NaN, NaN),
                    (10.0, 10.0), (12.0, 10.0), (12.0, 12.0), (10.0, 12.0),
                ]
                @test isapprox(Tethys.Partitioning.get_polygon_area(mp_coords), 5.0; atol = 1e-12)
                @test_throws ArgumentError Tethys.Partitioning.get_polygon_area(
                    [(0.0, 0.0), (Inf, 0.0), (1.0, 1.0)]
                )

                # Vertex-only touch vs 1D shared-edge adjacency
                lg_a = Tethys.Partitioning.LibGEOS.Polygon([[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [0.0, 0.0]]])
                lg_diag = Tethys.Partitioning.LibGEOS.Polygon([[[1.0, 1.0], [2.0, 1.0], [2.0, 2.0], [1.0, 2.0], [1.0, 1.0]]])
                lg_adj = Tethys.Partitioning.LibGEOS.Polygon([[[1.0, 0.0], [2.0, 0.0], [2.0, 1.0], [1.0, 1.0], [1.0, 0.0]]])
                @test !Tethys.Partitioning._polygons_share_edge(lg_a, lg_diag)
                @test Tethys.Partitioning._polygons_share_edge(lg_a, lg_adj)

                # Partitioning CVT, HVT (around origin), and AVT target_units
                rng_xs = [cos(t) * r for r in (0.5, 1.5, 2.5, 3.5) for t in range(0, 2pi * 0.95, length = 15)]
                rng_ys = [sin(t) * r for r in (0.5, 1.5, 2.5, 3.5) for t in range(0, 2pi * 0.95, length = 15)]
                res_cvt = assign_spatial_units(rng_xs, rng_ys; area_method = :cvt, target_units = 4)
                @test length(res_cvt.centroids) == 4
                @test all(1 .<= res_cvt.s_idx .<= length(res_cvt.polygons))
                res_avt = assign_spatial_units(rng_xs, rng_ys; area_method = :avt, target_units = 4, min_points = 2)
                @test length(res_avt.centroids) <= 4
                res_hvt = assign_spatial_units(rng_xs, rng_ys; area_method = :hvt, target_units = 4, max_points = 20)
                @test length(res_hvt.centroids) >= 2

                # Phase 3 & 4 invariant regression tests
                @test_throws ArgumentError scaling_factor_bym2([0.0 1.0; 0.0 0.0])
                @test isfinite(scaling_factor_bym2([0.0 1.0; 1.0 0.0]))

                outer_sq = [(0.0, 0.0), (4.0, 0.0), (4.0, 4.0), (0.0, 4.0)]
                hole_sq = [(1.0, 1.0), (3.0, 1.0), (3.0, 3.0), (1.0, 3.0)]
                @test !point_in_polygon(2.0, 2.0, [outer_sq, hole_sq])
                @test point_in_polygon(0.5, 0.5, [outer_sq, hole_sq])

                antimeridian_ring = (
                    name = "am", code = "AM",
                    lons = [175.0, -175.0, -175.0, 175.0, 175.0],
                    lats = [-5.0, -5.0, 5.0, 5.0, -5.0]
                )
                @test is_point_on_land(178.0, 0.0; coastline = [antimeridian_ring])
                @test is_point_on_land(-178.0, 0.0; coastline = [antimeridian_ring])
                @test !is_point_on_land(160.0, 0.0; coastline = [antimeridian_ring])

                tpl_dir = joinpath(tmp, "tpl_check.zarr")
                d_x = Dimension(name = :x, size = 3, coords = [1.0, 2.0, 3.0])
                create_zarr_template(tpl_dir; dims = Dict(:x => d_x), variables = [("v64", (3,), ["x"], nothing, Float64)])
                @test eltype(load_dataset(tpl_dir)["v64"].data) == Float64
                @test_throws ErrorException create_zarr_template(
                    tpl_dir; dims = Dict(:x => d_x), variables = [("v64", (3,), ["x"], nothing, Float64)]
                )

                nc_int_st = open_tethys_storage(joinpath(tmp, "nc_int"); backend = :ncdatasets)
                write_storage_variable!(nc_int_st, "counts", Int32[1, 2, 3])
                @test eltype(read_data(nc_int_st)["counts"].data) == Int32
                close_tethys_storage(nc_int_st)

                # todo.md completion tests
                lg_mp = Tethys.Partitioning.LibGEOS.MultiPolygon([
                    [[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [0.0, 0.0]]],
                    [[[5.0, 5.0], [7.0, 5.0], [7.0, 7.0], [5.0, 7.0], [5.0, 5.0]]],
                ])
                mp_c = Tethys.Partitioning.get_coords_from_geom(lg_mp)
                @test any(c -> isnan(c[1]) && isnan(c[2]), mp_c)
                @test isapprox(Tethys.Partitioning.get_polygon_area(mp_c), 5.0; atol = 1e-12)

                @test_throws ErrorException open_tethys_storage(
                    joinpath(tmp, "missing_zarr_store"); backend = :zarr, create = false
                )
                @test !backend_capabilities(ArrowBackend()).lazy

                d_nc = Dimension(name = :i, size = 4, coords = nothing)
                ds_nc = TethysDataset(
                    Dict("x" => TethysArray(collect(1.0:4.0), (d_nc,), CoordinateSystem(), Dict{String, Any}())),
                    Dict(:i => TethysArray(collect(1.0:4.0), (Dimension(name = :i, size = 4, coords = collect(1.0:4.0)),), CoordinateSystem(), Dict{String, Any}())),
                    Dict(:i => d_nc),
                    CoordinateSystem(),
                    Dict{String, Any}(),
                    nothing,
                    "no_coords"
                )
                ds_sliced_nc = slice_dataset(ds_nc; i = (2.0, 3.0))
                @test ds_sliced_nc["x"].dims[1].size == 2

                b_land = [10.0 10.0 10.0; 10.0 -5.0 10.0; 10.0 10.0 10.0]
                @test smooth_bathymetry(b_land; preserve_land = true)[1, 1] == 10.0
                @test smooth_bathymetry(b_land; preserve_land = false)[1, 1] == 0.0

                W_disc = [0.0 1.0 0.0 0.0; 1.0 0.0 0.0 0.0; 0.0 0.0 0.0 1.0; 0.0 0.0 1.0 0.0]
                @test isfinite(scaling_factor_bym2(W_disc))

                for m in (:kvt, :qvt, :bvt)
                    res_m = assign_spatial_units(rng_xs, rng_ys; area_method = m, target_units = 4)
                    @test length(res_m.centroids) >= 2
                end

                df_st = DataFrame(
                    x = rng_xs,
                    y = rng_ys,
                    time = collect(1.0:length(rng_xs))
                )
                st_res = assign_spatiotemporal_units(
                    df_st;
                    space_x = :x,
                    space_y = :y,
                    time_var = :time,
                    area_method = :cvt,
                    target_units = 4,
                    time_method = "quantile_regular",
                    t_N = 4,
                    quantile_bounds = (0.1, 0.9)
                )
                @test st_res.S == 4 && st_res.T == 4
            end
        end
    end

