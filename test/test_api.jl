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

