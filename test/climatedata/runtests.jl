using Test
using DataFrames
using Tethys
using Tethys: TethysClimateData

@testset "TethysClimateData" begin

    @testset "Storage configuration" begin
        root = store_root()
        @test isabspath(root)
        @test endswith(normpath(root), joinpath("lakehouse", "Tethys"))
        @test store_path("etopo") == joinpath(root, "etopo")
        @test haskey(storage_config(), "store_root")
        @test storage_file_path() == normpath(joinpath(
            Base.pkgdir(TethysClimateData), "default_storage.toml")) ||
              isfile(storage_file_path())
    end

    @testset "Source registry" begin
        @test data_source(:bathymetry).key == :bathymetry
        @test !isempty(available_data())
        @test :bathymetry in keys(DATA_SOURCES)
        io = IOBuffer()
        describe_data_sources(io)
        @test occursin("bathymetry", lowercase(String(take!(io))))
        @test_throws ErrorException data_source(:not_a_source)
    end

    @testset "Catalog round trip" begin
        mktempdir() do tmp
            cat_file = joinpath(tmp, "catalog.toml")
            cat = TethysDataCatalog(cat_file)
            entry = DatasetEntry(
                key = :synthetic_elevation,
                name = "Synthetic Elevation",
                format = :zarr,
                location = joinpath(tmp, "synthetic.zarr"),
                variables = ["var1"],
                tier = :raw,
                producer = "TethysClimateDataTests",
            )
            pub_uuid = publish_dataset!(cat, entry; save_now = true)
            @test isfile(cat_file)

            loaded = TethysDataCatalog(cat_file)
            @test haskey(loaded.key_index, :synthetic_elevation)
            fetched = fetch_catalog_dataset(loaded, :synthetic_elevation)
            @test fetched.uuid == pub_uuid
            @test fetched.name == "Synthetic Elevation"
            @test fetched.producer == "TethysClimateDataTests"
            @test dataset_location(fetched) == normpath(fetched.location)
        end
    end

    @testset "Cache tier and grid coverage invariants" begin
        root = store_root()
        bathy = TethysClimateData.DATA_SOURCES[:bathymetry]
        @test TethysClimateData.Manifest._tier_matches_cache(
            joinpath(root, "discretized", "x.zarr"), bathy)
        @test !TethysClimateData.Manifest._tier_matches_cache(
            joinpath(root, "raw", "x.zarr"), bathy)
        # A tier-free template (outside the store) matches any declared tier.
        @test TethysClimateData.Manifest._tier_matches_cache(
            joinpath(tempdir(), "standalone.zarr"), bathy)
        # The derived grid must reach the requested upper bound even when the
        # step does not divide the span, or the last partial cell is dropped.
        lon, lat = TethysClimateData._benthic_grid(
            (-66.0, -64.0), (43.0, 45.0), nothing, nothing, 0.3)
        @test lon[end] >= -64.0
        @test lat[end] >= 45.0
    end

    @testset "Lakehouse checksum is order-independent" begin
        mktempdir() do t1
            mkpath(joinpath(t1, "b"))
            write(joinpath(t1, "a.txt"), "alpha")
            write(joinpath(t1, "b", "c.txt"), "beta")
            mktempdir() do t2
                mkpath(joinpath(t2, "b"))
                write(joinpath(t2, "b", "c.txt"), "beta")
                write(joinpath(t2, "a.txt"), "alpha")
                @test compute_lakehouse_checksum(t1) == compute_lakehouse_checksum(t2)
            end
        end
    end

    @testset "Regional cube axes and provenance" begin
        mktempdir() do tmp
            out_path = joinpath(tmp, "cube.zarr")
            cfg_path = joinpath(tmp, "cube.toml")
            write(cfg_path, """
            region_name = "cube_test"
            lon_min = -66.0
            lon_max = -64.0
            lat_min = 43.0
            lat_max = 45.0
            resolution_deg = 0.5
            depth_levels = [0.0, 10.0, 50.0]
            time_mode = "climatology"
            climatology_months = [1, 2]
            variables = []
            output_path = "$(replace(out_path, '\\' => '/'))"
            """)
            cfg = load_cube_config(cfg_path)
            out = assimilate_regional_cube(cfg; verbose = false)
            @test normpath(out) == normpath(out_path)
            for var in ("lon", "lat", "depth", "month", "_provenance")
                @test isdir(joinpath(out_path, var))
            end
        end
    end

    @testset "Bathymetry grid access" begin
        mktempdir() do tmp
            # Deliberately asymmetric: on a square grid a transposed read of a
            # symmetric matrix is invisible, so this one must fail if (lon, lat)
            # and (lat, lon) are ever swapped.
            bathy_mat = [-50.0 -61.0 -72.0; -59.0 -80.0 -63.0; -68.0 -57.0 -52.0]
            path = joinpath(tmp, "bathy.zarr")
            d_lon = Dimension(name = :lon, size = 3, coords = [-65.0, -64.0, -63.0])
            d_lat = Dimension(name = :lat, size = 3, coords = [42.0, 43.0, 44.0])
            ds = TethysDataset(;
                variables = Dict(
                    "elevation" => TethysArray(bathy_mat; dims = [d_lon, d_lat])),
                coords = Dict(
                    :lon => TethysArray([-65.0, -64.0, -63.0]; dims = [d_lon]),
                    :lat => TethysArray([42.0, 43.0, 44.0]; dims = [d_lat])),
                dims = Dict(:lon => d_lon, :lat => d_lat),
                crs = CoordinateSystem(crs = "EPSG:4326"),
            )
            save_dataset(path, ds; backend = :zarr, overwrite = true)
            grid = load_bathymetry_grid(;
                lon_range = (-65.0, -63.0), lat_range = (42.0, 44.0),
                source = path)
            @test size(grid.elevation) == (3, 3)
            @test Array(grid.elevation) == bathy_mat
        end
    end

    @testset "CIOOS ERDDAP ingestion, QC, and deduplication" begin
        # 1. URL construction and validation
        u = cioos_tabledap_url(:azmp_ctd, 2022; lon_range = (-66.0, -59.0), lat_range = (43.0, 46.0))
        @test occursin("bio_atlantic_zone_monitoring_program_ctd.csv?", u)
        @test occursin("2022-01-01T00:00:00Z", u)
        @test occursin("2023-01-01T00:00:00Z", u)
        @test occursin("profile_direction", u)
        @test_throws ArgumentError cioos_tabledap_url(:not_a_cioos_dataset, 2022)

        # 2. Physical helpers (UNESCO 1983)
        @test isapprox(seawater_freezing_point(35.0, 0.0), -1.922; atol = 0.02)
        @test isapprox(pressure_to_depth_m(100.0, 45.0), 99.2; atol = 0.5)

        # 3. P01 coalescing, IODE QC filtering, upcast rejection, and range checks
        raw_ctd = DataFrame(
            cruise_number = ["C1", "C1", "C1", "C1", "C1"],
            station = ["HL02", "HL02", "HL02", "HL02", "HL02"],
            event_number = ["1", "1", "1", "1", "1"],
            profile_direction = ["downward", "upward", "downward", "downward", "downward"],
            latitude = ["44.27", "44.27", "44.27", "44.27", "44.27"],
            longitude = ["-63.32", "-63.32", "-63.32", "-63.32", "-63.32"],
            time = fill("2022-04-15T12:00:00Z", 5),
            depth = ["10.0", "10.0", "12.0", "20.0", "30.0"],
            PRESPR01 = ["10.1", "10.1", "12.1", "20.2", "30.3"],
            QPRES_01 = ["1", "1", "1", "1", "1"],
            # Row 1: valid ITS-90; Row 2: upcast (dropped); Row 3: QTEMP_01=4 fails over to TEMPP902;
            # Row 4: 231 C spike rejected, salinity valid so row kept with T=NaN;
            # Row 5: negative salinity rejected, valid T kept with S=NaN.
            TEMPP901 = ["4.5", "4.5", "99.0", "231.0", "3.2"],
            TEMPS901 = fill("NaN", 5),
            TEMPPR01 = fill("NaN", 5),
            TEMPP681 = fill("NaN", 5),
            QTEMP_01 = ["1", "1", "4", "1", "1"],
            TEMPP902 = ["NaN", "NaN", "4.4", "NaN", "NaN"],
            TEMPS902 = fill("NaN", 5),
            TEMPPR02 = fill("NaN", 5),
            TEMPP682 = fill("NaN", 5),
            QTEMP_02 = ["9", "9", "1", "9", "9"],
            PSALST01 = ["32.5", "32.5", "32.6", "33.1", "-40.8"],
            PSLTZZ01 = fill("NaN", 5),
            QPSAL_01 = ["1", "1", "1", "1", "1"],
            PSALST02 = fill("NaN", 5),
            PSLTZZ02 = fill("NaN", 5),
            QPSAL_02 = fill("9", 5),
        )
        cleaned = clean_cioos_observations(raw_ctd, :azmp_ctd)
        @test nrow(cleaned) == 4
        @test cleaned.temperature[1] == 4.5
        @test cleaned.temperature[2] == 4.4  # secondary sensor fallback
        @test isnan(cleaned.temperature[3]) && cleaned.salinity[3] == 33.1
        @test cleaned.temperature[4] == 3.2 && isnan(cleaned.salinity[4])

        # 4. Vertical thinning and bottom extraction
        thinned = thin_profile_observations(cleaned; vertical_bin_m = 5.0)
        @test nrow(thinned) == 3  # depths 10 & 12 merge into [10,15) bin; 20 and 30 separate
        bot = extract_bottom_from_profiles(thinned)
        @test nrow(bot) == 1
        @test bot.depth[1] == 30.0

        # 5. Mooring despiking and daily aggregation
        t0 = Dates.datetime2unix(Dates.DateTime(2022, 6, 1, 0, 0, 0))
        n_m = 48
        t_vals = fill(5.0, n_m)
        t_vals[20] = 24.0  # artificial sensor spike
        m_df = DataFrame(
            lon = fill(-63.25, n_m),
            lat = fill(44.28, n_m),
            time_unix = [t0 + 1800.0 * (k - 1) for k in 1:n_m],
            depth = fill(80.0, n_m),
            temperature = t_vals,
            salinity = fill(33.0, n_m),
            source = fill("cioos_azmp_moored_ctd", n_m),
            station_id = fill("2195", n_m),
            cast_id = fill("2195_80", n_m),
            yr = fill(Int32(2022), n_m),
        )
        despiked = despike_mooring_series(m_df)
        @test isnan(despiked.temperature[20])
        agg = aggregate_mooring_observations(despiked; interval_hours = 24.0, min_samples = 4)
        @test nrow(agg) == 1
        @test isapprox(agg.temperature[1], 5.0; atol = 1e-6)

        # 6. Cross-source deduplication priority and conflict logging
        df_azmp = DataFrame(
            lon = [-63.32], lat = [44.27], time_unix = [t0 + 120.0], depth = [50.0],
            temperature = [4.0], salinity = [33.0], source = ["cioos_azmp_ctd"],
            station_id = ["HL02"], cast_id = ["C1_1"], yr = [Int32(2022)],
        )
        df_legacy = DataFrame(
            lon = [-63.321], lat = [44.271], time_unix = [t0 + 300.0], depth = [50.4],
            temperature = [5.5], salinity = [NaN], source = ["legacy_bottom_temperature"],
            station_id = ["Groundfish Survey"], cast_id = ["GF_1"], yr = [Int32(2022)],
        )
        dedup = deduplicate_observations([df_legacy, df_azmp])
        @test nrow(dedup.data) == 1
        @test dedup.data.source[1] == "cioos_azmp_ctd"
        @test dedup.audit["n_duplicates_dropped"] == 1
        @test dedup.audit["n_conflicts"] == 1
        @test isapprox(dedup.audit["median_abs_dt"], 1.5; atol = 1e-6)
        pb = dedup.audit["pairwise_bias_T"]["legacy_bottom_temperature vs cioos_azmp_ctd"]
        @test pb["n_pairs"] == 1
        @test isapprox(pb["mean_bias"], 1.5; atol = 1e-6)
        sb = dedup.audit["subsource_bias_T"]["legacy_bottom_temperature:Groundfish Survey vs cioos_azmp_ctd"]
        @test isapprox(sb["median_bias"], 1.5; atol = 1e-6)

        # 7. Per-source and per-subsource bias adjustment
        df_bias = DataFrame(
            lon = [-63.3, -63.4], lat = [44.2, 44.3],
            time_unix = [t0, t0], depth = [50.0, 50.0],
            temperature = [6.0, 6.0], salinity = [33.5, 33.5],
            source = ["legacy_bottom_temperature", "legacy_bottom_temperature"],
            station_id = ["Shrimp Survey", "Groundfish Survey"],
            cast_id = ["S1", "G1"], yr = Int32[2022, 2022],
        )
        apply_source_bias_correction!(
            df_bias;
            bias_T = Dict(
                "legacy_bottom_temperature" => 0.2,
                "legacy_bottom_temperature:Shrimp Survey" => 0.5,
            ),
            bias_S = Dict("legacy_bottom_temperature" => 0.1),
        )
        @test isapprox(df_bias.temperature[1], 5.5; atol = 1e-6) # subsource key wins
        @test isapprox(df_bias.temperature[2], 5.8; atol = 1e-6) # fallback source key
        @test isapprox(df_bias.salinity[1], 33.4; atol = 1e-6)
    end
end
