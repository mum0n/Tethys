ENV["GKSwstype"] = "100"  # headless GR for plot smoke tests

using Test
using Dates
using DataFrames
using GeoInterface
using Random
using Statistics

using Tethys
using Tethys: TethysPlots
using Plots
using Tethys: TethysBathy

const TEST_LON = collect(-64.0:0.5:-62.0)
const TEST_LAT = collect(43.0:0.5:45.0)

# A small deterministic elevation field with land in one corner.
function synthetic_elevation(; n_lon = 5, n_lat = 5, base = -100.0)
    return [base - 10.0 * i - j for i in 1:n_lon, j in 1:n_lat]
end

@testset "TethysBathy" begin

    @testset "Source registry" begin
        @test bathy_source(:etopo).kind === :gridded
        @test bathy_source("scotian_shelf").key === :nwa
        @test :natural_earth in bathy_source_keys(kind = :coastline)
        @test_throws ArgumentError bathy_source(:not_a_source)

        custom = BathySource(key = :synthetic_source, title = "Synthetic",
                             kind = :gridded, priority = 5)
        register_bathy_source!(custom)
        @test bathy_source(:synthetic_source).title == "Synthetic"
        unregister_bathy_source!(:synthetic_source)
        @test_throws ArgumentError bathy_source(:synthetic_source)

        @test_throws ArgumentError register_bathy_source!(
            BathySource(key = :bad_kind, title = "Bad", kind = :nonsense))
    end

    @testset "Region algebra" begin
        r = normalize_region((-60.0, -66.0, 47.0, 42.0))
        @test r == (-66.0, -60.0, 42.0, 47.0)
        @test region_contains(r, -63.0, 44.0)
        @test !region_contains(r, -70.0, 44.0)
        @test region_intersects(r, (-64.0, -62.0, 43.0, 45.0))
        @test !region_intersects(r, (-70.0, -68.0, 43.0, 45.0))
        @test region_intersection(r, (-64.0, -62.0, 43.0, 45.0)) ==
              (-64.0, -62.0, 43.0, 45.0)
        @test region_union((-66.0, -63.0, 42.0, 44.0),
                           (-64.0, -60.0, 43.0, 47.0)) == (-66.0, -60.0, 42.0, 47.0)
        @test region_center(r) == (-63.0, 44.5)
        @test region_area_deg2(r) ≈ 30.0
        @test region_contains_region(r, (-64.0, -62.0, 43.0, 45.0))
        @test_throws ArgumentError normalize_region((1.0, 1.0, 0.0, 1.0))
        @test_throws ArgumentError region_axes((-66.0, -60.0, 42.0, 47.0), 10.0)

        lon, lat = region_axes((-66.0, -60.0, 42.0, 47.0), 1.0)
        @test lon == collect(-66.0:1.0:-60.0)
        @test lat == collect(42.0:1.0:47.0)
    end

    @testset "Tiers and configuration" begin
        @test resolve_tier(:bronze) === :raw
        @test resolve_tier(:gold) === :derived
        @test resolve_tier("standardized") === :processed
        @test_throws ArgumentError resolve_tier(:platinum)

        cfg = assimilation_config(region = (-64.0, -62.0, 43.0, 45.0),
                                  resolution_deg = 0.05)
        @test cfg.tier === :derived
        @test_throws ArgumentError assimilation_config(
            region = (-64.0, -62.0, 43.0, 45.0), blend = :nonsense)

        path = joinpath(mktempdir(), "assimilation.toml")
        save_assimilation_config(path, cfg)
        loaded = load_assimilation_config(path)
        @test loaded.region == cfg.region
        @test loaded.resolution_deg == cfg.resolution_deg
        @test loaded.blend == cfg.blend
        @test loaded.terrain_variables == cfg.terrain_variables
    end

    @testset "Canonical datasets" begin
        lon = collect(range(-64.0, -62.0, length = 9))
        lat = collect(range(43.0, 45.0, length = 11))
        elev = [-(100.0 + i + j) for i in 1:9, j in 1:11]
        ds = elevation_dataset(elev, lon, lat)
        e, lo, la = dataset_elevation(ds)
        @test e ≈ elev
        @test lo == lon
        @test la == lat
        @test dataset_resolution(ds) ≈ lon[2] - lon[1]
        @test region_from_dataset(ds) == (-64.0, -62.0, 43.0, 45.0)
        @test !is_coastline_dataset(ds)
        @test dataset_variables(ds) == ["elevation"]
        @test_throws ArgumentError elevation_dataset(elev, lon, lat[1:5])
    end

    @testset "Native-resolution soundings and coverage policy" begin
        @test high_resolution_coverage((-66.0, -60.0, 42.0, 47.0)) == :nwa
        @test high_resolution_coverage((-120.0, -110.0, 30.0, 40.0)) === nothing
        @test source_covers(:nwa, (-66.0, -60.0, 42.0, 47.0))
        @test !source_covers(:nwa, (-120.0, -110.0, 30.0, 40.0))
        @test source_covers(:etopo, (-120.0, -110.0, 30.0, 40.0))
        @test is_high_resolution_source(:nwa)
        @test !is_high_resolution_source(:etopo)
        @test NATIVE_NWA_RESOLUTION_DEG == 15.0 / 3600.0

        binned = bin_point_field(
            [0.0, 0.01, 0.2], [0.0, 0.01, 0.2], [-10.0, -30.0, -20.0],
            collect(0.0:0.1:0.2), collect(0.0:0.1:0.2))
        @test binned.elevation[1, 1] == -20.0   # mean of -10 and -30
        @test binned.elevation[3, 3] == -20.0
        @test binned.counts[1, 1] == 2
        @test isnan(binned.elevation[2, 2])
        @test binned.n_filled == 2

        repo = BathyRepository(root = mktempdir())
        df = DataFrame(
            geometry = [GeoInterface.Point(0.0, 0.0),
                        GeoInterface.Point(0.1, 0.1),
                        GeoInterface.Point(0.2, 0.2)],
            z = [-10.0, -20.0, -30.0],
        )
        table_path = joinpath(repo.root, "soundings.parquet")
        write_data(table_path, df; backend = :geoparquet, overwrite = true)
        product = seed_soundings!(
            repo; path = table_path, source = :multibeam, key = :seeded_test,
            resolution_deg = 0.1, region = (0.0, 0.2, 0.0, 0.2), verbose = false)
        @test has_product(repo, :seeded_test)
        @test product.meta.region == (0.0, 0.2, 0.0, 0.2)
        @test product.meta.vertical_datum == BATHY_SOURCES[:multibeam].vertical_datum
        e, _, _ = dataset_elevation(product.data)
        @test e[1, 1] == -10.0
        @test e[2, 2] == -20.0
        @test e[3, 3] == -30.0
    end

    @testset "Terrain derivatives" begin
        lon = collect(0.0:0.01:0.5)
        lat = collect(40.0:0.01:40.5)
        # A zonal ramp: elevation falls 100 m per degree of longitude. The
        # metric gradient then depends only on the row's latitude spacing.
        elevation = [-100.0 * (λ - lon[1]) for λ in lon, φ in lat]

        fields = terrain_derivatives(elevation, lon, lat)
        @test Set(keys(fields)) == Set(collect(TERRAIN_VARIABLES))
        @test all(fields[:depth] .>= 0)
        dx, _ = grid_metric_spacing(lon, lat)
        expected_slope = [atan(100.0 * (lon[2] - lon[1]) / dx[j]) * 180.0 / π
                          for j in 1:length(lat)]
        for j in eachindex(lat)
            @test all(isapprox.(fields[:slope][2:end-1, j], expected_slope[j];
                                atol = 1e-9))
        end
        @test all(abs.(fields[:curvature][2:end-1, 2:end-1]) .< 1e-12)

        # Second differences must be exact at the boundaries too: for
        # f = λ² + φ² the Laplacian is 2/dx² + 2/dy² at every cell, edges
        # included. (A constant field cannot detect a wrong edge stencil.)
        q_lon = collect(0.0:0.1:0.4)
        q_lat = collect(0.0:0.1:0.4)
        quad = [λ^2 + φ^2 for λ in q_lon, φ in q_lat]
        quad_fields = terrain_derivatives(quad, q_lon, q_lat;
                                          variables = (:curvature,))
        dxq, dyq = grid_metric_spacing(q_lon, q_lat)
        h = 0.1  # coordinate spacing of the quadratic grid
        for j in eachindex(q_lat), i in eachindex(q_lon)
            # dx is metres per h degrees, so metres per degree is dx / h.
            @test isapprox(quad_fields[:curvature][i, j],
                           2.0 / (dxq[j] / h)^2 + 2.0 / (dyq / h)^2; rtol = 1e-9)
        end

        flat = terrain_derivatives(fill(-100.0, 5, 5),
                                   collect(1.0:5.0), collect(1.0:5.0))
        @test all(flat[:roughness] .== 0.0)
        @test all(flat[:relief] .== 0.0)
        @test all(abs.(flat[:curvature]) .< 1e-10)

        pit = fill(-100.0, 11, 11)
        pit[6, 6] = -200.0
        pit_fields = terrain_derivatives(pit, collect(1.0:11.0), collect(1.0:11.0))
        @test pit_fields[:curvature][6, 6] > 0

        @test_throws ArgumentError terrain_derivatives(
            elevation, lon, lat; variables = (:colour,))
        @test_throws ArgumentError terrain_derivatives(
            elevation, lon, lat; window = 2)

        ds = elevation_dataset(elevation, lon, lat)
        derived = terrain_derivatives(ds)
        @test haskey(derived.variables, "depth")
        @test derived.variables["slope"].attrs["units"] == "degrees"
        add_terrain!(ds; variables = [:depth, :slope])
        @test haskey(ds.variables, "slope")
        @test ds.attrs["terrain_variables"] == "depth,slope"

        repo = BathyRepository(root = mktempdir())
        meta = BathyProductMeta(key = :terrain_test, source = :etopo,
                                kind = :gridded, tier = :processed,
                                variables = ["elevation"])
        store_product!(repo, BathyProduct(meta, elevation_dataset(elevation, lon, lat)))
        ensured = ensure_terrain!(repo, :terrain_test; variables = [:slope],
                                  verbose = false)
        @test haskey(ensured.data.variables, "slope")
        @test haskey(load_product(repo, :terrain_test).data.variables, "slope")

        requested = request_terrain(
            repo, (0.1, 0.4, 40.1, 40.4);
            variables = [:slope, :curvature], verbose = false)
        @test haskey(requested.fields, :slope)
        @test haskey(requested.fields, :curvature)
        @test size(requested.fields[:curvature]) == (length(requested.lon),
                                                     length(requested.lat))

        # Local spatial range: a periodic depth field has a finite range; a
        # constant field has no variance and therefore no range.
        n = 41
        rlon = collect(range(0.0, 0.4, length = n))
        rlat = collect(range(0.0, 0.4, length = n))
        wave = [-200.0 + 100.0 * sin(2π * (λ * 111.32) / 20.0)
                for λ in rlon, φ in rlat]
        estimate = local_spatial_range(wave, rlon, rlat;
                                       radii = (2, 4, 8, 12), n_bins = 10)
        interior_range = estimate.range_km[10:end-9, 10:end-9]
        @test any(isfinite, interior_range)
        @test all(v -> !isfinite(v) || (1.0 < v < 40.0), interior_range)
        @test any(isfinite, estimate.local_variance)
        @test any(isfinite, estimate.matern_nu)
        @test all(v -> !isfinite(v) || v >= 0, estimate.local_sd)

        constant = local_spatial_range(fill(-100.0, 11, 11),
                                       collect(1.0:11.0), collect(1.0:11.0);
                                       radii = (2, 4))
        @test all(isnan, constant.range_km)
        @test all(isnan, constant.local_variance)

        ranged = terrain_derivatives(ds; variables = [:range_km],
                                     range_options = (radii = (2, 4),))
        @test haskey(ranged.variables, "range_km")
        @test haskey(ranged.variables, "local_variance")
        @test !haskey(ranged.variables, "local_sd")
        sd = terrain_derivatives(ds; variables = [:local_sd],
                                 range_options = (radii = (2, 4),))
        @test haskey(sd.variables, "local_sd")
        @test_throws ArgumentError terrain_derivatives(
            elevation, lon, lat; variables = (:range_km,),
            range_options = (radii = (-1,),))

        # Tile-FFT estimator agrees with the exact sliding-window estimator on
        # a field whose correlation length is well below the window sizes,
        # and degrades to NaN where there is no variance.
        tiled_wave = local_spatial_range(wave, rlon, rlat;
                                        radii = (2, 4, 8, 12), n_bins = 10,
                                        method = :tile_fft, tile_size = 21)
        # The predicate alone is satisfied by an all-NaN result.
        @test any(isfinite, tiled_wave.range_km)
        @test all(v -> !isfinite(v) || (1.0 < v < 40.0), tiled_wave.range_km)

        rng = MersenneTwister(3)
        noise = randn(rng, 41, 41)
        kernel = [exp(-((i - 4)^2 + (j - 4)^2) / (2 * 3.0^2)) for i in 1:7, j in 1:7]
        kernel ./= sum(kernel)
        smooth = zeros(41, 41)
        for j in 1:41, i in 1:41
            acc = 0.0
            for jj in 1:7, ii in 1:7
                a = i + ii - 4
                b = j + jj - 4
                (1 <= a <= 41 && 1 <= b <= 41) || continue
                acc += noise[a, b] * kernel[ii, jj]
            end
            smooth[i, j] = acc
        end
        exact_noise = local_spatial_range(smooth, rlon, rlat;
                                          radii = (2, 4, 8, 12), n_bins = 10)
        tiled_noise = local_spatial_range(smooth, rlon, rlat;
                                          radii = (2, 4, 8, 12), n_bins = 10,
                                          method = :tile_fft, tile_size = 21)
        exact_median = median(filter(isfinite, exact_noise.range_km))
        tiled_median = median(filter(isfinite, tiled_noise.range_km))
        @test isfinite(exact_median) && isfinite(tiled_median)
        @test abs(tiled_median - exact_median) / exact_median < 0.3

        constant_tiled = local_spatial_range(
            fill(-100.0, 11, 11), collect(1.0:11.0), collect(1.0:11.0);
            radii = (2, 4), method = :tile_fft)
        @test all(isnan, constant_tiled.range_km)
        @test_throws ArgumentError local_spatial_range(
            wave, rlon, rlat; method = :nope)
        @test_throws ArgumentError local_spatial_range(
            wave, rlon, rlat; method = :tile_fft, tile_size = 2)

        # Ranges beyond 100 km: an isotropic radial field on a ~2 km grid. The
        # exact estimator's lag set grows as R^2, so this scale is the
        # tile-FFT estimator's purpose.
        long_lon = collect(range(0.0, 20.0, length = 1001))
        long_lat = collect(range(0.0, 8.0, length = 401))
        long_wave = [-500.0 + 200.0 * cos(2π * hypot(
                          (λ - 10.0) * 111.32 * cosd(4.0),
                          (φ - 4.0) * 110.57) / 800.0)
                     for λ in long_lon, φ in long_lat]
        long_tiled = local_spatial_range(
            long_wave, long_lon, long_lat;
            radii = (32, 64, 128, 192, 256), n_bins = 16,
            method = :tile_fft, tile_size = 401)
        long_median = median(filter(isfinite, long_tiled.range_km))
        @test isfinite(long_median)
        @test long_median > 100.0
        @test long_median < 400.0
    end

    @testset "Lakehouse location" begin
        root = bathy_store_root()
        @test isabspath(root)
        @test endswith(normpath(root), joinpath("lakehouse", "TethysBathy"))
        @test bathy_store_path("raw") == joinpath(root, "raw")
        @test product_extension(:coastline) == ".parquet"
        @test product_extension(:gridded) == ".zarr"
    end

    @testset "Repository round trip" begin
        repo = BathyRepository(root = mktempdir())
        ds = elevation_dataset(synthetic_elevation(), TEST_LON, TEST_LAT)
        meta = BathyProductMeta(
            key = :synthetic_bathy, source = :etopo, kind = :gridded,
            tier = :processed, variables = ["elevation"], vertical_datum = "MSL",
        )
        product = store_product!(repo, BathyProduct(meta, ds))
        @test has_product(repo, :synthetic_bathy)
        @test !isempty(product.meta.checksum)
        @test product.meta.region == (-64.0, -62.0, 43.0, 45.0)
        @test endswith(product.meta.location, joinpath("processed", "synthetic_bathy.zarr"))

        loaded = load_product(repo, :synthetic_bathy)
        e, _, _ = dataset_elevation(loaded.data)
        @test e ≈ dataset_elevation(ds)[1]

        @test nrow(repository_table(repo)) == 1
        summary = repository_summary(repo)
        @test summary.n_products == 1
        @test summary.by_tier["processed"] == 1
        @test summary.total_bytes > 0

        # A second store under the same key is refused, not silently replaced.
        @test_throws ArgumentError store_product!(repo, BathyProduct(meta, ds))

        # Corrupting the artefact must be caught by the checksum guard.
        zarr_var_path = joinpath(product.meta.location, "elevation")
        chunk = first(filter(f -> !startswith(f, "."),
                             readdir(zarr_var_path; join = true)))
        write(chunk, UInt8[0x00])
        @test_throws ArgumentError load_product(repo, :synthetic_bathy)

        @test remove_product!(repo, :synthetic_bathy; delete_files = true)
        @test !has_product(repo, :synthetic_bathy)
    end

    @testset "Trackline parsing and gridding" begin
        path = joinpath(mktempdir(), "soundings.csv")
        open(path, "w") do io
            write(io, "# lon,lat,z\n")
            write(io, "lon,lat,z\n")
            write(io, "-63.5,44.0,-100\n")
            write(io, "-63.4,44.1,-200\n")
            write(io, "-63.5,44.0,-300\n")
        end
        df = read_trackline_table(path)
        @test nrow(df) == 3
        @test df.elevation == [-100.0, -200.0, -300.0]

        lon = [-63.6, -63.5, -63.4]
        lat = [44.0, 44.1]
        grid = grid_trackline_points(df, lon, lat)
        @test grid[2, 1] == -200.0   # mean of -100 and -300 in one cell
        @test grid[3, 2] == -200.0
        @test isnan(grid[1, 1])

        @test_throws ArgumentError read_trackline_table(joinpath(mktempdir(), "absent.csv"))
    end

    @testset "Harmonization and merging" begin
        lon_a = [-66.0, -65.0, -64.0]
        lat_a = [43.0, 44.0, 45.0]
        elev_a = fill(-100.0, 3, 3)
        elev_a[1, 1] = -500.0
        a = elevation_dataset(elev_a, lon_a, lat_a)

        lon_b = [-66.0, -64.0]
        lat_b = [43.0, 45.0]
        b = elevation_dataset(fill(-200.0, 2, 2), lon_b, lat_b)

        cfg = assimilation_config(region = (-66.0, -64.0, 43.0, 45.0),
                                  resolution_deg = 1.0)
        ha = harmonize_elevation(a, cfg; datum = "MSL")
        hb = harmonize_elevation(b, cfg; datum = "MSL")
        @test size(ha.elevation) == (3, 3)
        @test ha.coverage ≈ 1.0

        layers = [
            BathyLayer(:a, ha.elevation, 10, 1.0, "MSL"),
            BathyLayer(:b, hb.elevation, 20, 1.0, "MSL"),
        ]
        m = merge_layers(layers; blend = :priority)
        @test m.source_index[1, 1] == 2       # b has the higher priority
        @test m.elevation[3, 3] == -200.0
        @test m.counts[:b] == 9

        mw = merge_layers(layers; blend = :mean)
        @test mw.elevation[1, 1] ≈ (-500.0 + -200.0) / 2

        md = merge_layers(layers; blend = :maximum_depth)
        @test md.elevation[1, 1] == -500.0

        @test coverage_fraction(layers) ≈ 1.0

        @test isempty(datum_conflicts(["MSL", "MSL"], cfg))
        @test datum_conflicts(["MSL", "Chart Datum"], cfg) == ["Chart Datum", "MSL"]
        cfg.datum_offsets["Chart Datum"] = 2.0
        @test datum_conflicts(["MSL", "Chart Datum"], cfg) == ["MSL"]
        cfg.datum_offsets["MSL"] = 0.0
        @test isempty(datum_conflicts(["MSL", "Chart Datum"], cfg))
        @test datum_offset(cfg, "Chart Datum") == 2.0
    end

    @testset "Quality control" begin
        z = fill(-100.0, 11, 11)
        z[6, 6] = 900.0
        q = qa_bathymetry(z; despike_threshold = 50.0, fill_missing = false)
        @test q.report.n_despiked == 1
        @test q.elevation[6, 6] ≈ -100.0

        z2 = fill(-100.0, 5, 5)
        z2[1, 1] = -20_000.0
        z2[2, 2] = 50.0
        lim = enforce_depth_limits(z2; min_depth = 0.0, max_depth = 5000.0)
        @test isnan(lim.elevation[1, 1])
        @test lim.elevation[2, 2] == 0.0
        @test lim.report.n_too_deep == 1
        @test lim.report.n_land_clamped == 1
        @test_throws ArgumentError enforce_depth_limits(
            z2; max_depth = 5000.0, on_violation = :error)

        gap = fill(-50.0, 5, 5)
        gap[3, 3] = NaN
        filled = fill_missing_elevation(gap)
        @test filled.elevation[3, 3] ≈ -50.0
        @test filled.n_filled == 1
        @test_throws ArgumentError fill_missing_elevation(fill(NaN, 3, 3))
    end

    @testset "Coastline operations" begin
        ring = coastline_ring([0, 1, 1, 0, 0], [0, 0, 1, 1, 0];
                              name = "island", code = :island)
        @test is_closed_ring(ring)
        open_ring = coastline_ring([0, 1, 2], [0, 1, 2])
        @test !is_closed_ring(open_ring)
        @test is_closed_ring(close_ring(open_ring))
        @test ring_bounds(ring) == (0.0, 1.0, 0.0, 1.0)

        ds = coastline_dataset([ring])
        @test is_coastline_dataset(ds)
        rings2 = coastline_rings(ds)
        @test length(rings2) == 1
        @test rings2[1].lons == ring.lons
        @test coastline_region(ds) == (0.0, 1.0, 0.0, 1.0)

        mask = land_mask([-0.5, 0.5, 1.5], [-0.5, 0.5, 1.5], [ring])
        @test mask.mask[2, 2]
        @test count(mask.mask) == 1
        @test land_fraction([-0.5, 0.5, 1.5], [-0.5, 0.5, 1.5], [ring]) ≈ 1 / 9

        @test haversine_km(0, 0, 0, 1) ≈ 111.19 atol = 0.1
        @test distance_to_coast(0.5, 1.5, [ring]) ≈ 55.6 atol = 1.0
        @test nearest_coast_point(0.5, 1.5, [ring]).lat ≈ 1.0
        @test coastline_length_km([ring]) > 0

        line = coastline_ring([0, 0.5, 1.0, 2.0], [0, 0, 0, 0])
        @test length(simplify_ring(line; tolerance = 0.1).lons) == 2
        @test length(simplify_rings([line]; tolerance = 0.1)[1].lons) == 2

        @test ring_signature(ring) ==
              ring_signature(coastline_ring(ring.lons .+ 1e-9, ring.lats))
        merged = merge_rings([ring], [ring, open_ring])
        @test length(merged) == 2

        kept = filter_rings_by_region([ring, open_ring], (1.5, 3.0, 1.5, 3.0))
        @test length(kept) == 1
        @test kept[1].code == :coastline
    end

    @testset "Assimilation pipeline" begin
        root = mktempdir()
        repo = BathyRepository(root = root)
        lon = collect(-64.0:0.05:-62.0)
        lat = collect(43.0:0.05:45.0)
        elev = [-(100.0 + 50 * sin(i / 10) + j) for i in eachindex(lon),
                j in eachindex(lat)]
        ds = elevation_dataset(elev, lon, lat;
                               attrs = Dict("vertical_datum" => "MSL"))
        src_path = joinpath(root, "local_multibeam.zarr")
        save_dataset(src_path, ds; backend = :zarr, overwrite = true)

        cfg = assimilation_config(
            region = (-64.0, -62.0, 43.0, 45.0), resolution_deg = 0.1,
            sources = [:multibeam], key = :test_assim,
            min_depth = 0.0, max_depth = 6000.0,
        )
        product = assimilate_bathymetry(
            repo; config = cfg, paths = Dict(:multibeam => src_path), verbose = false)
        @test has_product(repo, :test_assim)
        @test product.meta.tier === :derived
        @test product.meta.derived_from == [:multibeam]
        e, lo, la = dataset_elevation(product.data)
        @test size(e) == (21, 21)
        @test lo == collect(-64.0:0.1:-62.0)
        @test all(isfinite, e)
        @test haskey(product.data.attrs, "quality_control")
        @test haskey(product.data.attrs, "source_contributions")
        @test haskey(product.data.variables, "slope")
        @test haskey(product.data.variables, "roughness")
        @test product.data.attrs["terrain_variables"] ==
              "depth,slope,curvature,roughness,relief"

        # Explicitly requesting a source with no archive must fail, not fall back.
        bad = assimilation_config(
            region = (-64.0, -62.0, 43.0, 45.0), resolution_deg = 0.1,
            sources = [:gebco], key = :bad_assim,
        )
        @test_throws ArgumentError assimilate_bathymetry(
            repo; config = bad, verbose = false)
    end

    @testset "Coastline assimilation and storage" begin
        repo = BathyRepository(root = mktempdir())
        product = assimilate_coastline(
            repo; region = (-66.0, -59.0, 42.0, 47.0), sources = [:bundled],
            verbose = false)
        @test has_product(repo, :coastline)
        @test product.meta.kind === :coastline
        @test !isempty(coastline_rings(product.data))

        reloaded = load_product(repo, :coastline)
        rings = coastline_rings(reloaded.data)
        @test !isempty(rings)
        @test all(r -> length(r.lons) == length(r.lats), rings)

        bundle = coastline_bundle(
            repo; region = (-66.0, -59.0, 42.0, 47.0), sources = [:bundled])
        @test !isempty(bundle)
    end

    @testset "Consumer resolution" begin
        repo = BathyRepository(root = mktempdir())
        ds = elevation_dataset(synthetic_elevation(), TEST_LON, TEST_LAT)
        meta = BathyProductMeta(
            key = :res_grid, source = :etopo, kind = :gridded,
            tier = :processed, variables = ["elevation"],
            resolution_deg = 0.5,
        )
        store_product!(repo, BathyProduct(meta, ds); priority = 10)

        sliced = resolve_bathymetry(
            region = (-63.5, -62.5, 43.5, 44.5), repo = repo, verbose = false)
        @test region_from_dataset(sliced) == (-63.5, -62.5, 43.5, 44.5)

        field = resolve_bathymetry_field(
            region = (-64.0, -62.0, 43.0, 45.0), repo = repo, verbose = false)
        @test field.source == :etopo
        @test field.elevation ≈ dataset_elevation(ds)[1]

        # An explicit source restricts the repository search to it.
        @test TethysBathy._best_covering_entry(
            repo, (-64.0, -62.0, 43.0, 45.0); source = :nwa) === nothing
        @test TethysBathy._best_covering_entry(
            repo, (-64.0, -62.0, 43.0, 45.0); source = :etopo) !== nothing

        # A resolution request no finer than the stored product still resolves.
        coarse = resolve_bathymetry(
            region = (-63.0, -62.5, 44.0, 44.5), repo = repo,
            resolution_deg = 1.0, verbose = false)
        @test region_from_dataset(coarse) == (-63.0, -62.5, 44.0, 44.5)

        ring = coastline_ring([0, 1, 1, 0, 0], [0, 0, 1, 1, 0])
        cmeta = BathyProductMeta(
            key = :res_coast, source = :natural_earth, kind = :coastline,
            tier = :derived, variables = ["name", "code", "geometry"],
        )
        store_product!(repo, BathyProduct(cmeta, coastline_dataset([ring])))
        # The request must be contained by the stored product: an intersecting
        # product does not cover the whole region and is re-acquired instead.
        rings = resolve_coastline(
            region = (0.2, 0.8, 0.2, 0.8), repo = repo, verbose = false)
        @test length(rings) == 1

        empty_repo = BathyRepository(root = mktempdir())
        @test_throws ArgumentError resolve_coastline(repo = empty_repo)

        # Partial-overlap compositing: :nwa covers lat [40, 64] while request spans
        # [39, 42]; :nwa supplies cells in [40, 42] and :etopo supplements [39, 40).
        comp_repo = BathyRepository(root = mktempdir())
        et_lon = collect(range(-65.0, -63.0; length = 5))
        et_lat = collect(range(39.0, 42.0; length = 7))
        et_ds = elevation_dataset(fill(-2000.0, 5, 7), et_lon, et_lat)
        store_product!(comp_repo, BathyProduct(
            BathyProductMeta(
                key = :etopo_standardized, source = :etopo, kind = :gridded,
                region = (-65.0, -63.0, 39.0, 42.0), tier = :processed,
                variables = ["elevation"], resolution_deg = 0.5,
            ), et_ds); priority = 10)
        nwa_lat = collect(range(40.0, 42.0; length = 5))
        nwa_ds = elevation_dataset(fill(-150.0, 5, 5), et_lon, nwa_lat)
        store_product!(comp_repo, BathyProduct(
            BathyProductMeta(
                key = :nwa_standardized, source = :nwa, kind = :gridded,
                region = (-65.0, -63.0, 40.0, 42.0), tier = :processed,
                variables = ["elevation"], resolution_deg = 0.5,
            ), nwa_ds); priority = 100)

        @test source_overlap(:nwa, (-65.0, -63.0, 39.0, 42.0)) == (-65.0, -63.0, 40.0, 42.0)
        @test source_overlap(:nwa, (-120.0, -110.0, 30.0, 35.0)) === nothing
        comp = resolve_bathymetry(
            region = (-65.0, -63.0, 39.0, 42.0), source = :nwa,
            repo = comp_repo, resolution_deg = 0.5, verbose = false)
        @test comp.attrs["supplemented_by"] == "etopo"
        @test comp.attrs["source"] == "nwa+etopo"
        ce, _, clat = dataset_elevation(comp)
        idx_south = findfirst(<(40.0), clat)
        idx_north = findfirst(>(40.5), clat)
        @test ce[3, idx_south] ≈ -2000.0
        @test ce[3, idx_north] ≈ -150.0
    end

    @testset "Legacy migration and deduplication" begin
        repo = BathyRepository(root = mktempdir())
        legacy_root = mktempdir()
        ds = elevation_dataset(synthetic_elevation(), TEST_LON, TEST_LAT)
        first_path = joinpath(legacy_root, "bathymetry_legacy.zarr")
        save_dataset(first_path, ds; backend = :zarr, overwrite = true)
        cp(first_path, joinpath(legacy_root, "bathymetry_legacy_copy.zarr");
           force = true)

        discovered = discover_legacy_products([legacy_root])
        @test length(discovered) == 2
        @test all(p -> p.kind === :bathymetry, discovered)

        products = migrate_legacy_products!(repo, [legacy_root]; verbose = false)
        @test length(products) == 2

        report = consolidate_duplicates!(repo)
        @test report.n_duplicates == 1
        # Nothing is deleted unless delete_files = true, so nothing is reclaimed;
        # the reclaimable size is what the report can honestly state.
        @test report.reclaimed_bytes == 0
        @test report.reclaimable_bytes > 0
        active = [e for e in values(repository_catalog(repo).entries) if e.active]
        @test length(active) == 1

        # A second repository merges into the first without duplicating keys.
        other = BathyRepository(root = mktempdir())
        merge_repository!(other, repo)
        @test length(values(repository_catalog(other).entries)) == 1
        merged = merge_repository!(other, repo)
        @test merged.n_copied == 0
        @test merged.n_skipped == 1
    end

    @testset "Plotting" begin
        ds = elevation_dataset(synthetic_elevation(), TEST_LON, TEST_LAT)
        p = plot_bathymetry(ds; hillshade = true, contours = true)
        @test p isa Plots.Plot

        ring = coastline_ring([0, 1, 1, 0, 0.0], [0, 0, 1, 1, 0.0])
        @test plot_coastline([ring]) isa Plots.Plot
        @test plot_bathymetry(TEST_LON, TEST_LAT, synthetic_elevation();
                              coastline = [ring]) isa Plots.Plot

        shade = bathymetry_hillshade(synthetic_elevation())
        @test size(shade) == (5, 5)
        @test all(v -> isfinite(v) ? (0.0 <= v <= 1.0) : true, shade)

        repo = BathyRepository(root = mktempdir())
        ds2 = elevation_dataset(synthetic_elevation(), TEST_LON, TEST_LAT)
        meta = BathyProductMeta(key = :plot_product, source = :etopo,
                                kind = :gridded, tier = :derived)
        store_product!(repo, BathyProduct(meta, ds2))
        @test plot_bathymetry(repo, :plot_product) isa Plots.Plot
        collection = plot_repository(repo)
        @test haskey(collection, :plot_product)
    end

    @testset "Regression: repository integrity" begin
        # The grid spacing is never coarser than the requested resolution.
        lon, lat = region_axes((-66.0, -60.0, 42.0, 47.0), 2.5)
        @test lon[1] == -66.0 && lon[end] == -60.0
        @test lat[1] == 42.0 && lat[end] == 47.0
        @test (lon[end] - lon[1]) / (length(lon) - 1) <= 2.5 + 1e-9
        @test (lat[end] - lat[1]) / (length(lat) - 1) <= 2.5 + 1e-9

        # Touching windows have no positive-area intersection.
        @test region_intersection((0.0, 1.0, 0.0, 1.0), (1.0, 2.0, 0.0, 1.0)) === nothing
        @test region_intersection((0.0, 1.0, 0.0, 1.0), (0.5, 2.0, 0.0, 1.0)) ==
              (0.5, 1.0, 0.0, 1.0)

        # A relative root is made absolute, so stored locations reload.
        mktempdir() do tmp
            cd(tmp) do
                repo = BathyRepository(root = "repo_data")
                ds = elevation_dataset(synthetic_elevation(), TEST_LON, TEST_LAT)
                meta = BathyProductMeta(key = :rel, source = :etopo, kind = :gridded,
                                        tier = :raw)
                store_product!(repo, BathyProduct(meta, ds))
                @test isabspath(product_entry(repo, :rel).location)
                @test load_product(repo, :rel).meta.region == region_from_dataset(ds)
            end
        end

        # A product carrying another repository's location is rejected.
        mktempdir() do tmp
            repo = BathyRepository(root = tmp)
            foreign = product_path(repo, :foreign; tier = :raw, kind = :gridded) * "_other"
            ds = elevation_dataset(synthetic_elevation(), TEST_LON, TEST_LAT)
            meta = BathyProductMeta(key = :foreign, source = :etopo, kind = :gridded,
                                    tier = :raw, location = foreign)
            @test_throws ArgumentError store_product!(repo, BathyProduct(meta, ds))
        end

        # A catalog entry with no digest is refused unless verification is waived.
        mktempdir() do tmp
            repo = BathyRepository(root = tmp)
            ds = elevation_dataset(synthetic_elevation(), TEST_LON, TEST_LAT)
            store_product!(repo, BathyProduct(
                BathyProductMeta(key = :nocrc, source = :etopo, kind = :gridded,
                                 tier = :raw), ds))
            entry = product_entry(repo, :nocrc)
            TethysBathy.update_dataset!(repo.catalog, entry.uuid, :checksum => "")
            @test_throws ArgumentError load_product(repo, :nocrc)
            @test load_product(repo, :nocrc; verify = false) isa BathyProduct
        end

        # Duplicate consolidation reports what is reclaimable, deletes only on
        # request, and never deletes an artefact another active entry uses.
        mktempdir() do tmp
            repo = BathyRepository(root = tmp)
            ds = elevation_dataset(synthetic_elevation(), TEST_LON, TEST_LAT)
            store_product!(repo, BathyProduct(
                BathyProductMeta(key = :dup_a, source = :etopo, kind = :gridded,
                                 tier = :raw), ds); priority = 10)
            store_product!(repo, BathyProduct(
                BathyProductMeta(key = :dup_b, source = :etopo, kind = :gridded,
                                 tier = :raw), ds); priority = 5)
            dry = consolidate_duplicates!(repo; dry_run = true)
            @test dry.n_duplicates == 1
            @test dry.reclaimable_bytes > 0
            @test dry.reclaimed_bytes == 0

            # Point the duplicate at the winner's artefact: deletion must be refused.
            winner_loc = TethysBathy.dataset_location(product_entry(repo, :dup_a))
            TethysBathy.update_dataset!(repo.catalog, product_entry(repo, :dup_b).uuid,
                                        :location => winner_loc)
            rep = consolidate_duplicates!(repo; delete_files = true)
            @test rep.n_duplicates == 1
            @test ispath(winner_loc)
        end

        # Polygon geometries (GSHHG style) contribute their exterior ring.
        poly = GeoInterface.Polygon([[(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 0.0)]])
        rings = TethysBathy._ring_from_geometry(poly, "poly", :poly)
        @test length(rings) == 1
        @test length(rings[1].lons) == 4

        # An unknown distance unit is an error, not kilometres.
        ring = coastline_ring([0, 1, 1, 0, 0.0], [0, 0, 1, 1, 0.0])
        @test_throws ArgumentError distance_to_coast(0.5, 0.5, [ring]; unit = :furlong)
    end

end
