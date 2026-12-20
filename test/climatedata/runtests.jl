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
            dirname(dirname(pathof(TethysClimateData))), "default_storage.toml")) ||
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
end
