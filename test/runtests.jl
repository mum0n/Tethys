using Test
using DataFrames
using Tethys
using TethysClimateData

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

    @testset "Bathymetry grid access" begin
        mktempdir() do tmp
            bathy_mat = [-50.0 -60.0 -70.0; -60.0 -80.0 -60.0; -70.0 -60.0 -50.0]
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
        end
    end
end
