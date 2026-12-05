module TethysShapefileExt

using Tethys
using Shapefile

function Tethys.Partitioning._load_shapefile_table(filepath::String)
    return Shapefile.Table(filepath)
end

end # module TethysShapefileExt
