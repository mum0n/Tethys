"""
    lakehouse.jl

Lakehouse storage organization and high-level helpers for Tethys.jl.

The medallion tier layout (`<root>/<tier>/<key>.<ext>`) and the `LakehouseTier`
enum that backed it were removed: they never matched the real on-disk layout
(`projects/lakehouse/<Project>/...`) and had no callers. Tiering is now expressed
directly as the `:tier` field on `DatasetEntry` (`:raw`, `:processed`, `:derived`)
and the registry is the single source of truth.

What remains here is the one lakehouse helper with no equivalent elsewhere:
`compute_lakehouse_checksum`.
"""
module LakehouseModule

using Tethys.Types
using SHA

export compute_lakehouse_checksum

"""
    compute_lakehouse_checksum(path::String) -> String

Compute SHA-256 digest of a local file or directory (e.g. a Zarr store).

The digest includes a schema header (v1) so that future schema changes produce a
different digest even for identical file content. Returns `""` for a missing path.
"""
function compute_lakehouse_checksum(path::String)::String
    ispath(path) || return ""
    ctx = SHA.SHA2_256_CTX()
    # Schema header v1
    SHA.update!(ctx, Vector{UInt8}("LAKEHOUSE_CHECKSUM_V1\n"))
    if isfile(path)
        SHA.update!(ctx, Vector{UInt8}("FILE\n"))
        open(path, "r") do io
            while !eof(io)
                SHA.update!(ctx, read(io, 65536))
            end
        end
    elseif isdir(path)
        # Aggregate hash over sorted constituent files
        for (root, _, files) in walkdir(path)
            for file in sort(files)
                fpath = joinpath(root, file)
                rel = relpath(fpath, path)
                SHA.update!(ctx, Vector{UInt8}(rel))
                open(fpath, "r") do io
                    while !eof(io)
                        SHA.update!(ctx, read(io, 65536))
                    end
                end
            end
        end
    end
    return bytes2hex(SHA.digest!(ctx))
end

end # module LakehouseModule
