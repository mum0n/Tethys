"""
    lakehouse.jl

Lakehouse storage organization and high-level helpers for Tethys.jl.

The medallion tier layout (`<root>/<tier>/<key>.<ext>`) and the `LakehouseTier`
enum that backed it were removed: they never matched the real on-disk layout
(`projects/lakehouse/<Project>/...`) and had no callers. Tiering is now expressed
directly as the `:tier` field on `DatasetEntry`, using the same
raw/discretized/modelled vocabulary as the manifest, and the registry is the single
source of truth.

What remains here is the one lakehouse helper with no equivalent elsewhere:
`compute_lakehouse_checksum`.
"""
module LakehouseModule

using ..Tethys.Types
using SHA

export compute_lakehouse_checksum

"""
    compute_lakehouse_checksum(path::String) -> String

Compute a SHA-256 digest of a local file or directory (e.g. a Zarr store).

The digest depends only on content and relative names, not on filesystem order:
directory entries are sorted by their relative path, separators are normalized to
`/`, and every path and content block is length-prefixed before hashing, so two
different trees cannot collide by concatenation. A schema header (v1) is included
so that future framing changes produce a different digest even for identical
content. Empty directories do not contribute. Returns `""` for a missing path.

The single-file digest is deliberately not the bare content hash returned by
`file_digest` in manifest.jl: it carries the schema header and a `FILE` tag, so a
file can never collide with a directory and the schema version is part of the
digest. `file_digest` is the bare SHA-256 used for provenance records.
"""
function compute_lakehouse_checksum(path::String)::String
    ispath(path) || return ""
    ctx = SHA.SHA2_256_CTX()
    # Schema header v1
    SHA.update!(ctx, codeunits("LAKEHOUSE_CHECKSUM_V1\n"))
    if isfile(path)
        SHA.update!(ctx, codeunits("FILE\n"))
        _update_checksum_content!(ctx, path)
    elseif isdir(path)
        entries = String[]
        for (root, _, files) in walkdir(path)
            for file in files
                rel = replace(relpath(joinpath(root, file), path), '\\' => '/')
                push!(entries, rel)
            end
        end
        sort!(entries)
        for rel in entries
            fpath = joinpath(path, split(rel, '/')...)
            SHA.update!(ctx, codeunits("PATH $(ncodeunits(rel))\n"))
            SHA.update!(ctx, codeunits(rel))
            _update_checksum_content!(ctx, fpath)
        end
    end
    return bytes2hex(SHA.digest!(ctx))
end

function _update_checksum_content!(ctx, path::String)
    SHA.update!(ctx, codeunits("CONTENT $(filesize(path))\n"))
    open(path, "r") do io
        buf = Vector{UInt8}(undef, 1 << 20)
        while !eof(io)
            n = readbytes!(io, buf)
            n == 0 && break
            SHA.update!(ctx, view(buf, 1:n))
        end
    end
    return nothing
end

end # module LakehouseModule
