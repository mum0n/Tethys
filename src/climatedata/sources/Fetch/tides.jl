using ZipFile

const TPXO9_ARCHIVE_URL =
    "https://zenodo.org/api/records/8074917/files/TPXO9_datafiles.zip/content"
const TPXO9_VELOCITY_MEMBER = "TPXO9_datafiles/u_tpxo9.v1.nc"

"""
    TPXO9CoverageError

Raised when the extracted TPXO9 file is a valid velocity product but does not span the
requested domain. Kept distinct from a structural error so the cached-file check can tell
"this file is wrong for this request" from "this file is not a usable cache".
"""
struct TPXO9CoverageError <: Exception
    msg::String
end

Base.showerror(io::IO, err::TPXO9CoverageError) = print(io, err.msg)

"""
    fetch_tpxo9_velocity(;
        output_path::AbstractString,
        lon_range = nothing,
        lat_range = nothing,
        force::Bool = false,
        verbose::Bool = true,
        backend::Symbol = :ncdatasets
    ) -> TethysDataset

Fetch the global TPXO9-Atlas velocity harmonics from the open Zenodo archive, returning the
loaded dataset.

This downloads the whole archive and extracts one member from it. That is deliberately
simple rather than clever: the archive is about 4.7 GB and the member 1.4 GB, and the two
cheaper approaches tried here — HTTP byte-range requests, and reconstructing a single-member
ZIP from the central directory — each traded a readable method for failure modes nobody
could interpret (`ZlibError: incorrect data check`) while saving ~3 GB of disk that was never
the scarce resource.

The archive is written beside the destination, inside the project rather than the OS temp
directory. It is removed once the member has been extracted and validated; if extraction or
validation fails it is kept for inspection, so retrying does not need the 4.7 GB again. The
member is written to `output_path.part` and moved into place only after it validates, so
`output_path` never holds a partial file. A cached file that fails structural validation is
discarded and rebuilt, which can cost a full download when the archive is already gone.

Two properties are checked rather than assumed, because a tidal atlas covering the wrong
region returns an empty box rather than an error, and the archive also contains regional
`*_remap*` members that look equivalent and are not:

- the extracted file carries the velocity harmonics the readers open. TPXO9-Atlas carries
  them in **two forms** — amplitude/phase (`ua`, `up`, `va`, `vp`, in cm/s and degrees GMT)
  and complex (`URe`, `UIm`, `VRe`, `VIm`, in m²/s, the depth-integrated transport) — and
  readers in TethysFlow and TethysDrift accept either representation:
  `read_tidal_velocity_harmonics` opens `ua`, while harmonic-synthesis paths open `URe`.
  Either form satisfies this check, and the returned dataset records which one was found in
  `attrs["velocity_harmonic_form"]`;
- its latitude and longitude axes actually span the requested domain, with longitudes
  compared on the 0..360 circle because the file uses that convention while a request
  may not.

`backend` is accepted for the package's uniform fetcher signature, but must be
`:ncdatasets`: the archived member is a NetCDF file and the declared cache path is a
`.nc` file, so writing it as another storage format would mislabel the result.
"""
function fetch_tpxo9_velocity(;
    output_path::AbstractString = joinpath("inputs", "tpxo9", "u_tpxo9.v1.nc"),
    lon_range::Union{Nothing, Tuple{Real, Real}} = nothing,
    lat_range::Union{Nothing, Tuple{Real, Real}} = nothing,
    force::Bool = false,
    verbose::Bool = true,
    backend::Symbol = :ncdatasets,
)
    backend === :ncdatasets || error(
        "fetch_tpxo9_velocity writes the NetCDF member $(TPXO9_VELOCITY_MEMBER) to " *
        "$(output_path); backend = $(repr(backend)) is not supported. Use :ncdatasets.")

    if is_cached(output_path) && !force
        try
            verbose && println("Tides: using cached store $(output_path)")
            return _validate_tpxo9_velocity(output_path; lon_range = lon_range,
                                            lat_range = lat_range, verbose = verbose)
        catch err
            # A regional file is valid but does not cover this request: refetching it
            # cannot help. A partial or unreadable extraction is not a cache at all.
            err isa TPXO9CoverageError && rethrow()
            verbose && @warn "Cached tidal file $(output_path) failed validation; " *
                             "discarding it and refetching." exception = err
            rm(output_path; recursive = true, force = true)
        end
    end
    is_cached(output_path) && rm(output_path; recursive = true, force = true)

    # Beside the destination, not in the OS temp directory, and with a `.zip` suffix so the
    # file carries what it is.
    archive = joinpath(dirname(output_path), splitext(basename(TPXO9_ARCHIVE_URL))[1] * ".zip")
    if isfile(archive) && force
        rm(archive; force = true)
    end

    if !isfile(archive)
        verbose && println("Tides: downloading the TPXO9 archive (about 4.7 GB) ...")
        # Parallel range requests, not `download_to_path`: this archive is 4.7 GB and the
        # server gives ~0.7 MB/s on one stream (~106 minutes), which exceeds the default
        # three-attempt retry budget before the first byte is wrong. Eight streams gave
        # ~4.4 MB/s (~17 minutes) on the same URL.
        download_ranges_parallel(TPXO9_ARCHIVE_URL, archive; verbose = verbose)
    end

    part = string(output_path, ".part")
    ispath(part) && rm(part; recursive = true, force = true)
    mkpath(dirname(output_path))

    published = false
    try
        io = open(archive)
        try
            r = ZipFile.Reader(io)
            try
                k = findfirst(f -> f.name == TPXO9_VELOCITY_MEMBER, r.files)
                k === nothing && error(
                    "The archive at $(TPXO9_ARCHIVE_URL) contains no " *
                    "$(TPXO9_VELOCITY_MEMBER). It holds: " *
                    "$(join([f.name for f in r.files], ", ")). Nothing has been written; " *
                    "the archive is kept at $(archive) for inspection.")
                t = @elapsed write(part, read(r.files[k]))
                verbose && println("Tides: extracted $(basename(output_path)) " *
                                   "($(filesize(part)) bytes) in $(round(t, digits = 1))s")
            finally
                close(r)
            end
        finally
            close(io)
        end

        # Validate before publishing and before the archive is deleted: a rejected
        # extraction is not a cache, and re-downloading 4.7 GB to rediscover the same
        # problem is the expensive way to learn it.
        ds = _validate_tpxo9_velocity(part; lon_range = lon_range, lat_range = lat_range,
                                      verbose = verbose, backend = :ncdatasets)
        _close_dataset(ds)
        mv(part, output_path; force = true)
        published = true
    finally
        if ispath(part)
            try
                rm(part; recursive = true, force = true)
            catch err
                verbose && @warn "Could not remove partial extraction $(part)" exception = err
            end
        end
        if published
            GC.gc()
            try
                rm(archive; force = true)
            catch err
                verbose && @warn "Could not immediately remove temporary archive " *
                                 "$(archive)" exception = err
            end
        end
    end

    return _validate_tpxo9_velocity(output_path; lon_range = lon_range,
                                    lat_range = lat_range, verbose = verbose)
end

"""
    _horizontal_coordinate_values(ds, axis_name::Symbol) -> Vector{Float64}

Every value of the coordinate variables naming a horizontal axis, in degrees,
deduplicated and sorted.

TPXO9-Atlas declares its grids as 2-D `lon_u`/`lat_u` and `lon_v`/`lat_v` variables rather
than 1-D `lon`/`lat` axes, so `axis(ds, :lon)` raises on the very product the coverage check
exists for. Names are matched on a `lon`/`longitude` (or `lat`/`latitude`) prefix in both
`ds.coords` and `ds.variables`.
"""
function _horizontal_coordinate_values(ds, axis_name::Symbol)
    prefix = axis_name === :lon ? "lon" :
             axis_name === :lat ? "lat" :
             error("Unsupported horizontal axis $(repr(axis_name)); expected :lon or :lat.")
    values = Float64[]
    for source in (ds.coords, ds.variables)
        for (name, var) in source
            n = lowercase(string(name))
            (startswith(n, prefix) || n == (axis_name === :lon ? "x" : "y")) || continue
            append!(values, vec(Float64.(var.data)))
        end
    end
    isempty(values) && error(
        "The tidal file has no $(axis_name) coordinate (looked for names beginning with " *
        "$(repr(prefix))). It has: $(sort(collect(keys(ds.variables)))).")
    unique!(values)
    sort!(values)
    return values
end

"""
    _longitude_gap(lons) -> (start, stop)

The largest uncovered arc of the longitude circle, in an unwrapped 0..360 frame
(`stop` may exceed 360).
"""
function _longitude_gap(lons::Vector{Float64})
    norm = sort!(unique!(mod.(lons, 360.0)))
    length(norm) >= 2 || return (norm[1], norm[1] + 360.0)
    best = (norm[end], norm[1] + 360.0)
    best_width = best[2] - best[1]
    for i in 1:length(norm)-1
        width = norm[i + 1] - norm[i]
        if width > best_width
            best = (norm[i], norm[i + 1])
            best_width = width
        end
    end
    return best
end

"""
    _longitude_covered(lons, range; tol = 1.0) -> Bool

Whether the file's longitudes span `range`, comparing both on the 0..360 circle.
"""
function _longitude_covered(lons::Vector{Float64}, range::Tuple{Real, Real};
                            tol::Real = 1.0)
    a, b = Float64(range[1]), Float64(range[2])
    lo, hi = _longitude_gap(lons)
    lo += tol
    hi -= tol
    hi <= lo && return true
    b - a >= 360.0 - tol && return false
    na, nb = mod(a, 360.0), mod(b, 360.0)
    pieces = na <= nb ? [(na, nb)] : [(na, 360.0), (0.0, nb)]
    for (p, q) in pieces, shift in (0.0, 360.0)
        q + shift > lo && p + shift < hi && return false
    end
    return true
end

"""
    _latitude_covered(lats, range; tol = 1.0) -> Bool

Whether the file's latitudes span `range`.
"""
function _latitude_covered(lats::Vector{Float64}, range::Tuple{Real, Real};
                           tol::Real = 1.0)
    lo, hi = extrema(lats)
    return Float64(range[1]) >= lo - tol && Float64(range[2]) <= hi + tol
end

"""
    _validate_tpxo9_velocity(path; lon_range, lat_range, verbose, backend = nothing) -> TethysDataset

Check the extracted file is the global velocity product and spans the requested domain.

`backend` is forwarded to `load_dataset`; it is needed when `path` has no extension the
backend registry recognises, such as the `.part` file validated before it is published.

The domain check exists because the archive also holds regional `*_remap*` members
(`h_tpxo9_remap3600x1800_sonett.nc` spans lon -30..30, lat -55..-10) and a tidal atlas
covering the wrong region yields an empty box rather than an error. Naming the actual
coverage is the difference between a wrong run and a failed one. Longitudes are compared
on the 0..360 circle, since TPXO9 stores them that way while a request may be -71..-53.

The velocity check accepts **either** harmonic form TPXO9-Atlas ships — amplitude/phase
(`ua`, `up`, `va`, `vp`, in cm/s and degrees GMT) or complex (`URe`, `UIm`, `VRe`, `VIm`,
in m²/s, the depth-integrated transport) — because they represent the same harmonic
information, supported across TethysFlow and TethysDrift readers:
`read_tidal_velocity_harmonics` reads `ua`, while harmonic-synthesis paths read `URe`.
The form found is recorded in `attrs["velocity_harmonic_form"]`.
"""
function _validate_tpxo9_velocity(path; lon_range = nothing, lat_range = nothing,
                                  verbose::Bool = true, backend = nothing)
    ds = load_dataset(path; backend = backend)
    try
        haskey(ds.variables, "con") || error(
            "$(basename(path)) has no `con` constituent list, so the tidal constituents " *
            "cannot be named. The TPXO9-Atlas velocity product carries one.")

        amp_phase = all(v -> haskey(ds.variables, v), ("ua", "up", "va", "vp"))
        complex_form = all(v -> haskey(ds.variables, v), ("URe", "UIm", "VRe", "VIm"))
        (amp_phase || complex_form) || error(
            "$(basename(path)) carries neither the amplitude/phase velocity harmonics " *
            "(ua, up, va, vp) nor the complex ones (URe, UIm, VRe, VIm). It has: " *
            "$(sort(collect(keys(ds.variables)))). Something other than the TPXO9-Atlas " *
            "velocity product was extracted.")

        forms = String[]
        amp_phase && push!(forms, "amplitude/phase")
        complex_form && push!(forms, "complex")
        ds.attrs["velocity_harmonic_form"] = join(forms, "+")
        verbose && println("Tides: velocity harmonics in ", join(forms, " and "), " form")

        if lat_range !== nothing
            lats = _horizontal_coordinate_values(ds, :lat)
            _latitude_covered(lats, lat_range) || throw(TPXO9CoverageError(
                "The tidal file covers latitude $(minimum(lats)):$(maximum(lats)) but " *
                "the requested domain is $(lat_range). A regional atlas must not be used " *
                "where a global one is required."))
        end
        if lon_range !== nothing
            lons = _horizontal_coordinate_values(ds, :lon)
            _longitude_covered(lons, lon_range) || throw(TPXO9CoverageError(
                "The tidal file covers longitude $(minimum(lons)):$(maximum(lons)) but " *
                "the requested domain is $(lon_range) (compared on the 0..360 circle)."))
        end
        return ds
    catch
        _close_dataset(ds)
        rethrow()
    end
end
