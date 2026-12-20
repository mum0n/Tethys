# ==============================================================================
# woa23.jl -- WOA23 climatology fetch, load, and interpolator operations
# Fetches temperature, salinity, oxygen, and nutrients from NOAA NCEI.
# ==============================================================================

using NCDatasets
using Downloads
import Interpolations: interpolate, extrapolate, Gridded, Linear, Flat
using Statistics

"""
    ModelledFallback(f, label)

A callable stand-in for a measured field that could not be obtained. `f` has the
interpolator signature `(lon, lat, z)`, `label` names what it replaces and in which units,
and `modelled` is always true, so a caller can tell a model from a measurement without
inspecting the values.
"""
struct ModelledFallback
    f::Function
    label::String
    modelled::Bool
end
ModelledFallback(f::Function, label::AbstractString) = ModelledFallback(f, String(label), true)
(m::ModelledFallback)(lon, lat, z) = m.f(lon, lat, z)

"""
    _dds_dimensions(dds, varname) -> Vector{String}

Dimension names of `varname`, in declaration order, from an OPeNDAP DDS header.
"""
function _dds_dimensions(dds::AbstractString, varname::AbstractString)
    for line in split(dds, '\n')
        m = match(Regex("\\b$(varname)\\["), line)
        m === nothing && continue
        return [String(d.captures[1]) for d in eachmatch(r"(\w+)\s*=", line[m.offset:end])]
    end
    error("OPeNDAP DDS declares no variable $(repr(varname)). Header:\n$(dds)")
end

"""
    _dds_dimension_size(dds, dimname) -> Int

Size of a coordinate declaration (`Float64 depth[depth = 102];`) in an OPeNDAP DDS
header. The declaration is matched explicitly, so a variable's own `[depth = n]` slice
cannot be mistaken for it.
"""
function _dds_dimension_size(dds::AbstractString, dimname::AbstractString)
    m = match(Regex("\\b$(dimname)\\s*\\[\\s*$(dimname)\\s*=\\s*(\\d+)\\s*\\]"), dds)
    m === nothing && error("OPeNDAP DDS declares no $(dimname) coordinate. Header:\n$(dds)")
    return parse(Int, m.captures[1])
end

"""
    _opendap_constraint(dds, varname, windows) -> String

The OPeNDAP constraint for `varname`, with one slice per dimension in the order the DDS
declares them, followed by the coordinate projections the subset needs.
"""
function _opendap_constraint(dds::AbstractString, varname::AbstractString, windows)
    dims = _dds_dimensions(dds, varname)
    function window(dim)
        key = Symbol(dim)
        key in keys(windows) || error(
            "OPeNDAP variable $(repr(varname)) has dimension $(repr(dim)), which has no " *
            "requested window. Known windows: $(sort(string.(keys(windows)))).")
        return getproperty(windows, key)
    end
    parts = String[varname * join(window.(dims))]
    for coord in ("lon", "lat", "depth", "time")
        occursin(Regex("\\b$(coord)\\s*\\["), dds) && push!(parts, coord * window(coord))
    end
    return join(parts, ",")
end

"""
    _record_woa_source!(ds, url, month, lon_range, lat_range) -> ds

Record what was actually fetched on the store's attributes: the URL, the month and the
requested window, plus the source resolution read from the coordinates. The store name
is a stable cache key and does not encode the resolution (oxygen is 1.00 degree), so this
attribute is the record of the grid the values are on.
"""
function _record_woa_source!(ds, url::AbstractString, month::Integer, lon_range, lat_range)
    lons, _ = axis(ds, :lon)
    lats, _ = axis(ds, :lat)
    res_lon = length(lons) > 1 ? abs(lons[2] - lons[1]) : 0.0
    res_lat = length(lats) > 1 ? abs(lats[2] - lats[1]) : 0.0
    ds.attrs["source_url"] = String(url)
    ds.attrs["source_resolution_deg"] = res_lon == res_lat ? res_lon : [res_lon, res_lat]
    ds.attrs["requested_lon_range"] = [Float64(lon_range[1]), Float64(lon_range[2])]
    ds.attrs["requested_lat_range"] = [Float64(lat_range[1]), Float64(lat_range[2])]
    ds.attrs["month"] = Int(month)
    return ds
end

"""
    _woa_store_matches(filepath, varname, lon_range, lat_range) -> Bool

Whether a cached WOA23 store is usable for the request: it holds `varname`, the
variable's declared axes agree with the coordinate lengths, and its lon/lat coverage
contains the requested window (to half a source cell). A store from a smaller window,
or one written with mislabelled dimensions, is rejected so the caller refetches rather
than reading the wrong subset.
"""
function _woa_store_matches(filepath::AbstractString, varname::AbstractString,
                           lon_range, lat_range)
    try
        ds = load_dataset(filepath)
        haskey(ds.variables, varname) || return false
        lons, _ = axis(ds, :lon)
        lats, _ = axis(ds, :lat)
        deps, _ = axis(ds, :depth)
        (isempty(lons) || isempty(lats) || isempty(deps)) && return false
        ga = ds.variables[varname]
        expected = Dict(:lon => length(lons), :lat => length(lats),
                        :depth => length(deps))
        for (k, d) in enumerate(ga.dims)
            name = standardize_dimension_name(d.name)
            if haskey(expected, name) && size(ga.data, k) != expected[name]
                return false
            end
        end
        dlon = length(lons) > 1 ? abs(lons[2] - lons[1]) : 0.0
        dlat = length(lats) > 1 ? abs(lats[2] - lats[1]) : 0.0
        lon_lo, lon_hi = minmax(Float64(lon_range[1]), Float64(lon_range[2]))
        lat_lo, lat_hi = minmax(Float64(lat_range[1]), Float64(lat_range[2]))
        return minimum(lons) <= lon_lo + 0.5 * dlon &&
               maximum(lons) >= lon_hi - 0.5 * dlon &&
               minimum(lats) <= lat_lo + 0.5 * dlat &&
               maximum(lats) >= lat_hi - 0.5 * dlat
    catch
        return false
    end
end

"""
    fetch_woa23(; lon_range = (-71.0, -53.0), lat_range = (40.0, 48.5), month = 0,
                output_dir = "inputs", include_o2 = true, backend = :zarr,
                verbose = true, strict = true, force = false) -> NamedTuple

Fetch WOA23 temperature, salinity, and oxygen climatology as TethysDatasets, and return
interpolators for them plus the modelled biogeochemical stand-ins.

# Arguments
- `lon_range`, `lat_range`: Longitude and latitude bounds. A reversed pair is normalized
  with `minmax`; a range that does not overlap the WOA23 grid is an error.
- `month`: `0` for the annual mean, `1`-`12` for a month. Any other value is an error.
- `output_dir`: Directory the per-variable stores are written to.
- `output_path`: The canonical spelling of `output_dir` used by the other fetchers.
  WOA23 writes one store per variable into a directory, so only the directory part is
  used and the basename is discarded. Passing both `output_dir` and `output_path` is an
  error rather than a silent preference for one.
- `include_o2`: Fetch and load oxygen. When false the oxygen store is neither fetched
  nor read, and `oxygen_fn` is a labelled modelled fallback.
- `backend`: Storage backend (`:zarr`, `:netcdf`).
- `verbose`: Print progress messages.
- `strict`: Error when a requested measured source cannot be obtained instead of
  substituting a modelled value. Modelled stand-ins that are always returned
  (nutrients, oxygen saturation) are wrapped in `ModelledFallback` whatever `strict`
  is, so a caller can tell them from measurements.
- `force`: Rebuild a store even when it is cached, overwriting it.

# Source preference
Each variable is tried in this order:
- temperature and salinity: the NCEI static 0.25-degree file, then the 1.00-degree
  file, then the OPeNDAP mirrors at NCEI, UCAR, Rutgers, and NODC, in that order;
- oxygen: the NCEI static 1.00-degree file, then the 5.00-degree file, then the NCEI
  OPeNDAP endpoint.

The store names are a stable cache key (`woa23_<var>_<mm>_0.25deg.zarr`), not a claim
about the grid: oxygen is published at 1.00 degree (5.00 as a fallback). The resolution
actually fetched is recorded in each store's attributes.

# Interpolator behaviour
Interpolators are trilinear on `(lon, lat, z)`, with `z` negative up (metres, 0 at the
surface). Outside the fetched window they hold the nearest edge value
(`Interpolations.Flat`), horizontally and vertically: there is no extrapolation beyond
the last valid cell.

# Returns
NamedTuple with store paths and callable fields. Measured fields are plain functions;
modelled stand-ins are `ModelledFallback` callables carrying `label` and `modelled`.
"""
function fetch_woa23(;
    lon_range::Tuple{Real, Real} = (-71.0, -53.0),
    lat_range::Tuple{Real, Real} = (40.0, 48.5),
    month::Int = 0,
    output_dir::AbstractString = "inputs",
    # `output_path` is the name every other fetcher in the package uses for its
    # destination; WOA23 writes a store per variable into a directory instead. Both spellings
    # are accepted so the canonical keyword set holds, and passing both is an error rather
    # than a silent preference for one.
    output_path::Union{Nothing, AbstractString} = nothing,
    include_o2::Bool = true,
    backend::Symbol = :zarr,
    verbose::Bool = true,
    strict::Bool = true,
    force::Bool = false
)
    if output_path !== nothing
        output_dir === "inputs" || error("Both output_dir and output_path were given to " *
                                         "fetch_woa23. Pass one: output_path is accepted as " *
                                         "the canonical spelling of output_dir.")
        output_dir = dirname(output_path)
    end
    mkpath(output_dir)
    0 <= month <= 12 || error(
        "month must be 0 (annual mean) or 1..12, got $(month).")
    month_str = lpad(string(month), 2, '0')

    # Normalize and validate the request once, up front: a reversed pair is the same
    # window, and a window that misses the grid must fail before any download rather
    # than after one (or silently become an empty subset).
    function checked_ranges()
        lon_lo, lon_hi = minmax(Float64(lon_range[1]), Float64(lon_range[2]))
        lat_lo, lat_hi = minmax(Float64(lat_range[1]), Float64(lat_range[2]))
        all(isfinite, (lon_lo, lon_hi, lat_lo, lat_hi)) ||
            error("lon_range and lat_range must be finite, got $(lon_range) and $(lat_range).")
        (lon_hi < -180.0 || lon_lo > 180.0) && error(
            "Longitude range $(lon_range) does not overlap the WOA23 grid [-180, 180].")
        (lat_hi < -90.0 || lat_lo > 90.0) && error(
            "Latitude range $(lat_range) does not overlap the WOA23 grid [-90, 90].")
        return lon_lo, lon_hi, lat_lo, lat_hi
    end
    checked_ranges()

    # WOA23 provides 0.25 deg (1441x721) and 1.00 deg (361x181) grids. The index maxima
    # are the last valid OPeNDAP indices, so 0:lon_max spans the whole axis.
    function grid_indices(res_deg)
        lon_max = round(Int, 360.0 / res_deg)
        lat_max = round(Int, 180.0 / res_deg)
        lon_lo, lon_hi, lat_lo, lat_hi = checked_ranges()
        # A partially overlapping request is clipped to the grid; a request with no
        # overlap raised above rather than being silently clamped into a corner.
        i_lo = clamp(round(Int, (lon_lo + 180.0) / res_deg), 0, lon_max)
        i_hi = clamp(round(Int, (lon_hi + 180.0) / res_deg), 0, lon_max)
        j_lo = clamp(round(Int, (lat_lo + 90.0) / res_deg), 0, lat_max)
        j_hi = clamp(round(Int, (lat_hi + 90.0) / res_deg), 0, lat_max)
        return i_lo, i_hi, j_lo, j_hi
    end

    # OPeNDAP windows: one slice per coordinate, all on the same grid. The depth window
    # is the file's own level count (read from its DDS header), never a hard-coded 102.
    function opendap_windows(; res_deg = 0.25, n_depth::Integer, n_time::Integer = 1)
        n_depth >= 1 || error("WOA23 depth axis is empty; nothing to request.")
        n_time >= 1 || error("WOA23 time axis is empty; nothing to request.")
        i_lo, i_hi, j_lo, j_hi = grid_indices(res_deg)
        (lon = "[$(i_lo):1:$(i_hi)]", lat = "[$(j_lo):1:$(j_hi)]",
         depth = "[0:1:$(n_depth - 1)]", time = "[0:1:0]")
    end

    # The source declares its dimensions in a DDS header; read it once per OPeNDAP
    # candidate, then build the 4D constraint from that declaration rather than from an
    # assumed order. This is also how the depth window is bounded by the file's levels.
    function opendap_candidate(base_url, varname, res_deg)
        return () -> begin
            scratch_dds = joinpath(output_dir, ".woa23-$(varname)-$(month_str).dds")
            try
                download_to_path(base_url * ".dds", scratch_dds;
                                 verbose = false, retries = 2)
                dds = read(scratch_dds, String)
                n_depth = _dds_dimension_size(dds, "depth")
                n_time = _dds_dimension_size(dds, "time")
                win = opendap_windows(; res_deg = res_deg, n_depth = n_depth,
                                      n_time = n_time)
                return base_url * "?" * _opendap_constraint(dds, varname, win)
            finally
                rm(scratch_dds, force = true)
            end
        end
    end

    function woa_url_candidates(variable_letter, varname)
        sub_dir = if variable_letter == "t"
            "temperature"
        elseif variable_letter == "s"
            "salinity"
        elseif variable_letter in ["o", "O", "A"]
            "oxygen"
        else
            "nutrients"
        end

            # A candidate is either a URL or a zero-argument closure resolving one. The
            # OPeNDAP entries are closures because their constraint depends on the DDS
            # header, which is only worth requesting once the static files have failed.
            urls = Any[]
            if variable_letter in ["o", "O", "A"]
                # Oxygen is published at 1.00 and 5.00 degree only, so its subset window is
                # built on the 1.00 grid - the grid the URL names, not the 0.25 one.
                push!(urls, "https://www.ncei.noaa.gov/data/oceans/woa/WOA23/DATA/oxygen/netcdf/all/1.00/woa23_all_o$(month_str)_01.nc")
                push!(urls, "https://www.ncei.noaa.gov/data/oceans/woa/WOA23/DATA/oxygen/netcdf/all/5.00/woa23_all_o$(month_str)_05.nc")
                push!(urls, opendap_candidate(
                    "https://www.ncei.noaa.gov/thredds/dodsC/ncei/woa/oxygen/netcdf/all/1.00/woa23_all_o$(month_str)_01.nc",
                    varname, 1.00))
            else
            base_fn_25 = "woa23_A5B4_$(variable_letter)$(month_str)_04.nc"
            base_fn_1  = "woa23_A5B4_$(variable_letter)$(month_str)_01.nc"
            path_25 = "$(sub_dir)/netcdf/A5B4/0.25"
            path_1  = "$(sub_dir)/netcdf/A5B4/1.00"
            static_base = "https://www.ncei.noaa.gov/data/oceans/woa/WOA23/DATA"

            push!(urls, "$(static_base)/$(path_25)/$(base_fn_25)")
            push!(urls, "$(static_base)/$(path_1)/$(base_fn_1)")

            for thredds in ("https://www.ncei.noaa.gov/thredds/dodsC/ncei/woa",
                            "https://thredds.ucar.edu/thredds/dodsC/ncei/woa",
                            "https://tds.marine.rutgers.edu/thredds/dodsC/ncei/woa",
                            "https://data.nodc.noaa.gov/thredds/dodsC/ncei/woa")
                push!(urls, opendap_candidate("$(thredds)/$(path_25)/$(base_fn_25)",
                                              varname, 0.25))
            end
        end
        urls
    end

    # The names are a stable cache key, not a resolution claim: oxygen is fetched at
    # 1.00 degree (5.00 as fallback) even though the name says 0.25deg. The resolution
    # actually used is written into each store's attributes by `_record_woa_source!`.
    t_file = joinpath(output_dir, "woa23_temperature_$(month_str)_0.25deg.zarr")
    s_file = joinpath(output_dir, "woa23_salinity_$(month_str)_0.25deg.zarr")
    o_file = joinpath(output_dir, "woa23_oxygen_$(month_str)_0.25deg.zarr")

    # `include_o2 = false` has to be checked *before* the destructure: pulling
    # `(a, b, c)` out of `nothing` calls `iterate(::Nothing)`, which made the guard below
    # unreachable and `include_o2 = false` an immediate error rather than a smaller fetch.
    for entry in (
        ("t", "t_an", t_file),
        ("s", "s_an", s_file),
        (include_o2 ? ("o", "o_an", o_file) : nothing),
    )
        isnothing(entry) && continue
        (variable_letter, varname, out_path) = entry
        # `force` is honoured here, not merely accepted: without it `fetch_input(key; force
        # = true)` silently returned a store it was asked to rebuild, because the adapter
        # passes `force` straight through and this signature had nowhere to put it.
        if is_cached(out_path) && !force
            if _woa_store_matches(out_path, varname, lon_range, lat_range)
                verbose && println("WOA23: using cached store $(out_path)")
                continue
            end
            verbose && println("WOA23: cached store $(out_path) does not cover the " *
                               "requested window $(lon_range) x $(lat_range); refetching.")
        end
        downloaded = false
        failure = ""
        for candidate in woa_url_candidates(variable_letter, varname)
            try
                url = candidate isa AbstractString ? candidate : candidate()
                verbose && println("Fetching WOA23 from:\n  $(url[1:min(80, length(url))])...")
                # Scratch beside the destination on purpose: a WOA23 file is hundreds of
                # MB and must not land in the OS temp directory.
                scratch = joinpath(output_dir, ".woa23-$(variable_letter)$(month_str).nc")
                download_to_path(url, scratch; verbose = verbose)
                ds = load_dataset(scratch; backend = :ncdatasets)
                _record_woa_source!(ds, url, month, lon_range, lat_range)
                # `overwrite = true` because reaching here means either `force` or a cache
                # that does not cover the request: the destination is known to be replaced.
                save_dataset(out_path, ds; backend = backend, overwrite = true)
                rm(scratch, force = true)
                verbose && println("  -> Saved to $(out_path)")
                downloaded = true
                break
            catch err
                failure = first(split(sprint(showerror, err), "\n"))
                verbose && println("  -> Mirror unsuccessful: $(failure)")
            end
        end
        if !downloaded
            strict && error("All WOA23 attempts failed for $(varname) (last error: $(failure)). " *
                            "No synthetic values were substituted: pass strict=false to fall " *
                            "back to a modelled climatology, and the fallback will be labelled " *
                            "in the interpolator it returns.")
            @warn "All WOA23 download attempts failed for $(varname); " *
                  "using a modelled fallback because strict=false."
        end
    end

    # Build interpolators
    function make_woa_interpolator(filepath, varname, fallback_val)
        if !is_cached(filepath) ||
           !_woa_store_matches(filepath, varname, lon_range, lat_range)
            verbose && println("WOA23: no usable store at $(filepath) -- using physical fallback.")
            return if fallback_val isa ModelledFallback
                fallback_val
            elseif fallback_val isa Function
                ModelledFallback(fallback_val, "modelled fallback for $(varname)")
            else
                ModelledFallback((lon, lat, z) -> Float64(fallback_val),
                                 "modelled fallback for $(varname)")
            end
        end

        ds = load_dataset(filepath)
        # Name the variable rather than take the first one the store happens to hold. The
        # fallback read whatever `first(keys(...))` returned, which on a store holding
        # `grid_mapping` (a 0-D scalar) is not a field at all, and the failure surfaced much
        # later as "Dimension :lon not found" with no sign it came from a wrong variable.
        haskey(ds.variables, varname) || error(
            "Store $(basename(filepath)) has no variable $(repr(varname)). It holds: " *
            "$(sort(collect(keys(ds.variables)))). Pass a store written with that " *
            "variable, or name one it has.")
        ga = ds.variables[varname]

        # One accessor for all three axes: a file that spells them differently (lev,
        # longitude) is read the same way, and a missing axis reports which one. `axis`
        # returns (values, dimension), so the whole record is kept.
        lons, lon_dim = axis(ds, :lon)
        lats, lat_dim = axis(ds, :lat)
        deps, dep_dim = axis(ds, :depth)

        # WOA depth is positive-down; the interpolators take negative-up z (0 at the
        # surface, negative below), which is also what the fallbacks and the Flat
        # extrapolation assume.
        deps_down, _ = to_positive_down(deps)
        deps_neg = -deps_down

        # Orientation comes from the variable's own dimensions, not from position: a file
        # that stores (lat, lon, depth) is permuted into (lon, lat, depth) here, so the
        # per-axis sorts below reorder the axis they name rather than a fixed slot.
        (p_lon, p_lat, p_dep) = dim_permutation(ga.dims, :lon, :lat, :depth)
        if map(s -> size(ga.data, s), (p_lon, p_lat, p_dep)) !=
           (length(lons), length(lats), length(deps_neg))
            error("Variable $(repr(varname)) is $(size(ga.data)) with dims " *
                  "$([standardize_dimension_name(d.name) for d in ga.dims]), which does not " *
                  "match (lon=$(length(lons)), lat=$(length(lats)), depth=$(length(deps_neg))).")
        end

        # WOA23 carries a singleton `time` axis alongside the three the interpolator wants.
        # Order the data (lon, lat, depth, everything-else) from its own dimensions, take
        # step 1 of each extra axis, and drop them: permuting straight to a 3-element
        # permutation on a 4-D array is an error, and assuming time is the last slot was the
        # bug this replaces.
        extra = [standardize_dimension_name(d.name) for d in ga.dims
                 if standardize_dimension_name(d.name) ∉ (:lon, :lat, :depth)]
        perm = dim_permutation(ga.dims, :lon, :lat, :depth, extra...)
        ordered = permutedims(ga.data, perm)
        sel = ntuple(i -> i <= 3 ? (:) : 1, ndims(ordered))
        # Materialised on purpose: `_repair_woa_field!` mutates the field in place below, and
        # neither `dropdims` nor in-place writes exist on the lazy array a Zarr store hands
        # back. `collect` before `reshape` because reshaping a lazy disk array keeps it lazy.
        field_3d = reshape(collect(view(ordered, sel...)), size(ordered)[1:3])

        # Ensure sorting, permuting the data with each axis so the values a coordinate
        # names travel with it. Earlier this wrote `field_3d[:, :, p]`, which assumed
        # depth was the third slot regardless of what the file declared.
        if !issorted(lons)
            p = sortperm(lons); lons = lons[p]; field_3d = field_3d[p, :, :]
        end
        if !issorted(lats)
            p = sortperm(lats); lats = lats[p]; field_3d = field_3d[:, p, :]
        end
        if !issorted(deps_neg)
            p = sortperm(deps_neg); deps_neg = deps_neg[p]; field_3d = field_3d[:, :, p]
        end

        n_lon, n_lat, n_dep = size(field_3d)

        # Repair NaN cells (land masking, etc.)
        n_gap, n_landcol = _repair_woa_field!(field_3d)
        if verbose && (n_gap > 0 || n_landcol > 0)
            println("WOA23: repaired $(n_gap) masked level(s); left $(n_landcol) " *
                    "all-NaN column(s) (land) as NaN.")
        end

        # Degenerate singleton axes are expanded or sliced so Interpolations.jl
        # can handle both standard 3D grids and single-cell degenerate test fixtures.
        # When an axis has length > 1, Interpolations.scale/interpolate with
        # Gridded(Linear()) provides standard trilinear interpolation.
        function _axis_grid(coords::Vector{Float64})
            if length(coords) == 1
                return [coords[1] - 0.5, coords[1] + 0.5], true
            end
            return coords, false
        end

        grid_lons, lon_deg = _axis_grid(lons)
        grid_lats, lat_deg = _axis_grid(lats)
        grid_deps, dep_deg = _axis_grid(deps_neg)

        expanded_data = field_3d
        if lon_deg
            expanded_data = cat(expanded_data, expanded_data; dims = 1)
        end
        if lat_deg
            expanded_data = cat(expanded_data, expanded_data; dims = 2)
        end
        if dep_deg
            expanded_data = cat(expanded_data, expanded_data; dims = 3)
        end

        itp = extrapolate(
            interpolate((grid_lons, grid_lats, grid_deps), expanded_data,
                        Gridded(Linear())),
            Flat()
        )

        woa_interp(lon, lat, z) = Float64(itp(Float64(lon), Float64(lat), Float64(z)))
        return woa_interp
    end

    # Physical fallbacks for Northwest Atlantic shelf. Oxygen is in ml/L, the unit of
    # WOA23's `o_an` (no umol/kg conversion is applied; see the manifest note).
    t_fallback(lon, lat, z) = z > -20.0 ? 14.0 : (z > -80.0 ? 2.0 : 8.0)
    s_fallback(lon, lat, z) = 31.5 + 3.0 * (1.0 - exp(-abs(Float64(z)) / 150.0))
    o2_fallback(lon, lat, z) = 6.5 - 4.5 * (1.0 - exp(-abs(Float64(z)) / 150.0))
    o2_sat_fallback(lon, lat, z) = 98.0 - 28.0 * (1.0 - exp(-abs(Float64(z)) / 150.0))

    t_fn = make_woa_interpolator(t_file, "t_an", t_fallback)
    s_fn = make_woa_interpolator(s_file, "s_an", s_fallback)
    # `include_o2 = false` means the oxygen store is not read, even when one is cached:
    # the caller asked for a smaller product, so the flag is honoured here as well as in
    # the fetch loop.
    o_fn = include_o2 ?
        make_woa_interpolator(o_file, "o_an", o2_fallback) :
        ModelledFallback(o2_fallback,
                         "modelled dissolved oxygen (ml/L); include_o2=false")

    return (
        temperature_file = t_file,
        salinity_file    = s_file,
        oxygen_file      = include_o2 ? o_file : nothing,
        temperature_fn   = t_fn,
        salinity_fn      = s_fn,
        oxygen_fn        = o_fn,
        oxygen_sat_fn    = ModelledFallback(
            o2_sat_fallback,
            "modelled oxygen saturation (percent); no WOA23 saturation product is fetched"),
        nitrate_fn       = ModelledFallback(
            (lon, lat, z) -> 2.0 + 18.0 * (1.0 - exp(-abs(Float64(z)) / 100.0)),
            "modelled nitrate (umol/kg); WOA23 nutrients are not fetched"),
        phosphate_fn     = ModelledFallback(
            (lon, lat, z) -> 0.3 + 1.2 * (1.0 - exp(-abs(Float64(z)) / 100.0)),
            "modelled phosphate (umol/kg); WOA23 nutrients are not fetched"),
        silicate_fn      = ModelledFallback(
            (lon, lat, z) -> 4.0 + 22.0 * (1.0 - exp(-abs(Float64(z)) / 120.0)),
            "modelled silicate (umol/kg); WOA23 nutrients are not fetched"),
        aou_fn           = ModelledFallback(
            (lon, lat, z) -> 10.0 + 90.0 * (1.0 - exp(-abs(Float64(z)) / 150.0)),
            "modelled apparent oxygen utilisation (umol/kg); not a WOA23 product")
    )
end

"""
    _repair_woa_field!(field_3d::Array{<:AbstractFloat,3}) -> (n_gap, n_empty)

Fill NaN cells in a WOA field by copying from the nearest valid level in each column.
Land cells that are NaN at every level are left alone; a partially masked column is
filled outwards from its first and last valid values, which keeps the shelf-break from
reading as missing data.
"""
function _repair_woa_field!(field_3d)
    n_lon, n_lat, n_dep = size(field_3d)
    n_gap = 0
    n_empty = 0

    for j in 1:n_lat, i in 1:n_lon
        valid = findall(k -> !isnan(field_3d[i, j, k]), 1:n_dep)
        # A column with no valid level is land (or wholly unsampled): it stays NaN, which
        # is what the docstring promises and what keeps a sea floor from appearing there.
        isempty(valid) && (n_empty += 1; continue)

        first_v, last_v = first(valid), last(valid)
        for k in 1:n_dep
            isnan(field_3d[i, j, k]) || continue
            if k < first_v
                field_3d[i, j, k] = field_3d[i, j, first_v]
            elseif k > last_v
                field_3d[i, j, k] = field_3d[i, j, last_v]
            else
                lo = last(valid[kk] for kk in eachindex(valid) if valid[kk] < k)
                hi = first(valid[kk] for kk in eachindex(valid) if valid[kk] > k)
                w = (k - lo) / (hi - lo)
                field_3d[i, j, k] =
                    field_3d[i, j, lo] * (1 - w) + field_3d[i, j, hi] * w
            end
            n_gap += 1
        end
    end

    return (n_gap, n_empty)
end

"""
    load_woa23_interpolators(; lon_range, lat_range, month=0, output_dir="inputs") -> NamedTuple

Load or fetch WOA23 and return interpolator functions.
"""
function load_woa23_interpolators(;
    lon_range = (-71.0, -53.0),
    lat_range = (40.0, 48.5),
    month::Int = 0,
    output_dir::AbstractString = "inputs",
    kwargs...
)
    return fetch_woa23(;
        lon_range = lon_range,
        lat_range = lat_range,
        month = month,
        output_dir = output_dir,
        kwargs...
    )
end
