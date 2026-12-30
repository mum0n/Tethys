# ==============================================================================
# boundary.jl -- Boundary hydrography fetch and interpolator construction
# Supports WOA23, GLORYS12v1 (Copernicus), HYCOM for sponge boundary conditions.
# ==============================================================================

using NCDatasets
import Interpolations: interpolate, extrapolate, Gridded, Linear, Flat
using Statistics

# Years spanned by the GLORYS12V1 reanalysis (`cmems_mod_glo_phy_my_0.083deg_P1M-m`).
# As of 2026-12, the monthly dataset runs through 2026-10-01 (406 months).
const GLORYS_MIN_YEAR = 1993
const GLORYS_MAX_YEAR = 2026
const GLORYS_LATEST_MONTH = Date(2026, 10, 1)

"""
    _central_glorys_subset(lon, lat; year = nothing, dir = nothing) -> Union{String, Nothing}

The GLORYS12V1 boundary subset already assimilated in the central store, when one covers the
requested box and, if `year` is given, every month of that year, else `nothing`. `dir`
defaults to the `glorys` directory of the central store and is a keyword so a test can pass
a fixture directory without redirecting the store.

The store is searched because the per-domain cache path in `input_dir` is not where the
archive is kept: a subset downloaded once sits under the source's own directory, and looking
for it only by its per-domain name re-downloads what is on disk. Coverage is checked rather
than assumed, because a subset cut to a smaller box - or to another year - returns an empty
sponge instead of an error, which is the failure that looks like a successful run.

Latitude and longitude axes are read by name in either spelling - `longitude`/`latitude`,
the Copernicus convention - so a NetCDF using the other one is still measured rather than
skipped. A year-specific request additionally requires a readable time axis holding all
twelve calendar months of that year.
"""
function _central_glorys_subset(lon::Tuple{Float64, Float64}, lat::Tuple{Float64, Float64};
                                year::Union{Nothing, Integer} = nothing,
                                dir::AbstractString = joinpath(store_root(), "glorys"))
    isdir(dir) || return nothing
    for name in sort(readdir(dir))
        f = joinpath(dir, name)
        endswith(name, ".nc") && isfile(f) || continue
        got_lon = got_lat = nothing
        stamps = nothing
        try
            ds = NCDataset(f)
            try
                for ax in ("longitude", "lon")
                    if haskey(ds, ax)
                        v = ds[ax]
                        got_lon = (Float64(minimum(v)), Float64(maximum(v)))
                        break
                    end
                end
                for ax in ("latitude", "lat")
                    if haskey(ds, ax)
                        v = ds[ax]
                        got_lat = (Float64(minimum(v)), Float64(maximum(v)))
                        break
                    end
                end
                if year !== nothing && haskey(ds, "time")
                    v = ds["time"]
                    units = get(v.attrib, "units", nothing)
                    raw = v[:]
                    stamps = try
                        if eltype(raw) <: Number
                            units === nothing ? nothing :
                                _decode_time(Float64.(raw), String(units))
                        else
                            # NCDatasets has already decoded a CF time variable.
                            [Dates.DateTime(t) for t in raw if t isa Dates.AbstractTime]
                        end
                    catch
                        nothing
                    end
                end
            finally
                close(ds)
            end
        catch
            # An unreadable NetCDF is not a candidate; the loop continues to the next one.
            continue
        end
        (got_lon === nothing || got_lat === nothing) && continue
        got_lon[1] <= lon[1] && got_lon[2] >= lon[2] &&
            got_lat[1] <= lat[1] && got_lat[2] >= lat[2] || continue
        if year !== nothing
            stamps === nothing && continue
            present = Set(Dates.month(t) for t in stamps if Dates.year(t) == year)
            length(present) == 12 || continue
        end
        return f
    end
    return nothing
end

"""
    _dataset_covers(path, lon, lat) -> Bool

Whether the horizontal axes of the dataset at `path` span the requested box.
"""
function _dataset_covers(path, lon::Tuple{Float64, Float64}, lat::Tuple{Float64, Float64})
    ds = load_dataset(path)
    try
        lons, _ = axis(ds, :lon)
        lats, _ = axis(ds, :lat)
        return minimum(lons) <= lon[1] && maximum(lons) >= lon[2] &&
               minimum(lats) <= lat[1] && maximum(lats) >= lat[2]
    finally
        _close_dataset(ds)
    end
end

"""
    _boundary_months(month::Int) -> Vector{Int}

Calendar months selected by `month`: all twelve for `0` (annual mean), otherwise the one
requested. Raises outside 0..12 rather than clamping to a neighbouring month.
"""
function _boundary_months(month::Int)
    0 <= month <= 12 || error("month must be 0 (annual mean) or 1..12, got $month")
    return month == 0 ? collect(1:12) : [month]
end

"""
    fetch_boundary_hydrography(source::Symbol;
        lon_range, lat_range, input_dir,
        month = 0, year = 1993, verbose = true, with_velocities = false) -> NamedTuple

Acquire and load boundary temperature and salinity as sponge targets using Tethys.

# Arguments
- `source`: Data source (`:woa23`, `:glorys12v1`, `:hycom`)
- `lon_range`: Longitude bounds (min, max)
- `lat_range`: Latitude bounds (min, max)
- `input_dir`: Input/output directory
- `month`: Month (0 = annual mean, 1..12 = that calendar month)
- `year`: Year of the GLORYS12V1 subset ($(GLORYS_MIN_YEAR)..$(GLORYS_MAX_YEAR)); ignored by
  the other sources
- `verbose`: Print progress messages
- `with_velocities`: Also return `u` and `v` interpolators where the source carries them
  (GLORYS12V1, and HYCOM when its store holds `water_u`/`water_v`)

# Returns
NamedTuple with interpolator functions (T, S), and with `u` and `v` as well when
`with_velocities` is set and the source supplies velocities.
"""
function fetch_boundary_hydrography(source::Symbol;
    lon_range, lat_range, input_dir,
    month::Int = 0, year::Int = 1993, verbose::Bool = true, with_velocities::Bool = false)
    mkpath(input_dir)
    lon = (Float64(lon_range[1]), Float64(lon_range[2]))
    lat = (Float64(lat_range[1]), Float64(lat_range[2]))

    if source === :woa23
        mm = lpad(string(month), 2, '0')
        tp = joinpath(input_dir, "woa23_temperature_$(mm)_0.25deg.zarr")
        sp = joinpath(input_dir, "woa23_salinity_$(mm)_0.25deg.zarr")
        # `isdir || isfile`, because the product the fetcher writes *is* a Zarr store: a
        # directory. Testing `isfile` alone made this path fetch on every call and then
        # reject its own download -- "WOA23 boundary needs ... in <dir>" with the very files
        # the fetch had just saved into that directory sitting there. Same test as the
        # GLORYS branch below, which already had it right.
        #
        # Existing stores are checked against the requested box: the file names carry the
        # month and resolution but not the domain, so a store cut to another box used to be
        # reused and returned an empty sponge.
        for (label, path) in (("temperature", tp), ("salinity", sp))
            (isdir(path) || isfile(path)) || continue
            _dataset_covers(path, lon, lat) || error(
                "The cached $(label) WOA23 store $(path) does not cover the requested " *
                "box lon $(lon), lat $(lat). Remove it, or use a different input_dir.")
        end
        if !(isdir(tp) || isfile(tp)) || !(isdir(sp) || isfile(sp))
            verbose && println("Fetching WOA23 climatology (keyless, NOAA)...")
            fetch_woa23(lon_range = lon_range, lat_range = lat_range,
                        month = month, output_dir = input_dir, backend=:zarr)
        end
        ((isdir(tp) || isfile(tp)) && (isdir(sp) || isfile(sp))) || error(
            "WOA23 boundary needs $(basename(tp)) and $(basename(sp)) in $(input_dir)")
        return build_boundary_tracer_interpolators(tp, sp; T_name = "t_an", S_name = "s_an")
    end

    if source === :glorys_climatology
        error("Boundary source :glorys_climatology is not implemented: no multi-year " *
              "climatology is assembled here. Use :glorys12v1 with an explicit `year`.")
    end

    if source === :glorys12v1
        # The velocity-bearing subset is a DIFFERENT FILE from the temperature-and-salinity
        # one, not an extra variable in it. The reason is that the existing cache is
        # already on disk with two variables in it, and a cache that is checked for the
        # variables it holds would have to be re-fetched and re-written to gain two more.
        # A second path costs one download of overlapping data and leaves every existing
        # cache valid.
        glorys_yr = Int(year)
        GLORYS_MIN_YEAR <= glorys_yr <= GLORYS_MAX_YEAR || error(
            "GLORYS12V1 covers $(GLORYS_MIN_YEAR)..$(GLORYS_MAX_YEAR); the requested year " *
            "$(glorys_yr) is outside it. Pass a year in that range.")
        suffix = with_velocities ? "_uv" : ""
        p = joinpath(input_dir,
                     "boundary_glorys_$(glorys_yr)_$(lon[1])_$(lon[2])_" *
                     "$(lat[1])_$(lat[2])$(suffix).zarr")
        if !isdir(p) && !isfile(p)
            nc = replace(p, ".zarr" => ".nc")
            # The central store holds a temperature-and-salinity subset. It has no
            # velocities, so a boundary that needs them is fetched from Copernicus
            # rather than silently served a subset that cannot answer the question.
            nc = isfile(nc) ? nc :
                 (with_velocities ? nothing : _central_glorys_subset(lon, lat; year = glorys_yr))
            if nc === nothing
                req_start = "$(glorys_yr)-01-01"
                req_end = "$(glorys_yr)-12-31"
                if glorys_yr == Dates.year(GLORYS_LATEST_MONTH) &&
                   Dates.month(GLORYS_LATEST_MONTH) < 12
                    # Partial latest year: fetch the trailing 12 published months ending at
                    # GLORYS_LATEST_MONTH so all 12 calendar months are present without
                    # fabricating unpublished months (e.g., 2025-11..2026-10 for 2026).
                    end_d = Dates.lastdayofmonth(GLORYS_LATEST_MONTH)
                    start_d = Dates.firstdayofmonth(GLORYS_LATEST_MONTH - Dates.Month(11))
                    req_start = Dates.format(start_d, "yyyy-mm-dd")
                    req_end = Dates.format(end_d, "yyyy-mm-dd")
                    @info "GLORYS12V1 $(glorys_yr) is published through $(GLORYS_LATEST_MONTH); " *
                          "fetching trailing 12-month window $(req_start)..$(req_end) so all 12 calendar months are represented."
                end
                verbose && println("Fetching GLORYS12V1 boundary subset for " *
                                   "$(glorys_yr) ($(req_start)..$(req_end), Copernicus Marine)...")
                Copernicus.fetch_copernicus_physics_subset(
                    lon_range = lon_range, lat_range = lat_range,
                    start_date = req_start, end_date = req_end,
                    output_path = replace(p, ".zarr" => ".nc"),
                    dataset_id = "cmems_mod_glo_phy_my_0.083deg_P1M-m",
                    with_velocities = with_velocities
                )
                nc = replace(p, ".zarr" => ".nc")
            else
                # Already assimilated. Re-downloading a subset that is on disk is the whole
                # reason the Copernicus console script is a dependency rather than the way
                # this normally runs; the error it raises when the script is missing is
                # indistinguishable from "the data is gone", so it is avoided.
                verbose && println("Using the GLORYS12V1 subset already assimilated: $nc")
            end
            # Convert to zarr. Whichever file the science wants, the interpolator below
            # reads one path, so the converted store is the cache and the .nc is kept as is.
            ds = load_dataset(nc; backend = :ncdatasets)
            try
                _normalize_time_coordinate!(ds)
                save_dataset(p, ds; backend = :zarr, overwrite = true)
            finally
                _close_dataset(ds)
            end
        end
        m = _boundary_months(month)
        tracers = build_boundary_tracer_interpolators(p, p; T_name = "thetao", S_name = "so",
                                                              months = m)
        with_velocities || return tracers
        velocities = build_boundary_velocity_interpolators(p; u_name = "uo", v_name = "vo",
                                                                  months = m)
        return merge(tracers, velocities)
    end

    if source === :hycom
        p = joinpath(input_dir, "boundary_hycom.zarr")
        if !isdir(p) && !isfile(p)
            error(
                "HYCOM GOFS OPeNDAP server (tds.hycom.org) is currently unreachable or returns " *
                "HTTP 400. Use source = :woa23 or source = :glorys12v1 instead, or place a " *
                "pre-downloaded 'boundary_hycom.zarr' in '$(input_dir)'."
            )
        end
        m = _boundary_months(month)
        tracers = build_boundary_tracer_interpolators(p, p; T_name = "water_temp",
                                                       S_name = "salinity", months = m)
        with_velocities || return tracers
        ds = load_dataset(p)
        try
            haskey(ds.variables, "water_u") && haskey(ds.variables, "water_v") || error(
                "The HYCOM store $(p) has no `water_u`/`water_v`, so with_velocities = true " *
                "cannot be honoured. It holds: $(sort(collect(keys(ds.variables)))).")
        finally
            _close_dataset(ds)
        end
        velocities = build_boundary_velocity_interpolators(p; u_name = "water_u",
                                                            v_name = "water_v", months = m)
        return merge(tracers, velocities)
    end

    error(
        "Unknown boundary source \"$(source)\". Choose :woa23, :glorys12v1, or :hycom."
    )
end

"""
    _boundary_axes(ds) -> (lons, lats, deps)

The coordinate vectors of a boundary dataset, with depth in the model's convention: zero at
the surface and negative below it, in metres.

Depth is normalised here rather than at each use because products disagree about its sign.
WOA23 and GLORYS12V1 both store it positive down (verified for GLORYS), and a product that
stores it positive up is flipped by the test below; an interpolator built on the wrong sign
of `z` is not a wrong answer, it is an answer about the wrong place.
"""
function _boundary_axes(ds)
    lons, _ = axis(ds, :lon)
    lats, _ = axis(ds, :lat)
    deps, _ = axis(ds, :depth)
    if !isempty(deps) && minimum(deps) > -0.5 * maximum(abs, deps)
        deps = -deps
    end
    return lons, lats, deps
end

"""
    _decode_time(values, units) -> Vector{DateTime}

Convert a CF time coordinate to `DateTime`s, supporting the usual second/minute/hour/day
units. Calendars other than the standard one are treated as the standard calendar: month
selection is what the result is used for, and a 360-day calendar differs by at most a few
days.
"""
function _decode_time(values, units::AbstractString)
    # `parse_time_units` hands the epoch to `DateTime`, which rejects a trailing `Z`.
    cleaned = replace(units, "Z" => "")
    epoch, _ = parse_time_units(cleaned)
    unit = lowercase(first(split(strip(cleaned))))
    ms = unit in ("seconds", "second", "s") ? 1000.0 :
         unit in ("minutes", "minute", "min") ? 60_000.0 :
         unit in ("hours", "hour", "h") ? 3_600_000.0 :
         unit in ("days", "day", "d") ? 86_400_000.0 :
         unit in ("milliseconds", "millisecond", "ms") ? 1.0 :
         error("Unsupported time unit $(repr(unit)) in $(repr(units)); expected seconds, " *
               "minutes, hours, days, or milliseconds.")
    return [epoch + Millisecond(round(Int, v * ms)) for v in values]
end

"""
    _time_stamps(ds, name) -> Vector{DateTime}

The time coordinate of `ds` as calendar stamps.

A date-decoded coordinate comes back from the NetCDF backend as seconds relative to the
Dates epoch (`Dates.value(DateTime) / 1000`), while a Zarr store keeps the file's numeric
values in their original units; both are converted here. A time axis that is not a CF
calendar is an error rather than a positional guess.
"""
function _time_stamps(ds, name::AbstractString)
    times, tdim = axis(ds, :time)
    all(isfinite, times) || error(
        "The time axis of $(repr(name)) has missing values, so calendar months cannot be " *
        "resolved.")
    units = tdim.units
    if units === nothing && haskey(ds.coords, :time)
        units = get(ds.coords[:time].attrs, "units", nothing)
    end
    units === nothing && error(
        "The time axis of $(repr(name)) has no units attribute, so calendar months " *
        "cannot be resolved.")
    parsed = try
        parse_time_units(replace(String(units), "Z" => ""))
    catch
        nothing
    end
    parsed === nothing && error(
        "The time axis of $(repr(name)) is in $(repr(units)), which is not a CF time units " *
        "string; calendar months cannot be resolved.")
    if ds.backend isa Tethys.NCDatasetsBackend
        # `_read_coord` in the NetCDF backend writes `Dates.value(DateTime) / 1000`, i.e.
        # seconds since the Dates epoch (0000-12-31), not since 1970.
        epoch = DateTime(0, 12, 31)
        return [epoch + Millisecond(round(Int, v * 1000)) for v in times]
    end
    return _decode_time(times, String(units))
end

"""
    _encode_time(stamp::DateTime, units) -> Float64

The numeric CF time value of `stamp` in `units`, the inverse of `_decode_time`.
"""
function _encode_time(stamp::DateTime, units::AbstractString)
    cleaned = replace(units, "Z" => "")
    epoch, _ = parse_time_units(cleaned)
    unit = lowercase(first(split(strip(cleaned))))
    ms = Dates.value(stamp - epoch)
    divisor = unit in ("seconds", "second", "s") ? 1000.0 :
              unit in ("minutes", "minute", "min") ? 60_000.0 :
              unit in ("hours", "hour", "h") ? 3_600_000.0 :
              unit in ("days", "day", "d") ? 86_400_000.0 :
              unit in ("milliseconds", "millisecond", "ms") ? 1.0 :
              error("Unsupported time unit $(repr(unit)) in $(repr(units)).")
    return ms / divisor
end

"""
    _normalize_time_coordinate!(ds) -> ds

Rewrite a date-decoded time coordinate into the numeric units its attribute declares.

The NetCDF backend returns `Dates.value(DateTime) / 1000` while keeping the file's units
string. Saving that to Zarr would cache values and units that disagree, and the next read
would map every timestamp to the wrong month. The stamps are decoded first and re-encoded
with `_encode_time` in the declared units.
"""
function _normalize_time_coordinate!(ds)
    haskey(ds.dims, :time) || return ds
    d = ds.dims[:time]
    (d.coords === nothing || d.units === nothing) && return ds
    ds.backend isa Tethys.NCDatasetsBackend || return ds
    stamps = _time_stamps(ds, "time")
    units = replace(String(d.units), "Z" => "")
    values = [_encode_time(s, units) for s in stamps]
    ds.dims[:time] = Dimension(d; coords = values)
    if haskey(ds.coords, :time)
        c = ds.coords[:time]
        ds.coords[:time] = TethysArray(values, c.dims, c.crs, c.attrs)
    end
    return ds
end

"""
    _boundary_variable_data(ds, name, months) -> Array

One variable of a boundary dataset as a 3-D (lon, lat, depth) array, with the time axis
resolved to the requested calendar months.

Orientation comes from the variable's declared dimensions, not from array sizes: on a
square box both spellings of a pair have the same shape. Months are matched against the
time coordinate's calendar, and a month absent from it is an error rather than a positional
index into the time axis. A singleton time axis is dropped without consulting the calendar.
"""
function _boundary_variable_data(ds, name::AbstractString, months::Vector{Int})
    var = ds.variables[name]
    dims = [standardize_dimension_name(d.name) for d in var.dims]
    extra = [d for d in dims if d ∉ (:lon, :lat, :depth)]
    isempty(extra) || (length(extra) == 1 && extra[1] === :time) || error(
        "Variable $(repr(name)) has dimensions $(dims); only lon, lat, depth and time are " *
        "understood here.")
    perm = dim_permutation(var.dims, :lon, :lat, :depth, extra...)
    data = permutedims(var.data, perm)

    if !isempty(extra)
        if size(data, 4) == 1
            data = data[:, :, :, 1]
        else
            stamps = _time_stamps(ds, name)
            idx = Int[]
            for m in months
                1 <= m <= 12 || error("Month $m is not a calendar month (1..12).")
                found = findall(t -> Dates.month(t) == m, stamps)
                isempty(found) && error(
                    "Month $m is not in the time axis of $(repr(name)), which spans " *
                    "$(first(stamps))..$(last(stamps)).")
                append!(idx, found)
            end
            data = length(idx) == 1 ? data[:, :, :, idx[1]] :
                   mean(data[:, :, :, idx], dims = 4)[:, :, :, 1]
        end
    end
    return data
end

"""
    _boundary_permutations(lons, lats, deps) -> (plon, plat, pdep)

The permutations that bring the coordinate vectors into ascending order.

They are computed once and applied to every variable, because a temperature sorted one
way and a velocity sorted another are two different fields on two different grids
wearing the same axes.
"""
function _boundary_permutations(lons, lats, deps)
    plon = issorted(lons) ? collect(eachindex(lons)) : sortperm(lons)
    plat = issorted(lats) ? collect(eachindex(lats)) : sortperm(lats)
    pdep = issorted(deps) ? collect(eachindex(deps)) : sortperm(deps)
    return plon, plat, pdep
end

"""
    _apply_boundary_permutation(data, plon, plat, pdep) -> data
"""
function _apply_boundary_permutation(data, plon, plat, pdep)
    return data[plon, :, :][:, plat, :][:, :, pdep]
end

"""
    _fill_boundary_horizontal_nans!(data; passes = 30) -> data

Extrapolate valid ocean values horizontally into adjacent NaN coastal and bank-flank
cells at each constant-depth level prior to vertical downward extrapolation. Prevents
global domain-mean replacement values (skewed by offshore Gulf Stream water) from
bleeding into cold, low-salinity coastal shelf currents under trilinear interpolation.
"""
function _fill_boundary_horizontal_nans!(data, passes::Int = 30)
    nx, ny, nz = size(data)
    (nx < 2 || ny < 2 || passes <= 0) && return data
    buf = Matrix{Float64}(undef, nx, ny)
    @inbounds for k in 1:nz
        slice = @view data[:, :, k]
        any(isnan, slice) || continue
        any(!isnan, slice) || continue
        for _ in 1:passes
            changed = false
            for j in 1:ny, i in 1:nx
                v = slice[i, j]
                if !isnan(v)
                    buf[i, j] = v
                    continue
                end
                s = 0.0
                n = 0
                for jj in max(1, j - 1):min(ny, j + 1), ii in max(1, i - 1):min(nx, i + 1)
                    (ii == i && jj == j) && continue
                    nb = slice[ii, jj]
                    if !isnan(nb)
                        w = (ii == i || jj == j) ? 2.0 : 1.0
                        s += w * nb
                        n += (ii == i || jj == j) ? 2 : 1
                    end
                end
                if n > 0
                    buf[i, j] = s / n
                    changed = true
                else
                    buf[i, j] = NaN
                end
            end
            slice .= buf
            changed || break
        end
    end
    return data
end

"""
    _fill_boundary_nans!(data, deps) -> data

Fill NaNs downward through the water column with the deepest valid value above them.

The fill is downward because the boundary data is a reanalysis whose levels stop at the
sea floor: below the deepest wet level of a column there is no value, and the water
there is the water above it.
"""
function _fill_boundary_nans!(data, deps)
    for j in 1:size(data, 2), i in 1:size(data, 1)
        last_valid = NaN
        for k in length(deps):-1:1
            if !isnan(data[i, j, k])
                last_valid = data[i, j, k]
            elseif !isnan(last_valid)
                data[i, j, k] = last_valid
            end
        end
    end
    return data
end

"""
    _replace_boundary_nans!(data, default) -> data
"""
function _replace_boundary_nans!(data, default::Real)
    replace!(data, NaN => Float64(default))
    return data
end

"""
    _replace_boundary_nans_reported!(data, default, label) -> data

Replace the NaNs left after filling, reporting how many cells and which value.

A silent mean substitution turns a hole in the boundary into plausible-looking water; the
count and the substituted value make it visible. An all-NaN field reports that the physical
default was used rather than a domain mean.
"""
function _replace_boundary_nans_reported!(data, default::Real, label::AbstractString)
    n = count(isnan, data)
    n == 0 && return data
    if all(isnan, data)
        @warn "$(label): the field has no valid values; all $(n) cell(s) are set to the " *
              "physical default $(default)."
    else
        @warn "$(label): $(n) cell(s) remain unmatched after filling; they are set to " *
              "$(default), the mean of the valid field."
    end
    return _replace_boundary_nans!(data, default)
end

"""
    _boundary_interpolator(lons, lats, deps, data) -> (lon, lat, z, t = 0.0) -> value

Trilinear interpolator over the boundary grid.

Longitude and latitude outside the data box are an error, not a clamped value: such a point
is in the wrong place, and `Flat` extrapolation would silently return the nearest edge.
Depth is clamped at the vertical ends on purpose, since the column is filled downward and
below the deepest level the water is the water above it.

`t` is accepted so the result matches the `(lon, lat, z, t)` signature callers use for tidal
forcing, but the boundary product is a time-independent climatology and `t` is not read.
"""
function _boundary_interpolator(lons, lats, deps, data)
    lon_lo, lon_hi = extrema(lons)
    lat_lo, lat_hi = extrema(lats)
    itp = interpolate((lons, lats, deps), data, Gridded(Linear()))
    itp_ext = extrapolate(itp, Flat())
    return function (lon, lat, z, t = 0.0)
        lon_lo <= lon <= lon_hi || error(
            "Longitude $(lon) is outside the boundary data $(lon_lo):$(lon_hi).")
        lat_lo <= lat <= lat_hi || error(
            "Latitude $(lat) is outside the boundary data $(lat_lo):$(lat_hi).")
        return Float64(itp_ext(Float64(lon), Float64(lat), Float64(z)))
    end
end

"""
    build_boundary_tracer_interpolators(temp_file, salt_file; T_name, S_name, months=[1]) -> NamedTuple

Build (lon, lat, z, t) interpolators for boundary T and S from Tethys files.

# Arguments
- `temp_file`: Path to temperature TethysDataset
- `salt_file`: Path to salinity TethysDataset
- `T_name`: Temperature variable name
- `S_name`: Salinity variable name
- `months`: Calendar months to select or average (if a time dimension is present)

# Returns
NamedTuple with (T, S) interpolator functions.
"""
function build_boundary_tracer_interpolators(
    temp_file::AbstractString, salt_file::AbstractString;
    T_name::AbstractString = "t_an", S_name::AbstractString = "s_an",
    months::Vector{Int} = [1]
)
    temp_ds = load_dataset(temp_file)
    try
        salt_ds = load_dataset(salt_file)
        try
            # Get coordinate arrays. `axis` returns (values, Dimension), so the dimension
            # record is dropped here: everything below works on the values, and taking the
            # pair as-is made `minimum(deps)` fail on a tuple of (Vector, Dimension) the
            # first time this path ran. `axis` names what is missing rather than silently
            # handing back nothing, and it resolves aliases, so `t` or `datetime` is found.
            lons, lats, deps = _boundary_axes(temp_ds)

            # Get data arrays
            T_data = _boundary_variable_data(temp_ds, T_name, months)
            S_data = _boundary_variable_data(salt_ds, S_name, months)

            # Sort coordinates, once, and apply the same permutation to every variable.
            plon, plat, pdep = _boundary_permutations(lons, lats, deps)
            lons, lats, deps = lons[plon], lats[plat], deps[pdep]
            T_data = _apply_boundary_permutation(T_data, plon, plat, pdep)
            S_data = _apply_boundary_permutation(S_data, plon, plat, pdep)

            # Extrapolate horizontally along each depth level into coastal/seabed margins
            # first, then fill remaining deep pockets downward from the deepest valid water
            # above them.
            _fill_boundary_horizontal_nans!(T_data, 30)
            _fill_boundary_horizontal_nans!(S_data, 30)
            _fill_boundary_nans!(T_data, deps)
            _fill_boundary_nans!(S_data, deps)

            valid_T_all = filter(!isnan, T_data)
            valid_S_all = filter(!isnan, S_data)
            default_T = isempty(valid_T_all) ? 10.0 : mean(valid_T_all)
            default_S = isempty(valid_S_all) ? 35.0 : mean(valid_S_all)
            _replace_boundary_nans_reported!(T_data, default_T, "Boundary temperature")
            _replace_boundary_nans_reported!(S_data, default_S, "Boundary salinity")

            # Create 3D interpolators (lon, lat, depth)
            return (T = _boundary_interpolator(lons, lats, deps, T_data),
                    S = _boundary_interpolator(lons, lats, deps, S_data))
        finally
            _close_dataset(salt_ds)
        end
    finally
        _close_dataset(temp_ds)
    end
end

"""
    build_boundary_velocity_interpolators(vel_file; u_name = "uo", v_name = "vo",
                                                  months = [1]) -> NamedTuple

Build (lon, lat, z, t) interpolators for the boundary zonal and meridional velocity.

This is the quantity the momentum sponge relaxes toward, and it is the one the
temperature-and-salinity boundary cannot supply: a sponge that fixes what the incoming
water *is* and not how fast it is *going* constrains a domain whose open edges are its
main water source on two hand-entered numbers.

The depth sign is the model's (negative down), and the value substituted for a column
with no valid velocity is ZERO rather than the domain mean. A mean flow substituted
for missing data is a current invented out of nothing, and the momentum sponge would
then drive the interior toward it; still water is at least an honest statement that
nothing is known there.

The interpolation is in time-independent form: the result is a monthly climatology, and
the tidal signal is supplied separately by the tidal forcing.
"""
function build_boundary_velocity_interpolators(
    vel_file::AbstractString;
    u_name::AbstractString = "uo", v_name::AbstractString = "vo",
    months::Vector{Int} = [1]
)
    ds = load_dataset(vel_file)
    try
        lons, lats, deps = _boundary_axes(ds)

        u_data = _boundary_variable_data(ds, u_name, months)
        v_data = _boundary_variable_data(ds, v_name, months)

        plon, plat, pdep = _boundary_permutations(lons, lats, deps)
        lons, lats, deps = lons[plon], lats[plat], deps[pdep]
        u_data = _apply_boundary_permutation(u_data, plon, plat, pdep)
        v_data = _apply_boundary_permutation(v_data, plon, plat, pdep)

        _fill_boundary_horizontal_nans!(u_data, 2)
        _fill_boundary_horizontal_nans!(v_data, 2)
        _fill_boundary_nans!(u_data, deps)
        _fill_boundary_nans!(v_data, deps)
        _replace_boundary_nans!(u_data, 0.0)
        _replace_boundary_nans!(v_data, 0.0)

        return (u = _boundary_interpolator(lons, lats, deps, u_data),
                v = _boundary_interpolator(lons, lats, deps, v_data))
    finally
        _close_dataset(ds)
    end
end
