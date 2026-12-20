# ==============================================================================
# winds.jl -- Surface wind fetch, load, and processing operations
# Supports Open-Meteo ERA5 reanalysis, with bulk heat flux computation.
# ==============================================================================
using Downloads
using HTTP
using JSON
using Statistics
using LinearAlgebra
using Dates

"""
    fetch_open_meteo_winds(;
        lon_range::Tuple{Real, Real},
        lat_range::Tuple{Real, Real},
        time_iso::AbstractString = "2023-06-01T00:00:00Z",
        output_path::AbstractString = joinpath("inputs", "wind.zarr"),
        backend::Symbol = :zarr,
        verbose::Bool = true
    ) -> TethysDataset

Fetch ERA5 surface winds from Open-Meteo and save as TethysDataset.

# Arguments
- `lon_range`: Longitude bounds (min, max)
- `lat_range`: Latitude bounds (min, max)
- `time_iso`: ISO time string (date part used)
- `output_path`: Output file path
- `backend`: Storage backend (:zarr, :netcdf)
- `verbose`: Print progress messages

# Returns
TethysDataset with tau_x, tau_y, and optional bulk flux variables.
"""
function _wind_cache_valid(
    filepath::AbstractString,
    lon_range::Tuple{Real, Real},
    lat_range::Tuple{Real, Real},
    time_iso::AbstractString,
    end_time_iso::AbstractString;
    backend = nothing,
    want_gridded::Bool = false
)::Bool
    is_cached(filepath) || return false
    try
        ds = load_dataset(filepath; backend = backend)
        lons, _ = axis(ds, :lon)
        lats, _ = axis(ds, :lat)
        times, _ = axis(ds, :time)
        (isempty(lons) || isempty(lats) || isempty(times)) && return false
        tol = 0.15
        minimum(lons) <= Float64(lon_range[1]) + tol || return false
        maximum(lons) >= Float64(lon_range[2]) - tol || return false
        minimum(lats) <= Float64(lat_range[1]) + tol || return false
        maximum(lats) >= Float64(lat_range[2]) - tol || return false
        if want_gridded && get(ds.attrs, "source", "") == "Open-Meteo ERA5 (single point)"
            return false
        end
        all(isfinite, times) || return false
        d0 = Date(split(strip(time_iso), "T")[1])
        d1 = Date(split(strip(end_time_iso), "T")[1])
        # Compare the requested days with the store's own record, not just its length:
        # a one-day request passed the old length test against any cache.
        get(ds.attrs, "date", nothing) == string(d0) || return false
        cached_end = get(ds.attrs, "end_date", nothing)
        if cached_end === nothing
            # Stores written before `end_date` was recorded are only trustworthy for a
            # one-day request; anything longer may be missing days.
            d1 == d0 || return false
        else
            cached_end == string(d1) || return false
        end
        expected_h = max(1, (Dates.value(d1 - d0) + 1) * 24)
        length(times) >= expected_h - 24 || return false
        return true
    catch
        return false
    end
end

function _parse_open_meteo_hourly_block(hourly::AbstractDict)
    function hourly_vector(name)
        raw = get(hourly, name, nothing)
        raw === nothing && return nothing
        vals = Vector{Float64}(undef, length(raw))
        for (idx, v) in enumerate(raw)
            vals[idx] = (v isa Number && isfinite(Float64(v))) ? Float64(v) : NaN
        end
        # Fill isolated missing hours with nearest valid neighbor so a single null hour
        # in multi-year ERA5 archives does not poison spatial interpolation.
        last_v = NaN
        for idx in eachindex(vals)
            if isfinite(vals[idx])
                last_v = vals[idx]
            elseif isfinite(last_v)
                vals[idx] = last_v
            end
        end
        first_i = findfirst(isfinite, vals)
        if first_i !== nothing && first_i > 1
            vals[1:(first_i - 1)] .= vals[first_i]
        end
        return vals
    end

    times_raw = Vector{String}(hourly["time"])
    speeds = hourly_vector("wind_speed_10m")
    dirs = hourly_vector("wind_direction_10m")
    (isnothing(speeds) || isempty(speeds) || isnothing(dirs) || isempty(dirs)) &&
        error("Open-Meteo returned empty wind_speed_10m or wind_direction_10m.")
    length(times_raw) == length(speeds) == length(dirs) ||
        error("Open-Meteo returned mismatched array lengths.")
    return (
        times = times_raw,
        speeds = speeds,
        dirs = dirs,
        air_t = hourly_vector("temperature_2m"),
        sfc_p = hourly_vector("surface_pressure"),
        rel_hum = hourly_vector("relative_humidity_2m"),
        cloud = hourly_vector("cloud_cover"),
        sw_down = hourly_vector("shortwave_radiation"),
    )
end

"""
    _parse_hourly_time(s) -> DateTime

Parse an Open-Meteo ISO timestamp (`2023-06-01T00:00`, optionally with seconds or a
trailing `Z`) into a `DateTime`.
"""
function _parse_hourly_time(s::AbstractString)
    t = replace(strip(s), "Z" => "")
    parts = split(t, 'T')
    length(parts) == 2 || error("Open-Meteo time stamp $(repr(s)) is not a date and time.")
    length(split(parts[2], ':')) == 2 && (t *= ":00")
    return DateTime(t)
end

function fetch_open_meteo_winds(;
    lon_range::Tuple{Real, Real},
    lat_range::Tuple{Real, Real},
    time_iso::AbstractString = "2023-06-01T00:00:00Z",
    end_time_iso::AbstractString = time_iso,
    output_path::AbstractString = joinpath("inputs", "wind.zarr"),
    backend = nothing,
    force::Bool = false,
    verbose::Bool = true
)
    span_lon = abs(Float64(lon_range[2]) - Float64(lon_range[1]))
    span_lat = abs(Float64(lat_range[2]) - Float64(lat_range[1]))
    use_grid_fetch = span_lon > 1.0 && span_lat > 1.0

    if !force && _wind_cache_valid(
        output_path, lon_range, lat_range, time_iso, end_time_iso;
        backend = backend, want_gridded = use_grid_fetch
    )
        verbose && println("Using cached wind forcing at $(output_path)")
        return load_dataset(output_path; backend = backend)
    end

    mkpath(dirname(output_path))
    date_str = split(time_iso, "T")[1]
    end_date_str = split(end_time_iso, "T")[1]

    nx_q = use_grid_fetch ? 4 : 1
    ny_q = use_grid_fetch ? 3 : 1
    q_lons = nx_q == 1 ? [0.5 * (Float64(lon_range[1]) + Float64(lon_range[2]))] :
             collect(range(Float64(lon_range[1]), Float64(lon_range[2]); length = nx_q))
    q_lats = ny_q == 1 ? [0.5 * (Float64(lat_range[1]) + Float64(lat_range[2]))] :
             collect(range(Float64(lat_range[1]), Float64(lat_range[2]); length = ny_q))

    pts = [(lo, la) for la in q_lats for lo in q_lons]
    n_pts = length(pts)
    batch_sz = 4
    parsed_pts = Vector{Any}(undef, n_pts)

    verbose && println(
        "Requesting Open-Meteo ERA5 reanalysis ($(nx_q)x$(ny_q) spatial lattice) " *
        "for $(date_str) to $(end_date_str)..."
    )
    for b_start in 1:batch_sz:n_pts
        b_end = min(b_start + batch_sz - 1, n_pts)
        lat_csv = join([round(pts[idx][2]; digits = 4) for idx in b_start:b_end], ",")
        lon_csv = join([round(pts[idx][1]; digits = 4) for idx in b_start:b_end], ",")
        url = "https://archive-api.open-meteo.com/v1/archive?" *
              "latitude=$(lat_csv)&longitude=$(lon_csv)&start_date=$(date_str)&" *
              "end_date=$(end_date_str)&" *
              "hourly=wind_speed_10m,wind_direction_10m,temperature_2m,surface_pressure," *
              "relative_humidity_2m,cloud_cover,shortwave_radiation&" *
              "wind_speed_unit=ms"
        scratch = joinpath(dirname(output_path), ".open-meteo-$(date_str)-$(b_start).json")
        download_to_path(url, scratch; verbose = verbose, retries = 3)
        payload = JSON.parse(read(scratch, String))
        rm(scratch, force = true)
        if payload isa AbstractVector
            length(payload) == (b_end - b_start + 1) ||
                error("Open-Meteo returned $(length(payload)) nodes, expected $(b_end - b_start + 1).")
            for (offset, item) in enumerate(payload)
                parsed_pts[b_start + offset - 1] = _parse_open_meteo_hourly_block(item["hourly"])
            end
        else
            (b_end == b_start) || error("Open-Meteo returned a scalar object for a multi-point request.")
            parsed_pts[b_start] = _parse_open_meteo_hourly_block(payload["hourly"])
        end
    end

    # The time axis is the timestamps the service returned, not an hour count: a request
    # can start off the hour or carry gaps, and a fabricated 0:3600:... axis would
    # silently relabel the data.
    times_raw = parsed_pts[1].times
    all(p -> p.times == times_raw, parsed_pts) ||
        error("Open-Meteo lattice nodes returned different time stamps.")
    nt = length(times_raw)
    nt >= 1 || error("Open-Meteo returned an empty time axis.")
    origin = DateTime(date_str * "T00:00:00")
    time_secs = Float64[Dates.value(_parse_hourly_time(ts) - origin) / 1000
                        for ts in times_raw]
    issorted(time_secs) || error(
        "Open-Meteo time stamps are not increasing: $(first(times_raw)) .. $(last(times_raw)).")
    have_flux = all(
        p -> !(isnothing(p.air_t) || isnothing(p.sfc_p) || isnothing(p.rel_hum) ||
               isnothing(p.cloud) || isnothing(p.sw_down)),
        parsed_pts
    )

    n_lon, n_lat = use_grid_fetch ? (16, 12) : (4, 4)
    lon_coords = collect(range(Float64(lon_range[1]), Float64(lon_range[2]); length = n_lon))
    lat_coords = collect(range(Float64(lat_range[1]), Float64(lat_range[2]); length = n_lat))

    # Precompute bilinear interpolation brackets from (nx_q, ny_q) lattice onto (n_lon, n_lat)
    ix0 = Vector{Int}(undef, n_lon)
    ix1 = Vector{Int}(undef, n_lon)
    wx  = Vector{Float64}(undef, n_lon)
    for i in 1:n_lon
        if nx_q == 1
            ix0[i] = 1; ix1[i] = 1; wx[i] = 0.0
        else
            fx = clamp((lon_coords[i] - q_lons[1]) / (q_lons[2] - q_lons[1]), 0.0, Float64(nx_q - 1))
            k0 = clamp(floor(Int, fx) + 1, 1, nx_q - 1)
            ix0[i] = k0; ix1[i] = k0 + 1; wx[i] = fx - (k0 - 1)
        end
    end
    iy0 = Vector{Int}(undef, n_lat)
    iy1 = Vector{Int}(undef, n_lat)
    wy  = Vector{Float64}(undef, n_lat)
    for j in 1:n_lat
        if ny_q == 1
            iy0[j] = 1; iy1[j] = 1; wy[j] = 0.0
        else
            fy = clamp((lat_coords[j] - q_lats[1]) / (q_lats[2] - q_lats[1]), 0.0, Float64(ny_q - 1))
            k0 = clamp(floor(Int, fy) + 1, 1, ny_q - 1)
            iy0[j] = k0; iy1[j] = k0 + 1; wy[j] = fy - (k0 - 1)
        end
    end

    pt_at(i_q, j_q) = parsed_pts[(j_q - 1) * nx_q + i_q]

    # Precompute kinematic (tau_x, tau_y) at each coarse lattice node
    tx_nodes = Matrix{Vector{Float64}}(undef, nx_q, ny_q)
    ty_nodes = Matrix{Vector{Float64}}(undef, nx_q, ny_q)
    for j_q in 1:ny_q, i_q in 1:nx_q
        p = pt_at(i_q, j_q)
        tx_v = Vector{Float64}(undef, nt)
        ty_v = Vector{Float64}(undef, nt)
        @inbounds for t in 1:nt
            u10 = -p.speeds[t] * sind(p.dirs[t])
            v10 = -p.speeds[t] * cosd(p.dirs[t])
            tx_v[t], ty_v[t] = wind_speed_to_kinematic_stress(u10, v10)
        end
        tx_nodes[i_q, j_q] = tx_v
        ty_nodes[i_q, j_q] = ty_v
    end

    function interp_lattice_to_grid(node_vecs::Matrix{Vector{Float64}}, scale::Float64 = 1.0, offset::Float64 = 0.0)
        out = Array{Float64}(undef, n_lon, n_lat, nt)
        @inbounds for j in 1:n_lat, i in 1:n_lon
            x0, x1, tx = ix0[i], ix1[i], wx[i]
            y0, y1, ty = iy0[j], iy1[j], wy[j]
            w00 = (1.0 - tx) * (1.0 - ty)
            w10 = tx * (1.0 - ty)
            w01 = (1.0 - tx) * ty
            w11 = tx * ty
            v00 = node_vecs[x0, y0]
            v10 = node_vecs[x1, y0]
            v01 = node_vecs[x0, y1]
            v11 = node_vecs[x1, y1]
            for t in 1:nt
                val = w00 * v00[t] + w10 * v10[t] + w01 * v01[t] + w11 * v11[t]
                out[i, j, t] = val * scale + offset
            end
        end
        return out
    end

    tau_x_3d = interp_lattice_to_grid(tx_nodes)
    tau_y_3d = interp_lattice_to_grid(ty_nodes)

    clat = 0.5 * (Float64(lat_range[1]) + Float64(lat_range[2]))
    clon = 0.5 * (Float64(lon_range[1]) + Float64(lon_range[2]))
    wind_attrs = Dict{String, Any}(
        "source" => use_grid_fetch ? "Open-Meteo ERA5 (gridded $(nx_q)x$(ny_q))" : "Open-Meteo ERA5 (single point)",
        "spatial_representative_point" => [clon, clat],
        "spatial_detail" => use_grid_fetch ?
            "$(nx_q)x$(ny_q) ERA5 lattice bilinearly interpolated across domain" :
            "point time series replicated over the requested domain",
        "requested_domain" => [Float64(lon_range[1]), Float64(lon_range[2]), Float64(lat_range[1]), Float64(lat_range[2])],
        "date" => date_str,
        "end_date" => end_date_str,
    )

    # Create TethysDataset
    lon_dim = Dimension(name=:lon, size=n_lon, coords=lon_coords, units="degrees_east")
    lat_dim = Dimension(name=:lat, size=n_lat, coords=lat_coords, units="degrees_north")
    time_dim = Dimension(name=:time, size=nt, coords=time_secs, units="seconds since $(date_str)T00:00:00Z", dim_type=DIM_TEMPORAL)
    
    crs = CoordinateSystem(crs="EPSG:4326")
    
    tau_x_ga = TethysArray(tau_x_3d, (lon_dim, lat_dim, time_dim), crs, Dict("units" => "m2 s-2", "standard_name" => "surface_downward_x_stress"))
    tau_y_ga = TethysArray(tau_y_3d, (lon_dim, lat_dim, time_dim), crs, Dict("units" => "m2 s-2", "standard_name" => "surface_downward_y_stress"))
    
    coords = Dict(
        :lon => TethysArray(lon_coords, (lon_dim,), crs, Dict("units" => "degrees_east")),
        :lat => TethysArray(lat_coords, (lat_dim,), crs, Dict("units" => "degrees_north")),
        :time => TethysArray(time_secs, (time_dim,), crs, Dict("units" => "seconds since $(date_str)T00:00:00Z"))
    )
    dims = Dict(:lon => lon_dim, :lat => lat_dim, :time => time_dim)
    variables = Dict("tau_x" => tau_x_ga, "tau_y" => tau_y_ga)

    if have_flux
        for (nm, getter, scale, offset, units, sname) in (
                ("air_temperature", p -> p.air_t,   1.0,   273.15, "K",       "air_temperature"),
                ("surface_pressure", p -> p.sfc_p,  100.0, 0.0,    "Pa",      "surface_air_pressure"),
                ("relative_humidity", p -> p.rel_hum, 1.0, 0.0,    "percent", "relative_humidity"),
                ("cloud_fraction", p -> p.cloud,    1.0,   0.0,    "percent", "cloud_area_fraction"),
                ("sw_down", p -> p.sw_down,         1.0,   0.0,    "W m-2",   "surface_downwelling_shortwave_flux"),
            )
            node_mat = [getter(pt_at(i_q, j_q)) for i_q in 1:nx_q, j_q in 1:ny_q]
            f3 = interp_lattice_to_grid(node_mat, scale, offset)
            ga = TethysArray(f3, (lon_dim, lat_dim, time_dim), crs, Dict("units" => units, "standard_name" => sname))
            variables[nm] = ga
        end
    end

    ds = TethysDataset(variables, coords, dims, crs,
        merge(Dict("title" => "Open-Meteo ERA5 Reanalysis Surface Wind Forcing",
                   "source" => use_grid_fetch ?
                       "Open-Meteo ERA5 (gridded $(nx_q)x$(ny_q))" :
                       "Open-Meteo Historical Weather API (ERA5/ECMWF)"),
              wind_attrs),
        nothing, output_path)

    save_dataset(output_path, ds; backend = backend, overwrite = true)
    verbose && println("Successfully saved winds to: $(output_path)")
    return ds
end

"""
    load_wind_stress(filepath::AbstractString) -> NamedTuple

Read wind stress from a Tethys wind file.
Returns (tau_x, tau_y, tau_max, speed10_rms) where stresses are domain means and
`speed10_rms` is the root-mean-square 10 m wind speed, not the speed of the mean stress.
"""
function load_wind_stress(filepath::AbstractString)
    ds = load_dataset(filepath)
    haskey(ds.variables, "tau_x") || error("Wind file has no tau_x variable")
    
    tx = Float64.(ds.variables["tau_x"].data)
    ty = Float64.(ds.variables["tau_y"].data)
    finite = isfinite.(tx) .& isfinite.(ty)
    any(finite) || error("Wind file contains no finite stress values")
    
    tau_x = sum(tx[finite]) / count(finite)
    tau_y = sum(ty[finite]) / count(finite)
    tau_max = maximum(hypot.(tx, ty)[finite])
    # RMS of the speed, not the speed of the mean stress: averaging the vector stress
    # first loses the part that changes direction, so it always understates the speed.
    speeds = Float64[wind_speed_from_stress(hypot(tx[i], ty[i]))
                     for i in eachindex(tx, ty) if finite[i]]
    speed10_rms = sqrt(sum(abs2, speeds) / length(speeds))
    
    return (tau_x = tau_x, tau_y = tau_y, tau_max = tau_max, speed10_rms = speed10_rms)
end

"""
    wind_speed_to_kinematic_stress(u10, v10; ρ_air=1.225, ρ_water=1025.0)

Convert 10m wind velocity to kinematic surface wind stress.
"""
function wind_speed_to_kinematic_stress(
    u10::Real,
    v10::Real;
    ρ_air::Real = 1.225,
    ρ_water::Real = 1025.0
)
    speed = sqrt(u10^2 + v10^2)
    if speed == 0.0
        return (0.0, 0.0)
    end

    cd = if speed <= 11.0
        1.2e-3
    else
        (0.49 + 0.065 * speed) * 1e-3
    end

    factor = (ρ_air / ρ_water) * cd * speed
    tau_x = factor * u10
    tau_y = factor * v10

    return (Float64(tau_x), Float64(tau_y))
end

"""
    wind_speed_from_stress(tau; ρ_air=1.225, ρ_water=1025.0)

Recover 10m wind speed from kinematic surface stress. Inverse of
`wind_speed_to_kinematic_stress`: solves for the speed whose stress equals `|tau|`.

Magnitude, not signed value: a tailwind convention is not defined here, so a negative input
is taken by its absolute value and yields the same speed as its positive counterpart. Zero
is zero without a search.

A non-finite input returns `NaN` - there is no speed it could mean - and a stress beyond
the inversion bracket (120 m/s) is an error rather than being capped at the top of it.
"""
function wind_speed_from_stress(tau::Real; ρ_air::Real = 1.225, ρ_water::Real = 1025.0)
    t = abs(Float64(tau))
    isfinite(t) || return NaN
    t <= 0 && return 0.0
    lo, hi = 0.0, 120.0
    s_max = wind_speed_to_kinematic_stress(hi, 0.0; ρ_air = ρ_air, ρ_water = ρ_water)[1]
    t > s_max && error("wind stress |tau| = $(t) m2 s-2 exceeds the inversion bracket " *
                       "($(s_max) at $(hi) m/s); the drag law is not valid there.")
    for _ in 1:80
        mid = 0.5 * (lo + hi)
        s = wind_speed_to_kinematic_stress(mid, 0.0; ρ_air = ρ_air, ρ_water = ρ_water)[1]
        s < t ? (lo = mid) : (hi = mid)
    end
    return 0.5 * (lo + hi)
end

"""
    _bracket_coord(coord, v) -> (i0, i1, w)

Indices bracketing `v` on an ascending coordinate vector, and the weight of `i1`.
Outside the axis the nearest edge index is returned with weight zero, so a sample never
extrapolates.
"""
function _bracket_coord(coord::AbstractVector{<:Real}, v::Real)
    n = length(coord)
    n >= 1 || error("Cannot bracket $(v) on an empty coordinate axis.")
    n == 1 && return (1, 1, 0.0)
    val = Float64(v)
    val <= coord[1] && return (1, 1, 0.0)
    val >= coord[n] && return (n, n, 0.0)
    i = searchsortedlast(coord, val)
    w = (val - Float64(coord[i])) / (Float64(coord[i + 1]) - Float64(coord[i]))
    return (i, i + 1, w)
end

"""
    _sample_at(field, lons, lats, x, y, k) -> Float64

Bilinear sample of `field[:, :, k]` at longitude `x` and latitude `y`, holding the edge
value outside the stored grid.
"""
function _sample_at(field::AbstractArray, lons, lats, x, y, k)
    i0, i1, wx = _bracket_coord(lons, x)
    j0, j1, wy = _bracket_coord(lats, y)
    v00 = Float64(field[i0, j0, k]); v10 = Float64(field[i1, j0, k])
    v01 = Float64(field[i0, j1, k]); v11 = Float64(field[i1, j1, k])
    return (1 - wx) * (1 - wy) * v00 + wx * (1 - wy) * v10 +
           (1 - wx) * wy * v01 + wx * wy * v11
end

"""
    build_bulk_surface_flux(wind_file::AbstractString; albedo=0.06) -> Tuple

Read a surface-wind TethysDataset and return `(tau_x_array, tau_y_array, heat_flux_function)`.

The file must hold `tau_x`, `tau_y`, `air_temperature`, `surface_pressure`,
`relative_humidity`, `cloud_fraction`, `sw_down`, and a `time` coordinate; a missing one is
an error naming it rather than a degraded `nothing` return.

The heat flux function has signature `(x, y, t, T_surf) -> flux [W m-2]`, positive into
the ocean:

- `x`, `y` are longitude and latitude in degrees. Every field is bilinearly interpolated
  to that point from the stored `(lon, lat, time)` grid, holding edge values outside it.
- `t` is seconds from the start of the stored time axis. It wraps with the record's
  period, and an instant exactly on the period boundary takes the last sample.
- `T_surf` is the sea-surface temperature in **kelvin**. It is validated against a
  plausible 250-330 K range, and an out-of-range value errors naming the convention.

The bulk formula is

    Q = (1 - albedo) SW_down
        + [ (1 - 0.8 c) (0.34 - 0.14 sqrt(e_a)) sigma T_a^4 - sigma T_s^4 ]
        - rho_a cp_a C_d U (T_s - T_a)
        - rho_a L_v C_e U (q_sat(T_s) - q_a)

with `e_a` the water-vapour pressure in kPa, `c` the cloud fraction, `U` the 10 m wind
speed recovered from the stress magnitude, `sigma` the Stefan-Boltzmann constant, and
`q` specific humidity. `SW_down` is ERA5's all-sky downward shortwave flux and is not
cloud-attenuated a second time. Longwave uses Brunt's apparent emissivity; the cloud
factor is applied to the downward term only, so the two longwave terms do not cancel
when `T_s == T_a`.
"""
function build_bulk_surface_flux(wind_file::AbstractString; albedo::Real = 0.06)
    ds = load_dataset(wind_file)
    # `time` is a coordinate, not a variable. Testing it against ds.variables made this
    # function return (nothing, nothing, nothing) for every file it was ever given.
    needed = ("tau_x", "tau_y", "air_temperature", "surface_pressure",
              "relative_humidity", "cloud_fraction", "sw_down")
    missing_vars = [v for v in needed if !haskey(ds.variables, v)]
    if !haskey(ds.coords, :time)
        push!(missing_vars, "time (coordinate)")
    end
    if !isempty(missing_vars)
        error("Wind file $(wind_file) lacks $(join(missing_vars, ", ")); " *
              "a bulk heat flux cannot be computed from it.")
    end

    tx = Float64.(ds.variables["tau_x"].data)
    ty = Float64.(ds.variables["tau_y"].data)
    ta = Float64.(ds.variables["air_temperature"].data)
    ps = Float64.(ds.variables["surface_pressure"].data)
    rh = Float64.(ds.variables["relative_humidity"].data)
    cc = Float64.(ds.variables["cloud_fraction"].data)
    sw = Float64.(ds.variables["sw_down"].data)
    tvec = first(axis(ds, :time))
    lons, _ = axis(ds, :lon)
    lats, _ = axis(ds, :lat)

    nt = size(tx, 3)
    length(tvec) == nt || error(
        "Wind file time coordinate has $(length(tvec)) values but its fields have $(nt) " *
        "time slices.")

    function checked_cloud(c, k)
        isfinite(c) || error("Cloud fraction $(c) at time index $(k) is not finite.")
        (0.0 <= c <= 1.0) ||
            error("Cloud fraction $(c) at time index $(k) is out of range [0, 1].")
        return c
    end

    tstep = nt > 1 ? (tvec[end] - tvec[1]) / (nt - 1) : 3600.0
    horizon = nt > 1 ? tvec[end] - tvec[1] : 3600.0

    function kof(t)
        (horizon <= 0.0 || nt <= 1) && return 1
        tt = Float64(t)
        r = mod(tt, horizon)
        # An instant exactly on the period boundary is the last sample, not the first:
        # `mod` maps it to 0, which used to wrap it back to sample 1.
        isapprox(r, 0.0; atol = 1e-9 * max(1.0, horizon)) && !iszero(tt) && return nt
        return clamp(Int(floor(r / tstep)) + 1, 1, nt)
    end

    sigma = 5.670374419e-8
    rho_a, cp_a, Lv = 1.225, 1005.0, 2.501e6
    Cd, Ce = 1.3e-3, 1.5e-3

    esat(T) = 611.2 * exp(17.67 * (T - 273.15) / (T - 29.65))
    qsat(p, T) = 0.622 * esat(T) / (p - 0.378 * esat(T))

    function heat_flux(x, y, t, T_surf)
        T_s = Float64(T_surf)
        # Kelvin, because the air temperature above is stored in kelvin and the
        # Stefan-Boltzmann term is absolute. A Celsius value would be ~290 K off.
        isfinite(T_s) && 250.0 <= T_s <= 330.0 || error(
            "heat_flux expects T_surf in kelvin, got $(T_surf). " *
            "Convert from Celsius first: T_K = T_C + 273.15.")
        k = kof(t)
        Ta = _sample_at(ta, lons, lats, x, y, k)
        p_k = _sample_at(ps, lons, lats, x, y, k)
        rh_k = _sample_at(rh, lons, lats, x, y, k) / 100.0
        sw_k = _sample_at(sw, lons, lats, x, y, k)
        c = checked_cloud(_sample_at(cc, lons, lats, x, y, k) / 100.0, k)
        U = wind_speed_from_stress(hypot(_sample_at(tx, lons, lats, x, y, k),
                                        _sample_at(ty, lons, lats, x, y, k)))
        e_a = rh_k * esat(Ta)                       # Pa
        eps_a = 0.34 - 0.14 * sqrt(e_a / 1000.0)    # Brunt, vapour pressure in kPa
        lw_down = (1 - 0.8 * c) * eps_a * sigma * Ta^4
        lw_up = sigma * T_s^4
        # `sw_down` is already all-sky: attenuating it by cloud again would remove
        # cloudiness twice, and the old 0.65 c^2 factor was not Reed's formula anyway.
        sw_net = (1 - Float64(albedo)) * sw_k
        sens = rho_a * cp_a * Cd * U * (T_s - Ta)
        qa = 0.622 * e_a / (p_k - 0.378 * e_a)
        lat = rho_a * Lv * Ce * U * (qsat(p_k, T_s) - qa)
        # Downward positive: shortwave and longwave enter, the turbulent terms leave.
        return sw_net + (lw_down - lw_up) - sens - lat
    end

    return (tx, ty, heat_flux)
end
