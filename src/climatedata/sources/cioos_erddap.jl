# ==============================================================================
# cioos_erddap.jl -- CIOOS Atlantic ERDDAP CTD & mooring ingestion, QC, and
#                    cross-source deduplication for TethysFlow assimilation
# ==============================================================================

using DataFrames
using Dates
using HTTP
using JSON
using Statistics

const CIOOS_ERDDAP_BASE_URL = "https://cioosatlantic.ca/erddap/tabledap"

"""
    CIOOS_DATASETS

Registry of CIOOS Atlantic ERDDAP tabledap datasets ingested by Tethys:
- `:azmp_ctd`: AZMP spring/fall rosette CTD profiles and fixed stations (1997+).
- `:ecosystem_survey_ctd`: Maritimes Region Ecosystem Survey CTD profiles (1996+).
- `:azmp_moored_ctd`: AZMP fixed mooring CTD time series (2000-2023).
"""
const CIOOS_DATASETS = Dict{Symbol, NamedTuple}(
    :azmp_ctd => (
        id = "bio_atlantic_zone_monitoring_program_ctd",
        source_label = "cioos_azmp_ctd",
        kind = :profile,
        priority = 1,
        has_qc_flags = true,
        start_year = 1997,
        columns = [
            "cruise_number", "station", "event_number", "profile_direction",
            "latitude", "longitude", "time", "depth", "PRESPR01", "QPRES_01",
            "TEMPP901", "TEMPS901", "TEMPPR01", "TEMPP681", "QTEMP_01",
            "TEMPP902", "TEMPS902", "TEMPPR02", "TEMPP682", "QTEMP_02",
            "PSALST01", "PSLTZZ01", "QPSAL_01",
            "PSALST02", "PSLTZZ02", "QPSAL_02",
        ],
    ),
    :ecosystem_survey_ctd => (
        id = "bio_maritimes_region_ecosystem_survey_ctd",
        source_label = "cioos_ecosystem_survey_ctd",
        kind = :profile,
        priority = 2,
        has_qc_flags = true,
        start_year = 1996,
        columns = [
            "cruise_number", "station", "event_number", "profile_direction",
            "latitude", "longitude", "time", "depth", "PRESPR01", "QPRES_01",
            "TEMPP901", "TEMPS901", "TEMPPR01", "TEMPP681", "QTEMP_01",
            "TEMPP902", "TEMPS902", "TEMPPR02", "TEMPP682", "QTEMP_02",
            "PSALST01", "PSLTZZ01", "QPSAL_01",
            "PSALST02", "PSLTZZ02", "QPSAL_02",
        ],
    ),
    :azmp_moored_ctd => (
        id = "bio_atlantic_zone_monitoring_program_moored_ctd",
        source_label = "cioos_azmp_moored_ctd",
        kind = :mooring,
        priority = 3,
        has_qc_flags = false,
        start_year = 2000,
        columns = [
            "station", "mooring_number", "instrument_offbottom_depth",
            "latitude", "longitude", "time", "depth", "PRESPR01",
            "TEMPP901", "TEMPPR01", "PSLTZZ01",
        ],
    ),
)

"""
    OBSERVATION_SOURCE_PRIORITY

Deterministic precedence order used when deduplicating overlapping temperature
and salinity observations across sources (lower rank wins).
"""
const OBSERVATION_SOURCE_PRIORITY = Dict{String, Int}(
    "cioos_azmp_ctd" => 1,
    "cioos_ecosystem_survey_ctd" => 2,
    "cioos_azmp_moored_ctd" => 3,
    "legacy_profile" => 4,
    "legacy_bottom_temperature" => 5,
)

# ------------------------------------------------------------------------------
# Physical helpers (UNESCO 1983)
# ------------------------------------------------------------------------------

"""
    seawater_freezing_point(S::Real, p_dbar::Real = 0.0) -> Float64

Seawater freezing temperature (°C) as a function of practical salinity `S` (PSU)
and pressure `p_dbar` (dbar) following UNESCO (1983).
"""
function seawater_freezing_point(S::Real, p_dbar::Real = 0.0)::Float64
    s = max(0.0, Float64(S))
    p = max(0.0, Float64(p_dbar))
    return -0.0575 * s + 1.710523e-3 * s^1.5 - 2.154996e-4 * s^2 - 7.53e-4 * p
end

"""
    pressure_to_depth_m(p_dbar::Real, lat_deg::Real) -> Float64

Convert sea pressure `p_dbar` (dbar) at latitude `lat_deg` (°N) to positive-down
depth in metres following Saunders & Fofonoff / UNESCO (1983).
"""
function pressure_to_depth_m(p_dbar::Real, lat_deg::Real)::Float64
    p = Float64(p_dbar)
    x = sind(Float64(lat_deg))^2
    gr = 9.780318 * (1.0 + (5.2788e-3 + 2.36e-5 * x) * x) + 1.092e-6 * p
    num = (((-1.82e-15 * p + 2.279e-10) * p - 2.2512e-5) * p + 9.72659) * p
    return num / gr
end

# ------------------------------------------------------------------------------
# ERDDAP tabledap URL builder and lightweight RFC-4180 CSV parser
# ------------------------------------------------------------------------------

function _percent_encode_constraint(s::AbstractString)::String
    out = IOBuffer()
    for b in codeunits(String(s))
        c = Char(b)
        if isletter(c) || isdigit(c) || c in ('-', '_', '.', '~', ':', 'T', 'Z')
            write(out, c)
        else
            write(out, '%', uppercase(string(b, base = 16, pad = 2)))
        end
    end
    return String(take!(out))
end

"""
    cioos_tabledap_url(dataset_key::Symbol, year::Integer;
                       lon_range = (-71.0, -53.0),
                       lat_range = (40.0, 48.5),
                       downward_only::Bool = true) -> String

Construct the ERDDAP `tabledap` `.csv` query URL for one calendar year of a
registered CIOOS Atlantic dataset with server-side column projection and
spatial-temporal constraints.
"""
function cioos_tabledap_url(
    dataset_key::Symbol,
    year::Integer;
    lon_range::Tuple{<:Real, <:Real} = (-71.0, -53.0),
    lat_range::Tuple{<:Real, <:Real} = (40.0, 48.5),
    downward_only::Bool = true,
)::String
    spec = get(CIOOS_DATASETS, dataset_key) do
        throw(ArgumentError(
            "Unknown CIOOS dataset $(repr(dataset_key)). " *
            "Available: $(sort(collect(keys(CIOOS_DATASETS))))."
        ))
    end
    lon_lo, lon_hi = Float64(lon_range[1]), Float64(lon_range[2])
    lat_lo, lat_hi = Float64(lat_range[1]), Float64(lat_range[2])
    (lon_lo < lon_hi && lat_lo < lat_hi) || throw(ArgumentError(
        "Invalid spatial bounds: lon=$(lon_range), lat=$(lat_range)."
    ))

    t_start = "$(year)-01-01T00:00:00Z"
    t_end = "$(year + 1)-01-01T00:00:00Z"
    cols = join(spec.columns, ",")

    constraints = String[
        "time>=" * t_start,
        "time<" * t_end,
        "latitude>=" * string(lat_lo),
        "latitude<=" * string(lat_hi),
        "longitude>=" * string(lon_lo),
        "longitude<=" * string(lon_hi),
    ]
    if spec.kind === :profile && downward_only
        push!(constraints, "profile_direction=\"downward\"")
    end
    query_constraints = join(
        [_percent_encode_constraint(c) for c in constraints], "&"
    )
    return "$(CIOOS_ERDDAP_BASE_URL)/$(spec.id).csv?$(cols)&$(query_constraints)"
end

function _split_csv_line(line::AbstractString)::Vector{String}
    fields = String[]
    buf = IOBuffer()
    in_quotes = false
    i = firstindex(line)
    last_i = lastindex(line)
    while i <= last_i
        c = line[i]
        if in_quotes
            if c == '"'
                ni = nextind(line, i)
                if ni <= last_i && line[ni] == '"'
                    write(buf, '"')
                    i = nextind(line, ni)
                    continue
                else
                    in_quotes = false
                end
            else
                write(buf, c)
            end
        else
            if c == '"'
                in_quotes = true
            elseif c == ','
                push!(fields, String(take!(buf)))
            elseif c != '\r'
                write(buf, c)
            end
        end
        i = nextind(line, i)
    end
    push!(fields, String(take!(buf)))
    return fields
end

function _parse_erddap_csv(body::AbstractString)::DataFrame
    lines = split(body, '\n')
    length(lines) < 3 && return DataFrame()
    header = _split_csv_line(lines[1])
    ncols = length(header)
    ncols == 0 && return DataFrame()

    # Row 2 in ERDDAP `.csv` responses contains units; data begins at row 3.
    col_data = [String[] for _ in 1:ncols]
    for k in 3:length(lines)
        ln = lines[k]
        isempty(ln) && continue
        (length(ln) == 1 && ln[1] == '\r') && continue
        row = _split_csv_line(ln)
        length(row) == ncols || continue
        @inbounds for j in 1:ncols
            push!(col_data[j], row[j])
        end
    end

    df = DataFrame()
    for j in 1:ncols
        df[!, Symbol(strip(header[j]))] = col_data[j]
    end
    return df
end

@inline function _parse_float(x)::Float64
    x === missing && return NaN
    x isa Real && return Float64(x)
    s = strip(String(x))
    (isempty(s) || s == "NaN" || s == "NA" || s == "null") && return NaN
    v = tryparse(Float64, s)
    return isnothing(v) ? NaN : v
end

@inline function _parse_int(x, default::Int = -1)::Int
    x === missing && return default
    x isa Integer && return Int(x)
    if x isa AbstractFloat
        return isfinite(x) ? round(Int, x) : default
    end
    s = strip(String(x))
    (isempty(s) || s == "NaN" || s == "NA") && return default
    v = tryparse(Int, s)
    if !isnothing(v)
        return v
    end
    vf = tryparse(Float64, s)
    return (!isnothing(vf) && isfinite(vf)) ? round(Int, vf) : default
end

@inline function _parse_iso_unix(x)::Float64
    x === missing && return NaN
    x isa Real && return Float64(x)
    if x isa DateTime
        return Dates.datetime2unix(x)
    end
    s = strip(String(x))
    isempty(s) && return NaN
    s_clean = replace(s, r"Z$" => "")
    s_clean = replace(s_clean, r"\.\d+$" => "")
    dt = tryparse(DateTime, s_clean)
    return isnothing(dt) ? NaN : Dates.datetime2unix(dt)
end

# ------------------------------------------------------------------------------
# Tier-1 Raw Acquisition
# ------------------------------------------------------------------------------

"""
    cioos_raw_dir(dataset_key::Symbol) -> String

Return the Tier-1 lakehouse directory for raw CIOOS ERDDAP yearly Parquet files:
`lakehouse/Tethys/raw/cioos/<dataset_key>`.
"""
function cioos_raw_dir(dataset_key::Symbol)::String
    haskey(CIOOS_DATASETS, dataset_key) || throw(ArgumentError(
        "Unknown CIOOS dataset $(repr(dataset_key))."
    ))
    return joinpath(store_root(), "raw", "cioos", string(dataset_key))
end

"""
    fetch_cioos_erddap_year(dataset_key::Symbol, year::Integer;
                            lon_range = (-71.0, -53.0),
                            lat_range = (40.0, 48.5),
                            output_dir = cioos_raw_dir(dataset_key),
                            force::Bool = false,
                            timeout::Int = 180) -> Union{Nothing, String}

Download one calendar year of a CIOOS Atlantic ERDDAP dataset via `tabledap`
and store it as `year=YYYY.parquet` under `output_dir`.

ERDDAP returns HTTP 404 when a time/space window matches zero rows; that case is
treated as an empty year (returning `nothing`), while transport and 5xx errors
propagate loudly.
"""
function fetch_cioos_erddap_year(
    dataset_key::Symbol,
    year::Integer;
    lon_range::Tuple{<:Real, <:Real} = (-71.0, -53.0),
    lat_range::Tuple{<:Real, <:Real} = (40.0, 48.5),
    output_dir::AbstractString = cioos_raw_dir(dataset_key),
    force::Bool = false,
    timeout::Int = 180,
)::Union{Nothing, String}
    mkpath(output_dir)
    out_path = joinpath(output_dir, "year=$(year).parquet")
    if !force && isfile(out_path)
        return out_path
    end

    url = cioos_tabledap_url(
        dataset_key, year; lon_range = lon_range, lat_range = lat_range
    )
    resp = try
        HTTP.get(url; read_idle_timeout = timeout, status_exception = false)
    catch err
        error("CIOOS ERDDAP request failed for $(dataset_key) year $(year): $(err)")
    end

    if resp.status == 404
        return nothing
    elseif resp.status != 200
        error(
            "CIOOS ERDDAP returned HTTP $(resp.status) for $(dataset_key) " *
            "year $(year): $(url)"
        )
    end

    df = _parse_erddap_csv(String(resp.body))
    nrow(df) == 0 && return nothing

    tmp_path = out_path * ".tmp"
    Tethys.Parquet2.writefile(tmp_path, df)
    mv(tmp_path, out_path; force = true)
    return out_path
end

"""
    fetch_cioos_erddap(dataset_key::Symbol, years;
                       lon_range = (-71.0, -53.0),
                       lat_range = (40.0, 48.5),
                       output_dir = cioos_raw_dir(dataset_key),
                       force::Bool = false,
                       refresh_current_year::Bool = true,
                       timeout::Int = 180,
                       verbose::Bool = true) -> Vector{String}

Incrementally fetch a sequence of calendar `years` for `dataset_key` into
`output_dir`, skipping already-cached past years unless `force = true`.
"""
function fetch_cioos_erddap(
    dataset_key::Symbol,
    years::AbstractVector{<:Integer};
    lon_range::Tuple{<:Real, <:Real} = (-71.0, -53.0),
    lat_range::Tuple{<:Real, <:Real} = (40.0, 48.5),
    output_dir::AbstractString = cioos_raw_dir(dataset_key),
    force::Bool = false,
    refresh_current_year::Bool = true,
    timeout::Int = 180,
    verbose::Bool = true,
)::Vector{String}
    cur_yr = Dates.year(Dates.today())
    saved = String[]
    for yr in years
        yr_force = force || (refresh_current_year && yr >= cur_yr)
        fp = fetch_cioos_erddap_year(
            dataset_key, yr;
            lon_range = lon_range,
            lat_range = lat_range,
            output_dir = output_dir,
            force = yr_force,
            timeout = timeout,
        )
        if !isnothing(fp)
            push!(saved, fp)
            verbose && println("  [cioos:$(dataset_key)] cached $(basename(fp))")
        elseif verbose
            println("  [cioos:$(dataset_key)] year=$(yr): no matching rows")
        end
    end
    return saved
end

# ------------------------------------------------------------------------------
# Cleaning, P01 Coalescing, Despiking, and Thinning
# ------------------------------------------------------------------------------

@inline _iode_ok(flag::Int, allow_zero::Bool = false)::Bool =
    flag == 1 || flag == 5 || (allow_zero && flag == 0)

function _coalesce_temperature(df::DataFrame, i::Int, has_qc::Bool)::Float64
    cols = propertynames(df)
    q1_ok = !has_qc || !(:QTEMP_01 in cols) || _iode_ok(_parse_int(df[i, :QTEMP_01], 1))
    if q1_ok
        for c in (:TEMPP901, :TEMPS901, :TEMPPR01)
            if c in cols
                v = _parse_float(df[i, c])
                isfinite(v) && return v
            end
        end
        if :TEMPP681 in cols
            v = _parse_float(df[i, :TEMPP681])
            isfinite(v) && return 0.99976 * v
        end
    end
    q2_ok = !has_qc || !(:QTEMP_02 in cols) || _iode_ok(_parse_int(df[i, :QTEMP_02], 9))
    if q2_ok
        for c in (:TEMPP902, :TEMPS902, :TEMPPR02)
            if c in cols
                v = _parse_float(df[i, c])
                isfinite(v) && return v
            end
        end
        if :TEMPP682 in cols
            v = _parse_float(df[i, :TEMPP682])
            isfinite(v) && return 0.99976 * v
        end
    end
    return NaN
end

function _coalesce_salinity(df::DataFrame, i::Int, has_qc::Bool)::Float64
    cols = propertynames(df)
    q1_ok = !has_qc || !(:QPSAL_01 in cols) || _iode_ok(_parse_int(df[i, :QPSAL_01], 1))
    if q1_ok
        for c in (:PSALST01, :PSLTZZ01)
            if c in cols
                v = _parse_float(df[i, c])
                isfinite(v) && return v
            end
        end
    end
    q2_ok = !has_qc || !(:QPSAL_02 in cols) || _iode_ok(_parse_int(df[i, :QPSAL_02], 9))
    if q2_ok
        for c in (:PSALST02, :PSLTZZ02)
            if c in cols
                v = _parse_float(df[i, c])
                isfinite(v) && return v
            end
        end
    end
    return NaN
end

function _coalesce_depth(df::DataFrame, i::Int, lat::Float64, has_qc::Bool)::Float64
    cols = propertynames(df)
    qp_ok = !has_qc || !(:QPRES_01 in cols) ||
            _iode_ok(_parse_int(df[i, :QPRES_01], 1), true)
    qp_ok || return NaN
    if :depth in cols
        d = _parse_float(df[i, :depth])
        (isfinite(d) && d >= 0.0) && return d
    end
    if :PRESPR01 in cols
        p = _parse_float(df[i, :PRESPR01])
        (isfinite(p) && p >= 0.0) && return pressure_to_depth_m(p, lat)
    end
    return NaN
end

"""
    clean_cioos_observations(df::DataFrame, dataset_key::Symbol;
                             t_max::Real = 30.0,
                             s_min::Real = 10.0,
                             s_max::Real = 38.0,
                             max_depth_m::Real = 6000.0) -> DataFrame

Harmonize and quality-control a raw CIOOS ERDDAP `DataFrame` into the canonical
TethysFlow observation schema:
`lon, lat, time_unix, depth, temperature, salinity, source, station_id, cast_id, yr`.

Applies SeaDataNet P01 variable coalescing (ITS-90 priority, IPTS-68 conversion,
secondary sensor fallback), IODE QC flag filtering (`1` or `5`), UNESCO freezing-point
lower bounds, and physical salinity/depth range checks.
"""
function clean_cioos_observations(
    df::DataFrame,
    dataset_key::Symbol;
    t_max::Real = 30.0,
    s_min::Real = 10.0,
    s_max::Real = 38.0,
    max_depth_m::Real = 6000.0,
)::DataFrame
    spec = get(CIOOS_DATASETS, dataset_key) do
        throw(ArgumentError("Unknown CIOOS dataset $(repr(dataset_key))."))
    end
    n = nrow(df)
    empty_out = DataFrame(
        lon = Float64[], lat = Float64[], time_unix = Float64[],
        depth = Float64[], temperature = Float64[], salinity = Float64[],
        source = String[], station_id = String[], cast_id = String[],
        yr = Int32[],
    )
    n == 0 && return empty_out

    cols = propertynames(df)
    has_dir = :profile_direction in cols
    has_station = :station in cols
    has_cruise = :cruise_number in cols
    has_event = :event_number in cols

    lons = Float64[]
    lats = Float64[]
    times = Float64[]
    depths = Float64[]
    temps = Float64[]
    sals = Float64[]
    sources = String[]
    stations = String[]
    casts = String[]
    yrs = Int32[]

    sizehint!(lons, n)
    sizehint!(lats, n)
    sizehint!(times, n)
    sizehint!(depths, n)
    sizehint!(temps, n)
    sizehint!(sals, n)

    for i in 1:n
        if spec.kind === :profile && has_dir
            dir_s = lowercase(strip(string(coalesce(df[i, :profile_direction], ""))))
            (!isempty(dir_s) && dir_s != "downward") && continue
        end

        lo = _parse_float(df[i, :longitude])
        la = _parse_float(df[i, :latitude])
        tu = _parse_iso_unix(df[i, :time])
        (isfinite(lo) && isfinite(la) && isfinite(tu)) || continue
        (-180.0 <= lo <= 180.0 && -90.0 <= la <= 90.0) || continue

        dp = _coalesce_depth(df, i, la, spec.has_qc_flags)
        (isfinite(dp) && 0.0 <= dp <= Float64(max_depth_m)) || continue

        t_val = _coalesce_temperature(df, i, spec.has_qc_flags)
        s_val = _coalesce_salinity(df, i, spec.has_qc_flags)

        if isfinite(s_val) && !(Float64(s_min) <= s_val <= Float64(s_max))
            s_val = NaN
        end
        if isfinite(t_val)
            s_for_freeze = isfinite(s_val) ? s_val : 35.0
            t_freeze = seawater_freezing_point(s_for_freeze, dp)
            if !(t_freeze - 0.1 <= t_val <= Float64(t_max))
                t_val = NaN
            end
        end

        (isfinite(t_val) || isfinite(s_val)) || continue

        st = has_station ? strip(string(coalesce(df[i, :station], ""))) : ""
        cr = has_cruise ? strip(string(coalesce(df[i, :cruise_number], ""))) : ""
        ev = has_event ? strip(string(coalesce(df[i, :event_number], ""))) : ""
        cid = if spec.kind === :profile
            if !isempty(cr) && !isempty(ev)
                "$(cr)_$(ev)"
            else
                "$(round(lo, digits=2))_$(round(la, digits=2))_$(floor(Int64, tu / 3600.0))"
            end
        else
            "$(st)_$(round(Int, dp))"
        end

        push!(lons, lo)
        push!(lats, la)
        push!(times, tu)
        push!(depths, dp)
        push!(temps, t_val)
        push!(sals, s_val)
        push!(sources, spec.source_label)
        push!(stations, st)
        push!(casts, cid)
        push!(yrs, Int32(Dates.year(Dates.unix2datetime(tu))))
    end

    return DataFrame(
        lon = lons, lat = lats, time_unix = times, depth = depths,
        temperature = temps, salinity = sals, source = sources,
        station_id = stations, cast_id = casts, yr = yrs,
    )
end

"""
    despike_mooring_series(df::DataFrame;
                           window_hours::Real = 48.0,
                           mad_threshold::Real = 4.5,
                           min_mad_t::Real = 0.25,
                           min_mad_s::Real = 0.15) -> DataFrame

Apply a rolling-median MAD despiker to unflagged moored CTD series grouped by
`(station_id, round(depth))`. Spurious values are replaced with `NaN`; rows
where both temperature and salinity become `NaN` are dropped.
"""
function despike_mooring_series(
    df::DataFrame;
    window_hours::Real = 48.0,
    mad_threshold::Real = 4.5,
    min_mad_t::Real = 0.25,
    min_mad_s::Real = 0.15,
)::DataFrame
    nrow(df) == 0 && return copy(df)
    half_win = 0.5 * Float64(window_hours) * 3600.0
    out = copy(df)
    out.temperature = Float64.(out.temperature)
    out.salinity = Float64.(out.salinity)

    groups = Dict{Tuple{String, Int}, Vector{Int}}()
    for i in 1:nrow(out)
        key = (String(out.station_id[i]), round(Int, out.depth[i]))
        push!(get!(groups, key, Int[]), i)
    end

    function _despike_col!(vals::Vector{Float64}, idxs::Vector{Int},
                           times::Vector{Float64}, min_mad::Float64)
        n = length(idxs)
        n < 5 && return
        sort!(idxs; by = k -> times[k])
        orig = Float64[vals[k] for k in idxs]
        lo = 1
        hi = 1
        win_buf = Float64[]
        for pos in 1:n
            v = orig[pos]
            isfinite(v) || continue
            t_cur = times[idxs[pos]]
            while lo < n && times[idxs[lo]] < t_cur - half_win
                lo += 1
            end
            while hi < n && times[idxs[hi + 1]] <= t_cur + half_win
                hi += 1
            end
            empty!(win_buf)
            for j in lo:hi
                vj = orig[j]
                isfinite(vj) && push!(win_buf, vj)
            end
            length(win_buf) < 5 && continue
            med = median(win_buf)
            mad_val = max(min_mad, 1.4826 * median(abs.(win_buf .- med)))
            if abs(v - med) > Float64(mad_threshold) * mad_val
                vals[idxs[pos]] = NaN
            end
        end
    end

    t_vec = Float64.(out.time_unix)
    for idxs in values(groups)
        _despike_col!(out.temperature, idxs, t_vec, Float64(min_mad_t))
        _despike_col!(out.salinity, idxs, t_vec, Float64(min_mad_s))
    end

    keep = [isfinite(out.temperature[i]) || isfinite(out.salinity[i]) for i in 1:nrow(out)]
    return out[keep, :]
end

"""
    aggregate_mooring_observations(df::DataFrame;
                                   interval_hours::Real = 24.0,
                                   min_samples::Int = 4) -> DataFrame

Aggregate high-frequency moored observations onto regular `interval_hours`
bins per `(station_id, round(depth))` to suppress internal-tide aliasing and
prevent fixed moorings from overwhelming shipboard surveys during nudging.
"""
function aggregate_mooring_observations(
    df::DataFrame;
    interval_hours::Real = 24.0,
    min_samples::Int = 4,
)::DataFrame
    nrow(df) == 0 && return copy(df)
    dt_sec = Float64(interval_hours) * 3600.0
    dt_sec > 0 || throw(ArgumentError("interval_hours must be positive."))

    buckets = Dict{Tuple{String, Int, Int64}, Vector{Int}}()
    for i in 1:nrow(df)
        b = floor(Int64, df.time_unix[i] / dt_sec)
        key = (String(df.station_id[i]), round(Int, df.depth[i]), b)
        push!(get!(buckets, key, Int[]), i)
    end

    lons = Float64[]
    lats = Float64[]
    times = Float64[]
    depths = Float64[]
    temps = Float64[]
    sals = Float64[]
    sources = String[]
    stations = String[]
    casts = String[]
    yrs = Int32[]

    for (key, idxs) in buckets
        length(idxs) >= min_samples || continue
        st, d_int, b = key
        t_vals = Float64[df.temperature[k] for k in idxs if isfinite(df.temperature[k])]
        s_vals = Float64[df.salinity[k] for k in idxs if isfinite(df.salinity[k])]
        t_mean = length(t_vals) >= min_samples ? mean(t_vals) : NaN
        s_mean = length(s_vals) >= min_samples ? mean(s_vals) : NaN
        (isfinite(t_mean) || isfinite(s_mean)) || continue

        t_center = (Float64(b) + 0.5) * dt_sec
        push!(lons, mean(df.lon[k] for k in idxs))
        push!(lats, mean(df.lat[k] for k in idxs))
        push!(times, t_center)
        push!(depths, mean(df.depth[k] for k in idxs))
        push!(temps, t_mean)
        push!(sals, s_mean)
        push!(sources, String(df.source[idxs[1]]))
        push!(stations, st)
        push!(casts, "$(st)_$(d_int)_$(b)")
        push!(yrs, Int32(Dates.year(Dates.unix2datetime(t_center))))
    end

    res = DataFrame(
        lon = lons, lat = lats, time_unix = times, depth = depths,
        temperature = temps, salinity = sals, source = sources,
        station_id = stations, cast_id = casts, yr = yrs,
    )
    sort!(res, [:time_unix, :station_id, :depth])
    return res
end

"""
    thin_profile_observations(df::DataFrame; vertical_bin_m::Real = 5.0) -> DataFrame

Bin-average high-resolution (e.g., 1 dbar) CTD rosette casts onto uniform
`vertical_bin_m` depth bins per `(source, cast_id)` so individual casts do not
over-weight vertical assimilation stencils.
"""
function thin_profile_observations(
    df::DataFrame;
    vertical_bin_m::Real = 5.0,
)::DataFrame
    nrow(df) == 0 && return copy(df)
    dz = Float64(vertical_bin_m)
    dz > 0 || throw(ArgumentError("vertical_bin_m must be positive."))

    buckets = Dict{Tuple{String, String, Int}, Vector{Int}}()
    for i in 1:nrow(df)
        z_bin = floor(Int, df.depth[i] / dz)
        key = (String(df.source[i]), String(df.cast_id[i]), z_bin)
        push!(get!(buckets, key, Int[]), i)
    end

    lons = Float64[]
    lats = Float64[]
    times = Float64[]
    depths = Float64[]
    temps = Float64[]
    sals = Float64[]
    sources = String[]
    stations = String[]
    casts = String[]
    yrs = Int32[]

    for (key, idxs) in buckets
        src, cid, _ = key
        t_vals = Float64[df.temperature[k] for k in idxs if isfinite(df.temperature[k])]
        s_vals = Float64[df.salinity[k] for k in idxs if isfinite(df.salinity[k])]
        t_mean = isempty(t_vals) ? NaN : mean(t_vals)
        s_mean = isempty(s_vals) ? NaN : mean(s_vals)
        (isfinite(t_mean) || isfinite(s_mean)) || continue

        t_avg = mean(df.time_unix[k] for k in idxs)
        push!(lons, mean(df.lon[k] for k in idxs))
        push!(lats, mean(df.lat[k] for k in idxs))
        push!(times, t_avg)
        push!(depths, mean(df.depth[k] for k in idxs))
        push!(temps, t_mean)
        push!(sals, s_mean)
        push!(sources, src)
        push!(stations, String(df.station_id[idxs[1]]))
        push!(casts, cid)
        push!(yrs, Int32(Dates.year(Dates.unix2datetime(t_avg))))
    end

    res = DataFrame(
        lon = lons, lat = lats, time_unix = times, depth = depths,
        temperature = temps, salinity = sals, source = sources,
        station_id = stations, cast_id = casts, yr = yrs,
    )
    sort!(res, [:time_unix, :cast_id, :depth])
    return res
end

"""
    extract_bottom_from_profiles(df::DataFrame; min_depth_m::Real = 10.0) -> DataFrame

Extract the deepest valid observation from each CTD profile cast (`cast_id`)
with depth `>= min_depth_m` for inclusion in the bottom-observation store.
"""
function extract_bottom_from_profiles(
    df::DataFrame;
    min_depth_m::Real = 10.0,
)::DataFrame
    nrow(df) == 0 && return copy(df)
    deepest = Dict{Tuple{String, String}, Int}()
    for i in 1:nrow(df)
        df.depth[i] >= Float64(min_depth_m) || continue
        key = (String(df.source[i]), String(df.cast_id[i]))
        prev = get(deepest, key, 0)
        if prev == 0 || df.depth[i] > df.depth[prev]
            deepest[key] = i
        end
    end
    idxs = sort!(collect(values(deepest)))
    return df[idxs, :]
end

# ------------------------------------------------------------------------------
# Cross-Source Deduplication
# ------------------------------------------------------------------------------

"""
    deduplicate_observations(dfs::AbstractVector{DataFrame};
                             dlon::Real = 0.01,
                             dlat::Real = 0.01,
                             dt_sec::Real = 3600.0,
                             dz_m::Real = 2.0,
                             conflict_dt_c::Real = 1.0,
                             priority::AbstractDict{String, Int} = OBSERVATION_SOURCE_PRIORITY)
        -> (data::DataFrame, audit::Dict{String, Any})

Combine and deduplicate observations from multiple sources using a deterministic
spatio-temporal bucket `(round(lon/dlon), round(lat/dlat), floor(time_unix/dt_sec),
round(depth/dz_m))`.

Within each bucket, the observation from the highest-priority source (lowest
rank in `priority`) is retained; ties prefer records with both finite temperature
and finite salinity. Returns `(deduplicated_df, audit_dict)` where `audit_dict`
records total input rows, retained rows, dropped duplicates, per-source counts,
median `|ΔT|` across overlapping records, and conflicts exceeding `conflict_dt_c`.
"""
function deduplicate_observations(
    dfs::AbstractVector{DataFrame};
    dlon::Real = 0.01,
    dlat::Real = 0.01,
    dt_sec::Real = 3600.0,
    dz_m::Real = 2.0,
    conflict_dt_c::Real = 1.0,
    priority::AbstractDict{String, Int} = OBSERVATION_SOURCE_PRIORITY,
)
    nonempty = filter(d -> nrow(d) > 0, dfs)
    empty_df = DataFrame(
        lon = Float64[], lat = Float64[], time_unix = Float64[],
        depth = Float64[], temperature = Float64[], salinity = Float64[],
        source = String[], station_id = String[], cast_id = String[],
        yr = Int32[],
    )
    if isempty(nonempty)
        audit = Dict{String, Any}(
            "n_input" => 0, "n_kept" => 0, "n_duplicates_dropped" => 0,
            "n_conflicts" => 0, "median_abs_dt" => nothing,
            "kept_by_source" => Dict{String, Int}(),
            "input_by_source" => Dict{String, Int}(),
        )
        return (data = empty_df, audit = audit)
    end

    combined = vcat(nonempty...; cols = :union)
    for (col, T, def) in (
        (:station_id, String, ""),
        (:cast_id, String, ""),
        (:salinity, Float64, NaN),
    )
        if !(col in propertynames(combined))
            combined[!, col] = fill(def, nrow(combined))
        else
            combined[!, col] = [ismissing(v) ? def : T(v) for v in combined[!, col]]
        end
    end

    n_in = nrow(combined)
    input_by_source = Dict{String, Int}()
    buckets = Dict{NTuple{4, Int64}, Vector{Int}}()

    for i in 1:n_in
        src = String(combined.source[i])
        input_by_source[src] = get(input_by_source, src, 0) + 1
        key = (
            round(Int64, combined.lon[i] / Float64(dlon)),
            round(Int64, combined.lat[i] / Float64(dlat)),
            floor(Int64, combined.time_unix[i] / Float64(dt_sec)),
            round(Int64, combined.depth[i] / Float64(dz_m)),
        )
        push!(get!(buckets, key, Int[]), i)
    end

    kept_idxs = Int[]
    sizehint!(kept_idxs, length(buckets))
    kept_by_source = Dict{String, Int}()
    abs_dts = Float64[]
    n_conflicts = 0
    # Signed pairwise differences: other - ref, keyed by "other|vs|ref"
    pair_dt = Dict{String, Vector{Float64}}()
    pair_ds = Dict{String, Vector{Float64}}()
    sub_dt = Dict{String, Vector{Float64}}()

    for idxs in values(buckets)
        best_i = idxs[1]
        best_rank = get(priority, String(combined.source[best_i]), 99)
        best_both = isfinite(combined.temperature[best_i]) &&
                    isfinite(combined.salinity[best_i])
        for k in 2:length(idxs)
            idx = idxs[k]
            r = get(priority, String(combined.source[idx]), 99)
            both = isfinite(combined.temperature[idx]) &&
                   isfinite(combined.salinity[idx])
            if r < best_rank ||
               (r == best_rank && both && !best_both) ||
               (r == best_rank && both == best_both &&
                combined.time_unix[idx] < combined.time_unix[best_i])
                best_i = idx
                best_rank = r
                best_both = both
            end
        end
        push!(kept_idxs, best_i)
        ref_src = String(combined.source[best_i])
        kept_by_source[ref_src] = get(kept_by_source, ref_src, 0) + 1

        if length(idxs) > 1
            t_best = combined.temperature[best_i]
            s_best = combined.salinity[best_i]
            for idx in idxs
                idx == best_i && continue
                oth_src = String(combined.source[idx])
                oth_st = String(combined.station_id[idx])
                pkey = "$(oth_src) vs $(ref_src)"
                t_other = combined.temperature[idx]
                if isfinite(t_best) && isfinite(t_other)
                    diff_t = t_other - t_best
                    dt_abs = abs(diff_t)
                    push!(abs_dts, dt_abs)
                    dt_abs > Float64(conflict_dt_c) && (n_conflicts += 1)
                    if oth_src != ref_src
                        push!(get!(pair_dt, pkey, Float64[]), diff_t)
                        if !isempty(oth_st)
                            skey = "$(oth_src):$(oth_st) vs $(ref_src)"
                            push!(get!(sub_dt, skey, Float64[]), diff_t)
                        end
                    end
                end
                s_other = combined.salinity[idx]
                if isfinite(s_best) && isfinite(s_other) && oth_src != ref_src
                    push!(get!(pair_ds, pkey, Float64[]), s_other - s_best)
                end
            end
        end
    end

    sort!(kept_idxs; by = i -> (combined.time_unix[i], combined.lon[i], combined.depth[i]))
    out_df = combined[kept_idxs, [
        :lon, :lat, :time_unix, :depth, :temperature, :salinity,
        :source, :station_id, :cast_id, :yr,
    ]]

    function _summarize_diffs(d::Dict{String, Vector{Float64}}, thresh::Float64)
        out = Dict{String, Any}()
        for (k, v) in d
            isempty(v) && continue
            out[k] = Dict{String, Any}(
                "n_pairs" => length(v),
                "mean_bias" => mean(v),
                "median_bias" => median(v),
                "rmse" => sqrt(mean(x -> x * x, v)),
                "n_conflicts" => count(x -> abs(x) > thresh, v),
            )
        end
        return out
    end

    audit = Dict{String, Any}(
        "n_input" => n_in,
        "n_kept" => nrow(out_df),
        "n_duplicates_dropped" => n_in - nrow(out_df),
        "n_conflicts" => n_conflicts,
        "median_abs_dt" => isempty(abs_dts) ? nothing : median(abs_dts),
        "kept_by_source" => kept_by_source,
        "input_by_source" => input_by_source,
        "pairwise_bias_T" => _summarize_diffs(pair_dt, Float64(conflict_dt_c)),
        "pairwise_bias_S" => _summarize_diffs(pair_ds, 0.5),
        "subsource_bias_T" => _summarize_diffs(sub_dt, Float64(conflict_dt_c)),
    )
    return (data = out_df, audit = audit)
end

"""
    apply_source_bias_correction!(df::DataFrame;
                                  bias_T = Dict{String, Float64}(),
                                  bias_S = Dict{String, Float64}()) -> DataFrame

Subtract known additive per-source or per-`source:station_id` sensor biases
(`T_adj = T - b_T`, `S_adj = S - b_S`) from an observation `DataFrame` in place.

Specific `"source:station_id"` keys take precedence over broad `"source"` keys,
allowing individual legacy survey projects (e.g., `"legacy_bottom_temperature:Shrimp Survey"`)
or specific mooring deployments to be bias-corrected independently.
"""
function apply_source_bias_correction!(
    df::DataFrame;
    bias_T::AbstractDict{<:AbstractString, <:Real} = Dict{String, Float64}(),
    bias_S::AbstractDict{<:AbstractString, <:Real} = Dict{String, Float64}(),
)::DataFrame
    (isempty(bias_T) && isempty(bias_S)) && return df
    has_st = :station_id in propertynames(df)
    has_T = :temperature in propertynames(df)
    has_S = :salinity in propertynames(df)

    @inbounds for i in 1:nrow(df)
        src = String(df.source[i])
        st = has_st ? String(df.station_id[i]) : ""
        sub_key = isempty(st) ? "" : "$(src):$(st)"

        if has_T && !isempty(bias_T) && isfinite(df.temperature[i])
            b = if !isempty(sub_key) && haskey(bias_T, sub_key)
                Float64(bias_T[sub_key])
            elseif haskey(bias_T, src)
                Float64(bias_T[src])
            else
                0.0
            end
            b != 0.0 && (df.temperature[i] -= b)
        end

        if has_S && !isempty(bias_S) && isfinite(df.salinity[i])
            b = if !isempty(sub_key) && haskey(bias_S, sub_key)
                Float64(bias_S[sub_key])
            elseif haskey(bias_S, src)
                Float64(bias_S[src])
            else
                0.0
            end
            b != 0.0 && (df.salinity[i] -= b)
        end
    end
    return df
end

# ------------------------------------------------------------------------------
# Legacy Bottom-Temperature Adapter & Unified Lakehouse Builder
# ------------------------------------------------------------------------------

"""
    load_cleaned_legacy_bottom_temperature(; years = nothing,
                                           lon_range = nothing,
                                           lat_range = nothing,
                                           t_max::Real = 30.0) -> DataFrame

Load `scotian_shelf_bottom_temperature_surveys_1970_2025.parquet` from the
Tier-1 Tethys lakehouse, apply physical range QC (`T >= T_freeze - 0.1` and
`T <= t_max`, `z >= 0`), and adapt it to the canonical TethysFlow observation
schema with `source = "legacy_bottom_temperature"`.
"""
function load_cleaned_legacy_bottom_temperature(;
    years::Union{Nothing, AbstractVector{<:Integer}} = nothing,
    lon_range::Union{Nothing, Tuple{<:Real, <:Real}} = nothing,
    lat_range::Union{Nothing, Tuple{<:Real, <:Real}} = nothing,
    t_max::Real = 30.0,
)::DataFrame
    df = load_bottom_temperature_points()
    yr_set = isnothing(years) ? nothing : Set{Int}(years)

    lons = Float64[]
    lats = Float64[]
    times = Float64[]
    depths = Float64[]
    temps = Float64[]
    sals = Float64[]
    sources = String[]
    stations = String[]
    casts = String[]
    yrs = Int32[]

    for i in 1:nrow(df)
        lo = _parse_float(df[i, :lon])
        la = _parse_float(df[i, :lat])
        t_val = _parse_float(df[i, :t])
        dp = _parse_float(df[i, :z])
        (isfinite(lo) && isfinite(la) && isfinite(t_val) && isfinite(dp)) || continue
        dp >= 0.0 || continue
        if !isnothing(lon_range) && !(lon_range[1] <= lo <= lon_range[2])
            continue
        end
        if !isnothing(lat_range) && !(lat_range[1] <= la <= lat_range[2])
            continue
        end

        dt_raw = df[i, :date]
        tu = _parse_iso_unix(dt_raw)
        isfinite(tu) || continue
        yr_i = Dates.year(Dates.unix2datetime(tu))
        (!isnothing(yr_set) && !(yr_i in yr_set)) && continue

        t_freeze = seawater_freezing_point(35.0, dp)
        (t_freeze - 0.1 <= t_val <= Float64(t_max)) || continue

        proj = string(coalesce(df[i, :project], "legacy"))
        push!(lons, lo)
        push!(lats, la)
        push!(times, tu)
        push!(depths, dp)
        push!(temps, t_val)
        push!(sals, NaN)
        push!(sources, "legacy_bottom_temperature")
        push!(stations, proj)
        push!(casts, "$(proj)_$(round(lo, digits=2))_$(round(la, digits=2))_$(yr_i)")
        push!(yrs, Int32(yr_i))
    end

    return DataFrame(
        lon = lons, lat = lats, time_unix = times, depth = depths,
        temperature = temps, salinity = sals, source = sources,
        station_id = stations, cast_id = casts, yr = yrs,
    )
end

function _write_yearly_parquet_partitions(df::DataFrame, dst_dir::AbstractString)::Vector{String}
    mkpath(dst_dir)
    written = String[]
    nrow(df) == 0 && return written
    for sub in groupby(df, :yr)
        yr_val = Int(sub.yr[1])
        out_path = joinpath(dst_dir, "year=$(yr_val).parquet")
        tmp_path = out_path * ".tmp"
        Tethys.Parquet2.writefile(tmp_path, DataFrame(sub))
        mv(tmp_path, out_path; force = true)
        push!(written, out_path)
    end
    return sort!(written)
end

"""
    build_tethysflow_observation_store(; years,
                                       lon_range = (-71.0, -53.0),
                                       lat_range = (40.0, 48.5),
                                       output_dir = store_path("ingested", "observations"),
                                       fetch_missing::Bool = false,
                                       include_legacy_bottom::Bool = true,
                                       vertical_bin_m::Real = 5.0,
                                       mooring_interval_hours::Real = 24.0,
                                       verbose::Bool = true) -> Dict{String, Any}

Assemble cleaned, thinned, and deduplicated year-partitioned Parquet observation
stores (`profiles/`, `bottom/`, and `moorings/`) under `output_dir` ready for
`TethysFlow.load_observation_store`, together with `deduplication_audit.json`.

Moorings are kept in a dedicated `moorings/` partition so `TethysFlow` can
either reserve them as independent continuous Eulerian groundtruth or assimilate
them with a separate observation error variance and block-level holdout.
"""
function build_tethysflow_observation_store(;
    years::AbstractVector{<:Integer},
    lon_range::Tuple{<:Real, <:Real} = (-71.0, -53.0),
    lat_range::Tuple{<:Real, <:Real} = (40.0, 48.5),
    output_dir::AbstractString = joinpath(store_root(), "ingested", "observations"),
    fetch_missing::Bool = false,
    include_legacy_bottom::Bool = true,
    vertical_bin_m::Real = 5.0,
    mooring_interval_hours::Real = 24.0,
    bias_T::AbstractDict{<:AbstractString, <:Real} = Dict{String, Float64}(),
    bias_S::AbstractDict{<:AbstractString, <:Real} = Dict{String, Float64}(),
    verbose::Bool = true,
)::Dict{String, Any}
    if fetch_missing
        for key in (:azmp_ctd, :ecosystem_survey_ctd, :azmp_moored_ctd)
            fetch_cioos_erddap(
                key, years;
                lon_range = lon_range, lat_range = lat_range, verbose = verbose
            )
        end
    end

    profile_parts = DataFrame[]
    bottom_parts = DataFrame[]
    mooring_parts = DataFrame[]

    for key in (:azmp_ctd, :ecosystem_survey_ctd)
        rdir = cioos_raw_dir(key)
        for yr in years
            fp = joinpath(rdir, "year=$(yr).parquet")
            isfile(fp) || continue
            raw_df = DataFrame(Tethys.Parquet2.Dataset(fp); copycols = false)
            cleaned = clean_cioos_observations(raw_df, key)
            nrow(cleaned) == 0 && continue
            thinned = thin_profile_observations(cleaned; vertical_bin_m = vertical_bin_m)
            push!(profile_parts, thinned)
            push!(bottom_parts, extract_bottom_from_profiles(thinned))
        end
    end

    mdir = cioos_raw_dir(:azmp_moored_ctd)
    for yr in years
        fp = joinpath(mdir, "year=$(yr).parquet")
        isfile(fp) || continue
        raw_df = DataFrame(Tethys.Parquet2.Dataset(fp); copycols = false)
        cleaned = clean_cioos_observations(raw_df, :azmp_moored_ctd)
        nrow(cleaned) == 0 && continue
        despiked = despike_mooring_series(cleaned)
        agg = aggregate_mooring_observations(
            despiked; interval_hours = mooring_interval_hours
        )
        nrow(agg) > 0 && push!(mooring_parts, agg)
    end

    if include_legacy_bottom && isfile(joinpath(raw_data_dir(), BIODATA_RAW[:bottom_temperature]))
        leg_bot = load_cleaned_legacy_bottom_temperature(
            years = years, lon_range = lon_range, lat_range = lat_range
        )
        nrow(leg_bot) > 0 && push!(bottom_parts, leg_bot)
    end

    prof_dedup = deduplicate_observations(profile_parts)
    bot_dedup = deduplicate_observations(bottom_parts)
    moor_dedup = deduplicate_observations(mooring_parts)

    if !isempty(bias_T) || !isempty(bias_S)
        apply_source_bias_correction!(prof_dedup.data; bias_T = bias_T, bias_S = bias_S)
        apply_source_bias_correction!(bot_dedup.data; bias_T = bias_T, bias_S = bias_S)
        apply_source_bias_correction!(moor_dedup.data; bias_T = bias_T, bias_S = bias_S)
    end

    prof_files = _write_yearly_parquet_partitions(
        prof_dedup.data, joinpath(output_dir, "profiles")
    )
    bot_files = _write_yearly_parquet_partitions(
        bot_dedup.data, joinpath(output_dir, "bottom")
    )
    moor_files = _write_yearly_parquet_partitions(
        moor_dedup.data, joinpath(output_dir, "moorings")
    )

    audit = Dict{String, Any}(
        "created_utc" => string(Dates.now(Dates.UTC)),
        "years" => collect(Int, years),
        "lon_range" => [Float64(lon_range[1]), Float64(lon_range[2])],
        "lat_range" => [Float64(lat_range[1]), Float64(lat_range[2])],
        "vertical_bin_m" => Float64(vertical_bin_m),
        "mooring_interval_hours" => Float64(mooring_interval_hours),
        "profiles" => merge(prof_dedup.audit, Dict("files" => basename.(prof_files))),
        "bottom" => merge(bot_dedup.audit, Dict("files" => basename.(bot_files))),
        "moorings" => merge(moor_dedup.audit, Dict("files" => basename.(moor_files))),
    )
    mkpath(output_dir)
    open(joinpath(output_dir, "deduplication_audit.json"), "w") do io
        JSON.print(io, audit, 2)
    end

    if verbose
        println("Built TethysFlow observation store at $(output_dir):")
        println("  profiles: $(prof_dedup.audit["n_kept"]) kept " *
                "($(prof_dedup.audit["n_duplicates_dropped"]) dupes dropped)")
        println("  bottom:   $(bot_dedup.audit["n_kept"]) kept " *
                "($(bot_dedup.audit["n_duplicates_dropped"]) dupes dropped)")
        println("  moorings: $(moor_dedup.audit["n_kept"]) kept " *
                "($(moor_dedup.audit["n_duplicates_dropped"]) dupes dropped)")
    end
    return audit
end
