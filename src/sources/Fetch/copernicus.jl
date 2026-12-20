"""
    copernicus.jl

Copernicus Marine and Climate Data Store integration for geospatial data retrieval.

This module provides functions to fetch data from Copernicus Marine Service (CMEMS)
and Copernicus Climate Data Store (CDS) using their respective CLI tools.
"""
module Copernicus

using Downloads
using NCDatasets
using Base64
using Dates

# Dataset IDs the subset command accepts. A product ID such as GLOBAL_MULTIYEAR_PHY_001_030
# is not a dataset ID: the CLI answers it with DatasetNotFound. The alias map keeps the old
# spelling working for callers that already pass it.
const CMEMS_DATASET_IDS = [
    "cmems_mod_glo_phy_my_0.083deg_P1M-m",
    "cmems_mod_glo_phy_my_0.083deg_P1D-m",
]

const CMEMS_PRODUCT_ALIASES = Dict(
    "GLOBAL_MULTIYEAR_PHY_001_030" => "cmems_mod_glo_phy_my_0.083deg_P1M-m",
)

"""
    _resolve_cmems_dataset_id(dataset_id) -> String

The dataset ID to hand to `copernicusmarine subset`.

Known product IDs are mapped through `CMEMS_PRODUCT_ALIASES`; anything that is not a
`cmems_mod_*` dataset ID is rejected with the catalogue command that lists valid ones,
rather than being passed through to fail as `DatasetNotFound` inside the CLI.
"""
function _resolve_cmems_dataset_id(dataset_id::AbstractString)
    resolved = get(CMEMS_PRODUCT_ALIASES, dataset_id, dataset_id)
    startswith(resolved, "cmems_mod_") || error(
        "$(repr(dataset_id)) is not a Copernicus Marine dataset ID. " *
        "The subset command takes a dataset ID such as " *
        "$(join(CMEMS_DATASET_IDS, ", ")). Known product aliases: " *
        "$(join(sort(collect(keys(CMEMS_PRODUCT_ALIASES))), ", ")). " *
        "List the catalogue with `copernicusmarine describe --include-datasets`.")
    return resolved
end

"""
    _run_with_timeout(cmd; timeout, label) -> Nothing

Run `cmd`, killing it when it exceeds `timeout` seconds.

A hung CLI or Python client otherwise waits forever: `run` has no timeout of its own.
A non-zero exit raises `ProcessFailedException` exactly as `run` does.
"""
function _run_with_timeout(cmd::Cmd; timeout::Real, label::AbstractString)
    process = run(cmd; wait = false)
    timed_out = false
    timer = Timer(timeout) do _
        timed_out = true
        process_running(process) && kill(process)
    end
    try
        wait(process)
    catch
        process_running(process) && kill(process)
        rethrow()
    finally
        close(timer)
    end
    if timed_out && !success(process)
        error("$(label) did not finish within $(timeout) seconds and was terminated: $(cmd)")
    end
    success(process) || throw(ProcessFailedException(process))
    return nothing
end

"""
    _parse_time_iso(time_iso) -> DateTime

Parse an ISO-8601 timestamp with or without a trailing `Z`, a time part, or seconds.

A timezone offset other than `Z` is not interpreted; the string is read as wall time.
"""
function _parse_time_iso(time_iso::AbstractString)
    raw = strip(time_iso)
    endswith(raw, "Z") && (raw = chop(raw))
    pieces = split(raw, 'T'; limit = 2)
    d = Date(pieces[1])
    time_part = length(pieces) == 2 ? pieces[2] : ""
    isempty(time_part) && return DateTime(d)
    ncolons = count(==(':'), time_part)
    ncolons in (1, 2) || error(
        "Cannot parse time $(repr(time_part)) in $(repr(time_iso)); expected HH:MM or " *
        "HH:MM:SS.")
    t = Time(ncolons == 1 ? time_part * ":00" : time_part)
    return DateTime(d, t)
end

    export copernicusmarine_executable,
           copernicusmarine_command,
       project_python,
       copernicus_credentials,
       copernicus_login_reminder,
       fetch_copernicus_physics_subset,
       fetch_copernicus_hydrography_with_fallback,
       fetch_copernicus_surface_winds

"""
    copernicusmarine_executable() -> String

Resolve the `copernicusmarine` console script path.
"""
function copernicusmarine_executable()::String
    override = get(ENV, "COPERNICUSMARINE_EXE", "")
    isempty(strip(override)) || return normpath(override)

    suffix = Sys.iswindows() ? ".exe" : ""
    beside_python = joinpath(dirname(project_python()), "copernicusmarine$(suffix)")
    isfile(beside_python) && return normpath(beside_python)

    on_path = Sys.which("copernicusmarine")
    isnothing(on_path) || return on_path

    error(
        "Could not find the `copernicusmarine` console script. It is a Python package, " *
        "so it is installed into a Python environment rather than the Julia depot. Tried, " *
        "in order: the COPERNICUSMARINE_EXE environment variable, the script directory " *
        "beside $(project_python()), and PATH. To fix, install it into the project " *
        "environment and re-run:\n" *
        "    <package_root>/.venv/Scripts/python.exe -m pip install copernicusmarine\n" *
        "then authenticate with:\n" *
        "    <package_root>/.venv/Scripts/copernicusmarine.exe login"
    )
end

"""
    project_python() -> String

Resolve the Python interpreter used to run the Copernicus helper scripts and CLI.
"""
function project_python()::String
    for var in ("TethysFlow_PYTHON", "TethysDrift_PYTHON", "Tethys_PYTHON", "PYTHON_EXECUTABLE")
        override = get(ENV, var, "")
        isempty(strip(override)) || return normpath(override)
    end

    # This file is `src/sources/Fetch/copernicus.jl`, so `@__DIR__` is `src/sources/Fetch`
    # and the package root is three levels up. One level short lands in `src/`, where there
    # is no `.venv`, and the lookup then falls back to `Sys.which("python")` -- a system
    # interpreter with no `copernicusmarine` beside it, which is what a Copernicus fetch
    # reports as a missing console script.
    exe = Sys.iswindows() ? "python.exe" : "python"
    rel = Sys.iswindows() ? joinpath("Scripts", exe) : joinpath("bin", exe)

    package_root = normpath(joinpath(@__DIR__, "..", "..", ".."))
    candidates = String[joinpath(package_root, ".venv", rel)]

    active = get(ENV, "VIRTUAL_ENV", "")
    isempty(strip(active)) || push!(candidates, joinpath(active, rel))

    for candidate in candidates
        isfile(candidate) && return normpath(candidate)
    end

    return something(Sys.which("python"), "python")
end

"""
    _credential_pairs(text) -> (username, password)

Extract `username` and `password` from an INI or TOML fragment.

Values may be bare or quoted (single or double), and a trailing `#` or `;` comment is
dropped. Section headers and comment lines are ignored; quotes are stripped. A TOML
`username = "user"` and an INI `username = user` therefore read the same.
"""
function _credential_pairs(text::AbstractString)
    username = password = nothing
    for raw_line in split(text, '\n')
        line = strip(raw_line)
        (isempty(line) || startswith(line, '#') || startswith(line, ';') ||
         startswith(line, '[')) && continue
        occursin('=', line) || continue
        key, value = split(line, '=', limit = 2)
        key = lowercase(strip(key))
        key in ("username", "password") || continue
        value = strip(value)
        if startswith(value, "\"") || startswith(value, "'")
            quote_char = first(value)
            closing = findnext(==(quote_char), value, nextind(value, 1))
            value = closing === nothing ? value[nextind(value, 1):end] :
                    value[nextind(value, 1):prevind(value, closing)]
        else
            value = strip(first(split(value, '#')))
            value = strip(first(split(value, ';')))
        end
        key == "username" ? (username = String(value)) : (password = String(value))
    end
    return username, password
end

"""
    copernicus_credentials() -> Union{Nothing, NamedTuple}

Locate and parse the Copernicus Marine credentials.

The service's own variables, `COPERNICUSMARINE_SERVICE_USERNAME` and
`COPERNICUSMARINE_SERVICE_PASSWORD`, take precedence. Otherwise the CLI's default file is
read -- `~/.copernicusmarine/.copernicusmarine-credentials`, a base64-wrapped INI -- along
with the older `credentials.toml` and `credentials` spellings. Returns `(username,
password, path, encoded)`, or `nothing` when no credential file exists.
"""
function copernicus_credentials()
    env_user = strip(get(ENV, "COPERNICUSMARINE_SERVICE_USERNAME", ""))
    env_pass = strip(get(ENV, "COPERNICUSMARINE_SERVICE_PASSWORD", ""))
    if !isempty(env_user) && !isempty(env_pass)
        return (username = env_user, password = env_pass, path = "environment",
                encoded = false)
    end

    dir = joinpath(homedir(), ".copernicusmarine")
    for name in (".copernicusmarine-credentials", "credentials.toml", "credentials")
        path = joinpath(dir, name)
        isfile(path) || continue
        raw = strip(read(path, String))
        isempty(raw) && continue

        encoded = false
        u, p = _credential_pairs(raw)
        if u === nothing || p === nothing
            decoded = try
                String(Base64.base64decode(replace(raw, r"\s" => "")))
            catch
                nothing
            end
            if decoded !== nothing
                du, dp = _credential_pairs(decoded)
                if du !== nothing && dp !== nothing
                    encoded = true
                    u, p = du, dp
                end
            end
        end

        if u !== nothing && p !== nothing
            return (username = u, password = p, path = path, encoded = encoded)
        end

        error(
            "The Copernicus credentials at $(path) are neither readable INI/TOML nor " *
            "base64-wrapped INI, so no username and password could be extracted. " *
            "Re-create them with:\n" *
            "    .\\.venv\\Scripts\\copernicusmarine.exe login"
        )
    end
    return nothing
end

"""
    copernicus_login_reminder() -> String

Build the reminder appended to Copernicus download failures.
"""
function copernicus_login_reminder()::String
    reminder = "\n\nIf this is the first time using Copernicus Marine, or the " *
               "credentials have expired, log in first:\n" *
               "    .\\.venv\\Scripts\\copernicusmarine.exe login\n" *
               "Login prompts for a Copernicus Marine account (free to register) and writes " *
               "~/.copernicusmarine/.copernicusmarine-credentials (a base64-wrapped INI). " *
               "It is interactive, so it must be run in a terminal, not from Julia. The " *
               "client also reads COPERNICUSMARINE_SERVICE_USERNAME and " *
               "COPERNICUSMARINE_SERVICE_PASSWORD when they are set.\n" *
               "Check existing credentials at any time with:\n" *
               "    .\\.venv\\Scripts\\copernicusmarine.exe login --check-credentials-valid\n" *
               "Note that valid credentials are necessary but not sufficient: each dataset " *
               "also needs its own terms and conditions accepted in the Copernicus Marine " *
               "portal before the API will return data."

    cli = try
        copernicusmarine_executable()
    catch
        nothing
    end
    isnothing(cli) || (reminder *= "\nResolved script used for this request: $(cli)")

    return reminder
end

"""
    copernicusmarine_command() -> Cmd

The `copernicusmarine` command, to which arguments are appended.

A console script's launcher embeds the interpreter it was installed against. When the
virtualenv moves, the `.exe` still references the previous `python.exe` path and every call
fails with "Unable to create process ... The system cannot find the file specified".
That message names neither the launcher nor the location shift, and may be mistakenly
reported by the fetcher as a general download or credentials failure.

So a script sitting beside the interpreter we already resolved is not run directly: the same
entry point is invoked through that interpreter instead, which is the interpreter the script
would have used anyway and is correct wherever the venv now lives. A script *outside* it --
an explicit `COPERNICUSMARINE_EXE`, or one found on PATH -- is used as-is, because that is
an operator's deliberate choice rather than an install-time detail.
"""
function copernicusmarine_command()::Cmd
    exe = copernicusmarine_executable()
    py = project_python()
    if normpath(dirname(exe)) != normpath(dirname(py))
        return `$(Cmd([exe]))`
    end
    return Cmd([py, "-c",
        "import sys; from copernicusmarine.command_line_interface.copernicus_marine " *
        "import command_line_interface as _cli; sys.exit(_cli())"])
end

"""
    fetch_copernicus_physics_subset(; kwargs...) -> String

Download a regional subset of 3D temperature (`thetao`) and salinity (`so`) from a
Copernicus Marine global ocean physics product using the `copernicusmarine` CLI.

With `with_velocities = true` the zonal (`uo`) and meridional (`vo`) velocity are
fetched as well. They are not requested by default: a boundary that is to be relaxed
toward a prescribed *velocity* needs them, and a boundary that is only to carry water
of a given temperature and salinity does not, and the subset is four times the size
with them.

`dataset_id` is a Copernicus Marine dataset ID (`cmems_mod_*`); the product IDs in
`CMEMS_PRODUCT_ALIASES` are mapped to their dataset. `timeout` bounds the CLI process in
seconds.
"""
function fetch_copernicus_physics_subset(;
    lon_range::Union{Nothing, Tuple{Real, Real}} = nothing,
    lat_range::Union{Nothing, Tuple{Real, Real}} = nothing,
    start_date::AbstractString = "2023-06-01",
    end_date::AbstractString = "2023-06-30",
    output_path::AbstractString = joinpath("inputs", "copernicus_ts.nc"),
    dataset_id::AbstractString = "cmems_mod_glo_phy_my_0.083deg_P1M-m",
    service_url::Union{Nothing, AbstractString} = nothing,
    verbose::Bool = true,
    # Part of the package's canonical fetcher keyword set. This fetcher always
    # re-downloads, so there is no store for orce to invalidate; it is accepted (and
    # has no effect) rather than absent, which is what previously made
    # _fetcher_copernicus_physics forward a keyword no method accepted and fail on every
    # live fetch.
    force::Bool = false,
    backend::Symbol = :zarr,
    with_velocities::Bool = false,
    timeout::Int = 3600,
)
    # Default domain if not provided
    lon_range = isnothing(lon_range) ? (-71.0, -53.0) : lon_range
    lat_range = isnothing(lat_range) ? (40.0, 48.5) : lat_range
    
    min_lon, max_lon = Float64(lon_range[1]), Float64(lon_range[2])
    min_lat, max_lat = Float64(lat_range[1]), Float64(lat_range[2])
    mkpath(dirname(output_path))

    cli = copernicusmarine_command()
    dataset = _resolve_cmems_dataset_id(dataset_id)

    if verbose
        println("Requesting Copernicus Marine subset ($dataset)...")
        println("Bounding box: Lon [$min_lon, $max_lon], Lat [$min_lat, $max_lat]")
        println("Using CLI: $cli")
    end

    creds = copernicus_credentials()
    if verbose
        isnothing(creds) || println(
            "Credentials read from $(basename(creds.path))" *
            (creds.encoded ? " (base64-encoded; the client cannot read that form itself)" : "") *
            "."
        )
    end
    # The command is assembled as an explicit argv, not a multi-line backtick literal. In a
    # command literal a backslash followed by spaces on the *same* line is an escaped space,
    # which becomes a one-space argument: the CLI then reports `No such command ' '` and
    # nothing is downloaded -- an error that names neither the encoding nor the argument.
    args = String[cli.exec...]
    push!(args, "subset")
    append!(args, ["--dataset-id", dataset,
                   "--variable", "thetao",
                   "--variable", "so"])
    # The velocities are a separate request in the same subset command, not a separate
    # download: the CLI takes the variable list for one bounding box and one date range,
    # and asking for them in the same call is what keeps the four fields on one grid.
    with_velocities && append!(args, ["--variable", "uo", "--variable", "vo"])
    append!(args, ["--minimum-longitude", string(min_lon),
                   "--maximum-longitude", string(max_lon),
                   "--minimum-latitude", string(min_lat),
                   "--maximum-latitude", string(max_lat),
                   "--start-datetime", string(start_date, "T00:00:00"),
                   "--end-datetime", string(end_date, "T23:59:59"),
                   "--output-filename", basename(output_path),
                   "--output-directory", dirname(output_path),
                   "--overwrite"])
    cmd = Cmd(args)
    if creds !== nothing
        # Environment variables rather than --username/--password: argv is visible to
        # other processes and copied into logs, while the CLI reads these two itself.
        cmd = addenv(cmd,
            "COPERNICUSMARINE_SERVICE_USERNAME" => creds.username,
            "COPERNICUSMARINE_SERVICE_PASSWORD" => creds.password)
    end

    try
        _run_with_timeout(cmd; timeout = timeout, label = "Copernicus Marine subset")
        if verbose
            println("Copernicus subset successfully saved to: $(output_path)")
        end
    catch err
        @warn "Copernicus download failed for dataset $dataset. " *
              "Causes, in the order they actually occur: credentials not found or not " *
              "readable (run copernicusmarine login); the dataset's terms and conditions " *
              "not yet accepted in the Copernicus Marine portal; or the requested date " *
              "outside the dataset's span (the -climatology_ dataset covers 2004 only, " *
              "while the monthly dataset covers 1993-present)." *
              copernicus_login_reminder()
        rethrow(err)
    end

    return output_path
end

"""
    fetch_copernicus_hydrography_with_fallback(; kwargs...) -> String

Fetch 3D temperature/salinity from Copernicus Marine, trying multiple datasets in sequence
until one succeeds.
"""
function fetch_copernicus_hydrography_with_fallback(; 
    lon_range::Union{Nothing, Tuple{Real, Real}} = nothing, 
    lat_range::Union{Nothing, Tuple{Real, Real}} = nothing, 
    start_date::AbstractString = "2023-06-01", 
    end_date::AbstractString = "2023-06-30", 
    output_path::AbstractString = joinpath("inputs", "copernicus_ts.nc"),
    verbose::Bool = true
)
    # Only dataset IDs that the subset command resolves. The `GLOBAL_*` product IDs used to
    # be listed here even though the catalogue answers them with "Dataset not found", so the
    # chain spent most of its attempts on names that could never work.
    datasets = copy(CMEMS_DATASET_IDS)

    last_err = nothing
    for ds in datasets
        try
            if verbose
                println("Attempting Copernicus dataset: $ds")
            end
            return fetch_copernicus_physics_subset(
                lon_range = lon_range,
                lat_range = lat_range,
                start_date = start_date,
                end_date = end_date,
                output_path = output_path,
                dataset_id = ds,
                verbose = verbose
            )
        catch err
            last_err = err
            if verbose
                println("  -> Failed: $(typeof(err))")
            end
        end
    end

    if last_err !== nothing
        @warn "All $(length(datasets)) Copernicus Marine dataset attempts failed; " *
              "rethrowing the last error. Ensure 'copernicusmarine' is installed and " *
              "credentials are configured.$(copernicus_login_reminder())"
        throw(last_err)
    end
    error("The Copernicus Marine fallback list is empty; nothing was attempted.")
end

"""
    fetch_copernicus_surface_winds(; kwargs...) -> String

Retrieve 10-meter surface wind components from Copernicus Climate Data Store 
(ERA5 hourly reanalysis on single levels) using local CDS Python client integration.

`time_iso` accepts an ISO-8601 timestamp with or without a trailing `Z`, seconds, or a
time part; minutes and seconds are kept in the request. `timeout` bounds the Python client
in seconds.
"""
function fetch_copernicus_surface_winds(; 
    lon_range::Union{Nothing, Tuple{Real, Real}} = nothing, 
    lat_range::Union{Nothing, Tuple{Real, Real}} = nothing, 
    time_iso::AbstractString = "2023-06-01T00:00:00Z", 
    output_path::AbstractString = joinpath("inputs", "copernicus_surface_winds.nc"), 
    verbose::Bool = true,
    timeout::Int = 3600,
)
    # Default domain if not provided
    lon_range = isnothing(lon_range) ? (-71.0, -53.0) : lon_range
    lat_range = isnothing(lat_range) ? (40.0, 48.5) : lat_range
    
    min_lat, max_lat = Float64(lat_range[1]), Float64(lat_range[2])
    min_lon, max_lon = Float64(lon_range[1]), Float64(lon_range[2])
    mkpath(dirname(output_path))

    if verbose
        println("Initiating Copernicus ERA5 surface wind extraction for $(time_iso)...")
        println("Bounding box: North=$(max_lat), South=$(min_lat), West=$(min_lon), East=$(max_lon)")
    end

    requested = _parse_time_iso(time_iso)
    year_str = string(Dates.year(requested))
    month_str = lpad(string(Dates.month(requested)), 2, '0')
    day_str = lpad(string(Dates.day(requested)), 2, '0')
    hour_str = Dates.second(requested) == 0 ? Dates.format(requested, "HH:MM") :
               Dates.format(requested, "HH:MM:SS")

    # `splitext`, not `replace(output_path, ".nc" => ...)`: a path without `.nc` made the
    # script path equal the output path, overwriting the target before it was fetched.
    base, _ = splitext(output_path)
    cds_script_path = string(base, "_cds_request.py")
    py_target = abspath(output_path)
    
    open(cds_script_path, "w") do io
        write(io, 
"""
import cdsapi
import sys

c = cdsapi.Client()

request_new = {
    'product_type': ['reanalysis'],
    'variable': ['10m_u_component_of_wind', '10m_v_component_of_wind'],
    'year': ['$year_str'],
    'month': ['$month_str'],
    'day': ['$day_str'],
    'time': ['$hour_str'],
    'data_format': 'netcdf',
    'download_format': 'unarchived',
    'area': [$max_lat, $min_lon, $min_lat, $max_lon],
}
target = sys.argv[1]

try:
    c.retrieve('reanalysis-era5-single-levels', request_new, target)
    sys.exit(0)
except Exception as e:
    print(f"CDS-Beta retrieve error: {e}. Trying legacy dataset format...")

request_legacy = {
    'product_type': 'reanalysis',
    'variable': ['10m_u_component_of_wind', '10m_v_component_of_wind'],
    'year': '$year_str',
    'month': '$month_str',
    'day': '$day_str',
    'time': '$hour_str',
    'format': 'netcdf',
    'area': [$max_lat, $min_lon, $min_lat, $max_lon],
}
try:
    c.retrieve('reanalysis-era5-single-levels', request_legacy, target)
except Exception:
    c.retrieve('reanalysis-era5', request_legacy, target)
""")
    end

    if verbose
        println("Generated Copernicus CDS request script at: $(cds_script_path)")
        println("Executing request via CDS API...")
    end

    try
        _run_with_timeout(`$(project_python()) $(cds_script_path) $(py_target)`;
                          timeout = timeout, label = "CDS request")
        if verbose
            println("Copernicus surface winds successfully downloaded to: $(output_path)")
        end
    catch err
        @warn "Automated execution via python cdsapi failed ($(err)). " *
              "Ensure your CDS API credentials (~/.cdsapirc) are configured, and that " *
              "`cdsapi` is installed in $(dirname(project_python())). " *
              "Note: this ERA5 wind path uses the CDS API and is a separate service from " *
              "Copernicus Marine — `copernicusmarine login` does not authenticate here."
        rethrow(err)
    end

    return output_path
end

end # module
