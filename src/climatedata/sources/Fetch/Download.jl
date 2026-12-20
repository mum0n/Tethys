# ==============================================================================
# Fetch/Download.jl -- Atomic resilient downloading with retries
# ==============================================================================

const DEFAULT_DOWNLOAD_RETRIES = 3
const DEFAULT_CONNECT_TIMEOUT = 600

# SHA-256 of a file, streamed so a multi-gigabyte archive is never held in memory.
function _sha256_file(path::AbstractString)
    open(path, "r") do io
        return bytes2hex(sha256(io))
    end
end

# `close_dataset` is only defined for backends that hold a resource. The NCDatasets
# backend closes its file inside `load_dataset`, so calling `close_dataset` on one raises
# a MethodError; close where a method exists and do nothing otherwise.
function _close_dataset(ds)
    ds.backend === nothing && return nothing
    if hasmethod(backend_close, Tuple{typeof(ds.backend), typeof(ds)})
        close_dataset(ds)
    end
    return nothing
end

"""
    download_to_path(url, path; retries=3, timeout=600, verbose=false, headers=(),
                     expected_bytes=nothing, expected_sha256=nothing) -> path

Download `url` to `path` atomically: write `path.part`, then move it into place.

- `retries` attempts, each waiting `min(2^attempt, 30)` seconds.
- `timeout` bounds the whole transfer in seconds. It is the `Downloads` total-transfer
  timeout, not a connect timeout; a connection that stops delivering data additionally
  times out after the library's no-data interval.
- `headers` are passed through to `Downloads`.
- `expected_bytes`, when given, verifies the downloaded size and refuses an incomplete
  body.
- `expected_sha256`, when given, verifies the SHA-256 digest of the completed `.part`
  file before it is moved into place.

The scratch file is a sibling of the destination, so nothing is written outside the
project or the OS temp directory. It is removed before a retry, on an ordinary error,
and on Ctrl-C; a hard kill or power loss can still leave one behind, and the next call
removes it before starting.

Without `expected_bytes` or `expected_sha256` a truncated body cannot be detected:
`Downloads` enforces a server-provided Content-Length, but a chunked response has no
length to enforce. Callers fetching large archives should pass one of them;
`download_ranges_parallel` already requires a known size.
"""
function download_to_path(url::AbstractString, path::AbstractString;
                          retries::Int = DEFAULT_DOWNLOAD_RETRIES,
                          timeout::Int = DEFAULT_CONNECT_TIMEOUT,
                          verbose::Bool = false,
                          headers = (),
                          expected_bytes = nothing,
                          expected_sha256::Union{Nothing, String} = nothing)
    retries >= 1 || error("download_to_path needs at least one attempt, got $retries")
    mkpath(dirname(path))
    part = string(path, ".part")
    ispath(part) && rm(part; force = true)

    last_error = nothing
    for attempt in 1:retries
        try
            # A header collection has to be a concrete `Vector{Pair}`: `Downloads` rejects
            # a lazy iterable, and the tuple literal `()` is not a `Pair` iterable at all
            # once it passes through the generic call path. Copying into what the type
            # promises is cheap and keeps the empty case valid.
            Downloads.download(url, part; timeout = timeout,
                               headers = collect(Pair{String, String}, headers))
            if expected_bytes !== nothing && filesize(part) != Int(expected_bytes)
                error("expected $(expected_bytes) bytes, got $(filesize(part))")
            end
            if expected_sha256 !== nothing
                actual = _sha256_file(part)
                lowercase(actual) == lowercase(expected_sha256) || error(
                    "SHA-256 mismatch for $(url): expected $(expected_sha256), got $(actual)")
            end
            mv(part, path; force = true)
            verbose && println("  downloaded $(basename(path)) ($(filesize(path)) bytes)")
            return path
        catch err
            # An interrupt is the user's decision, not a transient failure: clean up and
            # propagate it instead of retrying (which also swallowed Ctrl-C).
            ispath(part) && rm(part; force = true)
            err isa InterruptException && rethrow()
            last_error = err
            if attempt < retries
                wait = min(2.0^attempt, 30.0)
                verbose && println("  attempt $attempt failed; retrying in $(wait)s")
                sleep(wait)
            end
        end
    end
    error("Downloading $url failed after $(retries) attempt(s). Last error: " *
          "$(sprint(showerror, last_error))")
end

"""
    download_ranges_parallel(url, path; nstreams, chunk, retries, verbose, expected_sha256) -> path

Fetch `url` to `path` using parallel HTTP range requests, each stream writing its own piece
at its own file offset.

This exists because one source needs it. The TPXO9-Atlas archive is 4.7 GB and Zenodo serves
it at ~0.7 MB/s on a single stream, which is ~106 minutes — long enough that the default
three-attempt retry budget in `download_to_path` can never cover it. Eight streams measured
~4.4 MB/s, about 17 minutes, on the same URL.

Nothing here interprets the archive. It is the same bytes, fetched faster; the ZIP is read
afterwards by `ZipFile.Reader` in `Fetch/tides.jl`. The file size comes from a HEAD request
first, so an unsized server is an error rather than a silent guess. The HEAD request and
every range request share the `retries` attempt budget.

An existing `path` is returned only when its size matches the size the server declares; a
file of the wrong size is an error naming both, not a cache hit. `expected_sha256`, when
given, is checked against the completed `.part` before it is moved into place. The
preallocated `.part` file is removed when the transfer fails, so a failed attempt leaves no
half-written file behind.

Whether the server honours byte ranges is *not* read off `Accept-Ranges`. That header is
optional, and the one source here proves it: Zenodo's `/content` endpoint serves the 4.7 GB
TPXO9 archive, answers a range request with `206` and exactly the requested span, and sends
no `Accept-Ranges` header at all — so requiring it refuses a download that works. Instead
every piece is checked against the span it asked for, and a response that is the wrong size
is an error naming both, rather than bytes written at the wrong offset.

Each attempt rewrites only its own piece, so an interruption costs the remaining chunks
rather than the whole file — which is the other thing `download_to_path` cannot do, since it
deletes its partial on each retry.
"""
function download_ranges_parallel(url::AbstractString, path::AbstractString;
                                  nstreams::Int = 8,
                                  chunk::Int = 16 * 1024 * 1024,
                                  retries::Int = 5,
                                  verbose::Bool = false,
                                  expected_sha256::Union{Nothing, String} = nothing)
    nstreams >= 1 || error("download_ranges_parallel needs nstreams >= 1, got $nstreams")
    chunk >= 1 || error("download_ranges_parallel needs chunk >= 1 byte, got $chunk")
    retries >= 1 || error("download_ranges_parallel needs retries >= 1, got $retries")

    # The HEAD gets the same attempt budget as the ranges. It used to be a single
    # unretried request, so a transient failure there aborted a download the rest of the
    # function was built to survive.
    head = nothing
    head_error = nothing
    for attempt in 1:retries
        try
            head = HTTP.head(url; retry = false)
            break
        catch err
            err isa InterruptException && rethrow()
            head_error = err
            attempt < retries || break
            sleep(min(2.0^attempt, 30.0))
        end
    end
    head === nothing && error("HEAD $(url) failed after $(retries) attempt(s): " *
                              "$(sprint(showerror, head_error))")
    total = something(tryparse(Int, HTTP.header(head, "Content-Length", "")), 0)
    total > 0 || error("$(url) returned no Content-Length, so its size is unknown and the " *
                      "download cannot be split by offset.")

    if ispath(path)
        size = filesize(path)
        size == total || error(
            "Existing file $(path) is $(size) bytes, but $(url) declares $(total). " *
            "It is not a complete download; remove it and fetch again.")
        return path
    end

    mkpath(dirname(path))
    part = string(path, ".part")
    ispath(part) && rm(part; force = true)
    open(part, "w+") do io
        truncate(io, total)                    # placeholders so each seek lands in the file
    end

    fetched = 0
    t0 = time()
    try
        offset = 0
        while offset < total
            tasks = Task[]
            i = 0
            while i < nstreams && offset + i * chunk < total
                a = offset + i * chunk
                b = min(a + chunk, total) - 1
                push!(tasks, @async begin
                    attempt = 0
                    while true
                        try
                            r = HTTP.get(url; headers = ["Range" => "bytes=$a-$b"],
                                         retry = false)
                            length(r.body) == b - a + 1 || error(
                                "asked for bytes $a-$b ($(b - a + 1)) but got " *
                                "$(length(r.body))")
                            open(part, "r+") do f
                                seek(f, a)
                                write(f, r.body)
                            end
                            return length(r.body)
                        catch e
                            e isa InterruptException && rethrow()
                            attempt += 1
                            attempt >= retries &&
                                error("range $a-$b failed after $retries attempts: " *
                                      "$(first(split(sprint(showerror, e), "\n")))")
                            sleep(2.0 ^ attempt)
                        end
                    end
                end)
                i += 1
            end
            # Fetch every task before deciding the batch failed: removing the `.part`
            # while a sibling task still writes to it is a race on Windows.
            failure = nothing
            for t in tasks
                try
                    fetched += fetch(t)
                catch err
                    failure === nothing && (failure = err)
                end
            end
            failure === nothing || throw(failure)
            offset += i * chunk
            if verbose
                rate = fetched / 1024^2 / max(1e-6, time() - t0)
                println("  $(round(100 * offset / total, digits = 1))%  " *
                        "$(round(fetched / 1024^2, digits = 1)) / " *
                        "$(round(total / 1024^2, digits = 1)) MB  " *
                        "$(round(rate, digits = 2)) MB/s")
            end
        end
        # `filesize(part)` is vacuous here: the file was preallocated to `total`. The
        # sum of the verified range bodies is what actually says the transfer completed.
        fetched == total || error("fetched $(fetched) bytes but the server declared " *
                                  "$total.")
        if expected_sha256 !== nothing
            actual = _sha256_file(part)
            lowercase(actual) == lowercase(expected_sha256) || error(
                "SHA-256 mismatch for $(url): expected $(expected_sha256), got $(actual)")
        end
        mv(part, path; force = true)
    finally
        if ispath(part)
            try
                rm(part; force = true)
            catch err
                @warn "Could not remove partial download $(part)" exception = err
            end
        end
    end
    verbose && println("  downloaded $(basename(path)) " *
                       "($(round(total / 1024^2, digits = 1)) MB) in " *
                       "$(round(time() - t0, digits = 1))s")
    return path
end


"""
    cache_path(key::Symbol, output_dir; ext::String = "", subdir::String = "inputs") -> String

Canonical cache location for a declared source key under `output_dir`.

One convention, shared by `Manifest.input_dir` and every fetcher: caches live in
`<output_dir>/<subdir>/` and are named after the key.
"""
function cache_path(key::Symbol, output_dir::AbstractString; ext::String = "",
                    subdir::String = "inputs")
    joinpath(output_dir, subdir, string(key, ext))
end

export DEFAULT_DOWNLOAD_RETRIES, DEFAULT_CONNECT_TIMEOUT, download_to_path, cache_path
