# =============================================================================
# sources_manifest.R
#
# PLACEHOLDER - not yet ported.
#
# Purpose: cryptographic provenance manifest for downloaded and derived data
# products (source URI, SHA-256, size, timestamp, and metadata).
# Ported from: Tethys/src/sources/manifest.jl
# Status: planned (see PORTING.md).
#
# Implementation plan:
#   - Port the manifest record schema and TOML/JSON serialization.
#   - Use `tools::md5sum` alternatives: `digest` for SHA-256, or the
#     `openssl` package, since base R lacks a SHA-256 helper.
#   - Port verification (`data_provenance`, `available_data`) so a corrupted
#     download is detected rather than reused.
#   - Integrate with every acquisition driver in `R/sources_*.R`.
#
# R packages: digest or openssl, jsonlite.
# =============================================================================
