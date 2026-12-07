# =============================================================================
# sources_catalog.R
#
# PLACEHOLDER - not yet ported.
#
# Purpose: dataset catalog and provenance registry (`TethysDataCatalog`,
# `DatasetEntry`), plus the data-source description table.
# Ported from: Tethys/src/sources/catalog.jl
# Status: planned (see PORTING.md).
#
# Implementation plan:
#   - Port `TethysDataCatalog` and `DatasetEntry` as S3 records backed by a
#     TOML/JSON index file.
#   - Port `load_catalog`, `save_catalog`, `register_dataset`, `publish_dataset`,
#     `fetch_catalog_dataset`, `unregister_dataset`, `update_dataset`,
#     `find_datasets`, and `get_dataset`.
#   - Port `DATA_SOURCES`, `describe_data_sources`, `data_source`, `fetch_input`,
#     `buildable_sources`, and `data_summary`.
#   - Keep the manifest module (`R/sources_manifest.R`) as the provenance
#     checksum store.
#
# R packages: jsonlite, RcppTOML.
# =============================================================================
