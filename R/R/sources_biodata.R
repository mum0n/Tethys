# =============================================================================
# sources_biodata.R
#
# PLACEHOLDER - not yet ported.
#
# Purpose: readers for biological survey and tagging datasets.
# Ported from: Tethys/src/sources/biodata.jl
# Status: planned (see PORTING.md).
#
# Implementation plan:
#   - Port the survey/tagging readers and their column normalization.
#   - Map the tabular inputs onto `arrow` or base `read.csv` depending on the
#     stored format.
#   - Return `TethysDataset` objects so the partitioning and analysis layers can
#     consume them unchanged.
#   - Keep the strict column validation: an unrecognized schema raises rather
#     than silently dropping fields.
#
# R packages: arrow, DataFrames equivalent (base data.frame).
# =============================================================================
