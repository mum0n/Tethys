# =============================================================================
# run_state.R
#
# PLACEHOLDER - not yet ported.
#
# Purpose: run-state tracking and purging of pipeline artifacts.
# Ported from: Tethys/src/api/run_state.jl
# Status: planned (see PORTING.md).
#
# Implementation plan:
#   - Port the `RunStateTarget` descriptor and `run_state_targets()`.
#   - Implement `confirm_run_state_purge()` as an explicit, non-interactive
#     confirmation gate and `apply_run_state_purge()` to remove the targets.
#   - Resolve every path through the project-local lakehouse root and reject
#     paths that escape it, as the Julia implementation does.
#   - Add tests for the confirmation gate and the path-escape rejection.
# =============================================================================
