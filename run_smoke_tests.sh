#!/usr/bin/env bash
# Fast smoke test: unit tests + every script at reduced permutations. ~1-2 minutes.
# No patient-level data or long runs required. The slow terminal negative controls
# are intentionally SKIPPED here (run them separately; see REPRODUCIBILITY.md).
#
# Each step runs under a timeout and prints a clear header, so a stall is visible
# at the step that caused it rather than as a silent hang.
set -u
cd "$(dirname "$0")"

run_step () {           # run_step <timeout_seconds> <command...>
  local t="$1"; shift
  echo "=== ($t s max) $* ==="
  if ! timeout "$t" "$@"; then
    echo "!! step failed or timed out: $*" >&2
    exit 1
  fi
}

run_step 120 python3 tests/test_vertex_cut_small_graph.py
run_step 120 python3 tests/test_menger_certificate.py
run_step 120 python3 scripts/01_build_string_network.py
run_step 120 python3 scripts/02_run_primary_certcut.py
run_step 120 python3 scripts/03_enumerate_all_minimum_cuts.py
run_step 120 python3 scripts/04_run_network_robustness.py
run_step 120 python3 scripts/05_run_endpoint_sensitivity.py --skip-negative-controls
run_step 120 python3 scripts/06_run_directionality_analysis.py
run_step 120 python3 scripts/07_run_external_corrob_demichev.py
run_step 120 python3 scripts/08_run_covimapp_corrob.py
run_step 180 python3 scripts/09_run_benchmark_methods.py --quick
run_step 120 python3 scripts/10_run_ipf_transfer.py
run_step 180 python3 scripts/11_make_all_figures.py
if python3 -c "import lifelines" >/dev/null 2>&1; then
  run_step 120 python3 scripts/12_run_prognostic_bootstrap.py --B 100   # synthetic demo
else
  echo "SKIP: script 12 (prognostic) needs lifelines; install requirements.txt to run it."
fi
run_step 180 python3 scripts/13_run_complement_enrichment.py --quick
echo "SMOKE TESTS COMPLETE (reduced permutations; terminal negative controls skipped)."
echo "For published p-values use script defaults; for terminal negative controls run:"
echo "  python3 scripts/05_run_endpoint_sensitivity.py   (default --neg-B 1000; minutes)"
