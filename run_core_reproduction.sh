#!/usr/bin/env bash
# Reproduce all DETERMINISTIC manuscript values exactly (no patient data needed).
# Permutation p-values require longer runs (use the default --B in each script).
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

run_step 120 python3 scripts/01_build_string_network.py        # 989 nodes, 6328 edges
run_step 120 python3 scripts/02_run_primary_certcut.py         # kappa=6, canonical cut, Menger
run_step 120 python3 scripts/03_enumerate_all_minimum_cuts.py  # 12 cuts, essential core
run_step 120 python3 scripts/04_run_network_robustness.py      # kappa 9/6/3
run_step 120 python3 scripts/06_run_directionality_analysis.py # kappa 6/6/2
run_step 120 python3 scripts/07_run_external_corrob_demichev.py  # severity meta, CST3 I2=88%
run_step 120 python3 scripts/10_run_ipf_transfer.py            # IPF kappa=13
run_step 180 python3 scripts/11_make_all_figures.py            # Fig 3, Fig 4
run_step 180 python3 scripts/13_run_complement_enrichment.py   # 19.4x, p=1.67e-5 (+perm p, default B)
echo "CORE REPRODUCTION COMPLETE -- see results/generated/"
echo "NOTE: full permutation p-values (benchmark Table III, terminal negative controls)"
echo "      are slower and are NOT part of this run; reproduce them with:"
echo "        python3 scripts/09_run_benchmark_methods.py     (default B=20000)"
echo "        python3 scripts/05_run_endpoint_sensitivity.py  (default neg-B=1000)"
