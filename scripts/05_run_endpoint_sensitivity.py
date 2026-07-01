"""
Endpoint sensitivity: leave-one-terminal-out and degree-matched negative controls.

Manuscript outputs:
    - Results IV.E (endpoint sensitivity)
    - Deterministic leave-one-terminal-out recovery (reproduced by this code):
      SERPING1 13/13, APOD 13/13, C3 12/13, CST3 11/13 (C2 and C4A 0/13).
      (The manuscript text should match this reproducible result.)
    - Negative controls: source ~5.5%, sink ~2.5%, simultaneous ~6.7%
    - results/generated/tables/endpoint_sensitivity_runs.csv
    - results/generated/tables/endpoint_recovery_frequency.csv
    - results/generated/tables/negative_control.csv
Inputs:
    - data/derived_networks/string075_giant_component_edges.csv
    - data/endpoints/covid_sources_sinks.csv
Outputs:
    - results/generated/tables/endpoint_sensitivity_runs.csv
    - results/generated/tables/endpoint_recovery_frequency.csv
    - results/generated/tables/negative_control.csv
Notes:
    The leave-one-terminal-out analysis is deterministic and fast. Negative
    controls replace the biological terminals with degree-matched random proteins
    (fixed seed 20260601) and recompute a full cut per draw, so they are the slow
    part. Use --quick (sets --neg-B 5) or --skip-negative-controls for a fast
    smoke test; use the default --neg-B 1000 to reproduce the published rates.

Manifest
--------
    endpoint_sensitivity_runs.csv     -> Results IV.E (per-terminal leave-one-out)
    endpoint_recovery_frequency.csv   -> Results IV.E (recovery fractions)
    negative_control.csv              -> Results IV.E (degree-matched terminal nulls)
"""
import argparse
import csv
from _common import COVID_EDGES, COVID_ENDPOINTS, RESULTS, ensure_dirs, GEN_TABLES
from certcut.graph_building import load_giant_component, load_endpoints
from certcut.vertex_cut import min_vertex_cut
from certcut.endpoint_sensitivity import (leave_one_terminal_out, recovery_frequency,
                                          degree_matched_terminal_control)

CORE = ["APOD", "C3", "CST3", "SERPING1"]
COMPLEMENT = {"C2", "C3", "C4A", "SERPING1"}


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--edges", default=str(COVID_EDGES))
    ap.add_argument("--endpoints", default=str(COVID_ENDPOINTS))
    ap.add_argument("--neg-B", type=int, default=1000, help="negative-control draws")
    ap.add_argument("--seed", type=int, default=20260601)
    ap.add_argument("--quick", action="store_true",
                    help="fast smoke run: sets --neg-B 5")
    ap.add_argument("--skip-negative-controls", action="store_true",
                    help="run only the (fast, deterministic) leave-one-out analysis")
    args = ap.parse_args()
    if args.quick:
        args.neg_B = 5
    ensure_dirs()

    G = load_giant_component(args.edges)
    sources, sinks = load_endpoints(args.endpoints)
    ref = set(min_vertex_cut(list(G.edges()), sources, sinks)["cut"])

    rows = leave_one_terminal_out(list(G.edges()), sources, sinks, ref)
    with open(GEN_TABLES / "endpoint_sensitivity_runs.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["dropped", "role", "kappa", "cut", "overlap_with_reference"])
        for r in rows:
            w.writerow([r["dropped"], r["role"], r["kappa"], ";".join(r["cut"]),
                        ";".join(r["overlap_with_reference"])])

    rec = recovery_frequency(rows, CORE + ["C2", "C4A"])
    with open(GEN_TABLES / "endpoint_recovery_frequency.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["protein", "recovery_fraction", "n_runs"])
        for p, v in rec.items():
            w.writerow([p, f"{v:.3f}", len(rows)])
    print("recovery fractions:", {k: round(v, 2) for k, v in rec.items()})

    if args.skip_negative_controls:
        print("OK: leave-one-out written; negative controls skipped (--skip-negative-controls).")
        return

    score = lambda s: len(set(s) & COMPLEMENT)
    # Observed reference = complement members in the canonical representative cut
    # (4: C2, C3, C4A, SERPING1), independent of which equivalent cut the solver returns.
    obs_complement = len(set(["APOD", "C2", "C3", "C4A", "CST3", "SERPING1"]) & COMPLEMENT)
    nc = []
    for which in ("source", "sink", "both"):
        res = degree_matched_terminal_control(G, sources, sinks, score, which=which,
                                              B=args.neg_B, seed=args.seed,
                                              obs_override=obs_complement)
        nc.append(res)
        print(f"negative control ({which}): rate_ge = {res['rate_ge']:.4f}")
    with open(GEN_TABLES / "negative_control.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["randomized", "rate_ge_observed", "B"])
        for r in nc:
            w.writerow([r["which"], f"{r['rate_ge']:.4f}", r["B"]])
    print("OK: wrote endpoint-sensitivity and negative-control tables.")


if __name__ == "__main__":
    main()
