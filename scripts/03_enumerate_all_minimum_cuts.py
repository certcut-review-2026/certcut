"""
Enumerate ALL minimum vertex cuts and compute per-protein membership frequency.

Manuscript outputs:
    - Results IV.A: exactly twelve minimum cuts; essential core
      APOD, C3, CST3, SERPING1 (frequency 1.0)
    - results/generated/tables/all_minimum_cuts.csv
    - results/generated/tables/membership_frequency.csv
Inputs:
    - data/derived_networks/string075_giant_component_edges.csv
    - data/endpoints/covid_sources_sinks.csv
Outputs:
    - results/generated/tables/all_minimum_cuts.csv
    - results/generated/tables/membership_frequency.csv
Notes:
    Uses the Picard-Queyranne residual-graph structure to enumerate every
    minimum cut, then ranks proteins by how often they appear. The essential
    core (frequency 1.0) is the representative-independent result; the
    remaining positions are interchangeable.

Manifest
--------
    all_minimum_cuts.csv        -> Results IV.A (the twelve optimal cuts)
    membership_frequency.csv    -> Results IV.A (essential core vs interchangeable)
"""
import argparse
import csv
from _common import COVID_EDGES, COVID_ENDPOINTS, RESULTS, ensure_dirs, GEN_TABLES
from certcut.graph_building import load_giant_component, load_endpoints
from certcut.cut_enumeration import enumerate_min_cuts, essential_core


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--edges", default=str(COVID_EDGES))
    ap.add_argument("--endpoints", default=str(COVID_ENDPOINTS))
    args = ap.parse_args()
    ensure_dirs()

    G = load_giant_component(args.edges)
    sources, sinks = load_endpoints(args.endpoints)
    r = enumerate_min_cuts(list(G.edges()), sources, sinks)
    core = essential_core(r["frequency"])

    print(f"kappa = {r['flow_value']}   n_cuts = {r['n_cuts']}   "
          f"free_components = {r['n_free_components']}")
    print(f"essential core = {core}")

    with open(GEN_TABLES / "all_minimum_cuts.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["cut_index", "members"])
        for i, c in enumerate(sorted(tuple(sorted(c)) for c in r["cuts"]), 1):
            w.writerow([i, ";".join(c)])
    with open(GEN_TABLES / "membership_frequency.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["protein", "frequency", "status"])
        for p, v in sorted(r["frequency"].items(), key=lambda kv: (-kv[1], kv[0])):
            w.writerow([p, f"{v:.4f}", "essential" if v == 1.0 else "interchangeable"])

    assert r["n_cuts"] == 12 and core == ["APOD", "C3", "CST3", "SERPING1"], \
        "enumeration did not reproduce 12 cuts / essential core"
    print("OK: reproduced twelve minimum cuts and essential core "
          "{APOD, C3, CST3, SERPING1}.")


if __name__ == "__main__":
    main()
