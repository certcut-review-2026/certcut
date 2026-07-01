"""
Network-construction robustness across STRING thresholds.

Manuscript outputs:
    - Results IV (Network-construction robustness), Table II
    - kappa = 9, 6, 3 at STRING 0.70, 0.75, 0.85
    - C3, CST3, SERPING1 recur across all three thresholds; C3 essential at every one
    - results/generated/tables/network_robustness.csv
Inputs:
    - data/derived_networks/string070_giant_component_edges.csv
    - data/derived_networks/string075_giant_component_edges.csv
    - data/derived_networks/string085_giant_component_edges.csv
Outputs:
    - results/generated/tables/network_robustness.csv
Notes:
    Each threshold's giant-component edge list is shipped, so every row recomputes
    directly. Evidence-channel and dense-union rows in the manuscript (experimental/
    curated-only, BioGRID-only, multi-source union) require reconstructing STRING's
    per-channel combined score or mapping a second database's identifiers; those are
    documented in PROVENANCE.md and recorded in REPRODUCIBILITY_STATUS.md rather
    than regenerated here, because the raw multi-channel score combination is not
    redistributed.

Manifest
--------
    network_robustness.csv -> Table II (kappa and invariant core by threshold)
"""
import argparse
import csv
from _common import DATA, COVID_ENDPOINTS, GEN_TABLES, ensure_dirs
from certcut.graph_building import load_giant_component, load_endpoints
from certcut.cut_enumeration import enumerate_min_cuts, essential_core

THRESHOLDS = [("STRING 0.70", "string070_giant_component_edges.csv", 9),
              ("STRING 0.75", "string075_giant_component_edges.csv", 6),
              ("STRING 0.85", "string085_giant_component_edges.csv", 3)]


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--endpoints", default=str(COVID_ENDPOINTS))
    args = ap.parse_args()
    ensure_dirs()
    sources, sinks = load_endpoints(args.endpoints)

    rows = []
    for name, fname, expected in THRESHOLDS:
        G = load_giant_component(DATA / "derived_networks" / fname)
        r = enumerate_min_cuts(list(G.edges()), sources, sinks)
        core = essential_core(r["frequency"]) if r["frequency"] else []
        rows.append({"network": name, "nodes": G.number_of_nodes(),
                     "kappa": r["flow_value"], "invariant_core": ";".join(core)})
        print(rows[-1], "expected kappa", expected)
        assert r["flow_value"] == expected, f"{name}: kappa mismatch"

    with open(GEN_TABLES / "network_robustness.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["network", "nodes", "kappa", "invariant_core"])
        w.writeheader(); w.writerows(rows)
    print("OK: reproduced kappa = 9, 6, 3 at STRING 0.70, 0.75, 0.85.")


if __name__ == "__main__":
    main()
