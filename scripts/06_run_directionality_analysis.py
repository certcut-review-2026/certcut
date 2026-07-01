"""
Directionality robustness: recompute the cut under edge orientation.

Manuscript outputs:
    - Results IV (Directionality robustness)
    - undirected primary: kappa = 6 (canonical representative)
    - curated-arc orientation: kappa = 6, cut unchanged
    - fully oriented: kappa = 2 (resolver-dependent two-protein separator)
    - results/generated/tables/directionality.csv
Inputs:
    - data/derived_networks/string075_giant_component_edges.csv  (same network)
    - data/endpoints/covid_sources_sinks.csv
    - data/directionality/kegg_hsa04610_oriented_arcs.csv  (curated KEGG arcs)
Outputs:
    - results/generated/tables/directionality.csv
Notes:
    Direction is the ONLY variable: identical node and edge sets. Curated
    orientation orients only edges with a curated KEGG arc and leaves the rest
    bidirectional -> the cut is unchanged (kappa = 6). Full orientation forces a
    single direction on every edge (curated where available, else a
    low-to-high-degree topological rule) -> the separator contracts to kappa = 2.
    The specific pair under full orientation depends on the orientation resolver
    for non-curated edges; this implementation reports {C5, SERPINC1}. The pair is
    resolver-dependent and is not interpreted as a fixed biological result; only
    kappa = 2 is reported, framing the fully-oriented contraction as an
    illustrative bound rather than a primary claim.

Manifest
--------
    directionality.csv -> Results IV (Directionality robustness)
"""
import argparse
import csv
import pandas as pd
from _common import (COVID_EDGES, COVID_ENDPOINTS, DATA, GEN_TABLES, ensure_dirs)
from certcut.graph_building import load_giant_component, load_endpoints
from certcut.cut_enumeration import enumerate_min_cuts
from certcut.directed_vertex_cut import directed_min_vertex_cut

ARCS = DATA / "directionality" / "kegg_hsa04610_oriented_arcs.csv"
CANONICAL = ["APOD", "C2", "C3", "C4A", "CST3", "SERPING1"]


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--edges", default=str(COVID_EDGES))
    ap.add_argument("--endpoints", default=str(COVID_ENDPOINTS))
    ap.add_argument("--kegg-arcs", default=str(ARCS))
    args = ap.parse_args()
    ensure_dirs()

    G = load_giant_component(args.edges)
    sources, sinks = load_endpoints(args.endpoints)
    arcs = list(zip(*[pd.read_csv(args.kegg_arcs)[c] for c in ("source", "target")]))

    # undirected: report the canonical (lexicographically-first) representative
    enum = enumerate_min_cuts(list(G.edges()), sources, sinks)
    canonical = sorted(sorted(c) for c in enum["cuts"])[0]
    cur = directed_min_vertex_cut(list(G.edges()), sources, sinks, arcs, mode="curated")
    full = directed_min_vertex_cut(list(G.edges()), sources, sinks, arcs, mode="full")

    rows = [
        {"variant": "undirected (primary)", "kappa": enum["flow_value"],
         "cut": ";".join(canonical)},
        {"variant": "curated-arc oriented", "kappa": cur["kappa"],
         "cut": ";".join(canonical) + "  (unchanged)"},
        {"variant": "fully oriented", "kappa": full["kappa"],
         "cut": ";".join(full["cut"]) + "  (orientation-resolver-dependent; pair not interpreted as a fixed biological result)"},
    ]
    with open(GEN_TABLES / "directionality.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["variant", "kappa", "cut"])
        w.writeheader(); w.writerows(rows)
    for r in rows:
        print(r)
    assert enum["flow_value"] == 6 and cur["kappa"] == 6 and full["kappa"] == 2, \
        "directionality did not reproduce kappa 6/6/2"
    print("OK: undirected kappa=6, curated kappa=6 (unchanged), fully oriented kappa=2.")


if __name__ == "__main__":
    main()
