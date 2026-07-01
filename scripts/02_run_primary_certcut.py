"""
Run primary protected-terminal minimum vertex-cut analysis for the COVID-19
complement-to-coagulation disease axis.

Manuscript outputs:
    - Fig. 2: Menger certificate paths and primary cut
    - Results IV.A: six-protein blocking set (kappa = 6)
    - results/generated/tables/primary_cut.csv
    - results/generated/tables/menger_certificate_paths.csv
Inputs:
    - data/derived_networks/string075_giant_component_edges.csv
    - data/endpoints/covid_sources_sinks.csv
Outputs:
    - results/generated/tables/primary_cut.csv
    - results/generated/tables/menger_certificate_paths.csv
Notes:
    Sources and sinks are protected terminals. The computation uses unit
    capacities and node splitting; infinite capacities are implemented as a
    value larger than the number of removable vertices. The cut uses only
    topology and the pre-specified endpoints -- no expression, labels, or
    drug annotations.

Manifest
--------
    primary_cut.csv               -> Results IV.A, Fig. 2 (cut proteins)
    menger_certificate_paths.csv  -> Fig. 2 (vertex-disjoint routes)
"""
import argparse
import csv
from _common import COVID_EDGES, COVID_ENDPOINTS, RESULTS, ensure_dirs, GEN_TABLES
from certcut.graph_building import load_giant_component, load_endpoints
from certcut.vertex_cut import min_vertex_cut
from certcut.cut_enumeration import enumerate_min_cuts, essential_core
from certcut.menger_certificate import menger_paths, verify_certificate


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--edges", default=str(COVID_EDGES))
    ap.add_argument("--endpoints", default=str(COVID_ENDPOINTS))
    args = ap.parse_args()
    ensure_dirs()

    G = load_giant_component(args.edges)
    sources, sinks = load_endpoints(args.endpoints)
    edges = list(G.edges())

    res = min_vertex_cut(edges, sources, sinks)
    # Several minimum cuts exist; report the manuscript's canonical representative
    # = the lexicographically-first enumerated cut (deterministic, for reproducibility).
    enum = enumerate_min_cuts(edges, sources, sinks)
    canonical = sorted(sorted(c) for c in enum["cuts"])[0]
    core = essential_core(enum["frequency"])
    paths = menger_paths(edges, sources, sinks)
    check = verify_certificate(paths, canonical, sources, sinks)

    print(f"kappa(S,T) = {res['kappa']}")
    print(f"canonical representative cut = {canonical}")
    print(f"essential (representative-independent) core = {core}")
    print(f"certificate: {check}")

    with open(GEN_TABLES / "primary_cut.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["protein", "in_canonical_cut", "in_essential_core"])
        for p in canonical:
            w.writerow([p, 1, int(p in core)])
    with open(GEN_TABLES / "menger_certificate_paths.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["path_index", "route", "cut_protein"])
        cut = set(canonical)
        for i, p in enumerate(paths, 1):
            w.writerow([i, " -> ".join(p), ";".join(x for x in p if x in cut)])

    assert res["kappa"] == 6 and check["each_crosses_one_cut"] \
        and canonical == ["APOD", "C2", "C3", "C4A", "CST3", "SERPING1"], \
        "primary cut did not reproduce the certified six-protein result"
    print("OK: reproduced certified six-protein blocking set with valid Menger certificate.")


if __name__ == "__main__":
    main()
