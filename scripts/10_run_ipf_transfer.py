"""
Transfer to a second disease axis: idiopathic pulmonary fibrosis (IPF).

Manuscript outputs:
    - Results IV (Transfer to a second disease axis)
    - Non-degenerate axis (no source adjacent to a protected sink); kappa = 13
    - results/generated/tables/ipf_cut.csv
Inputs:
    - data/derived_networks/ipf_string075_edges.csv  (STRING >= 0.75 functional
      subgraph for the TGF-beta -> ECM-remodeling neighborhood, queried verbatim)
    - data/endpoints/ipf_sources_sinks.csv
Outputs:
    - results/generated/tables/ipf_cut.csv
Notes:
    The IDENTICAL pipeline is applied to a mechanistically distinct disease. The
    cut is larger than in COVID-19 (kappa = 13 vs 6) because the fibrotic axis
    fans out into many redundant matrix-remodeling routes rather than converging
    on a few shared intermediates -- the method is sharpest on axes with a
    genuine bottleneck.

Manifest
--------
    ipf_cut.csv -> Results IV (IPF transfer; kappa = 13 and representative set)
"""
import argparse
import csv
from _common import IPF_EDGES, IPF_ENDPOINTS, RESULTS, ensure_dirs, GEN_TABLES
from certcut.graph_building import load_edge_list, load_endpoints
from certcut.vertex_cut import min_vertex_cut


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--edges", default=str(IPF_EDGES))
    ap.add_argument("--endpoints", default=str(IPF_ENDPOINTS))
    args = ap.parse_args()
    ensure_dirs()

    G = load_edge_list(args.edges)
    sources, sinks = load_endpoints(args.endpoints)

    # non-degeneracy: no source directly adjacent to a protected sink
    adjacent = any(G.has_edge(s, t) for s in sources for t in sinks if s in G and t in G)
    res = min_vertex_cut(list(G.edges()), sources, sinks)
    print(f"axis non-degenerate (no source-sink adjacency): {not adjacent}")
    print(f"IPF kappa = {res['kappa']}")
    print(f"representative set = {res['cut']}")

    with open(GEN_TABLES / "ipf_cut.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["kappa", "non_degenerate", "representative_cut"])
        w.writerow([res["kappa"], not adjacent, ";".join(res["cut"])])

    assert res["kappa"] == 13 and not adjacent, "IPF transfer did not reproduce kappa=13"
    print("OK: reproduced non-degenerate IPF axis with kappa = 13.")


if __name__ == "__main__":
    main()
