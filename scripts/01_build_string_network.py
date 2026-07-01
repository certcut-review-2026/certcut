"""
Build / verify the high-confidence STRING analysis network.

Manuscript outputs:
    - Methods III.C: 989-node, 6,328-edge STRING >= 0.75 giant component
Inputs:
    - data/derived_networks/string075_giant_component_edges.csv  (shipped)
    - OR a raw STRING export via --string-csv (columns preferredName_A/B, score)
Outputs:
    - results/generated/logs/network_summary.txt
Notes:
    The shipped edge list IS the derived 0.75 giant component. With --string-csv
    pointing at a raw STRING combined-score export, this script rebuilds it from
    scratch at --threshold (default 0.75) and confirms the node/edge counts,
    demonstrating the network is reproducible from primary data.

Manifest
--------
    file -> data/derived_networks/string075_giant_component_edges.csv
    file -> Methods III.C (network construction)
"""
import argparse
from _common import COVID_EDGES, RESULTS, ensure_dirs, GEN_LOGS
from certcut.graph_building import load_giant_component, build_from_string_scores


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--string-csv", default=None,
                    help="raw STRING export to rebuild the network from (optional)")
    ap.add_argument("--threshold", type=float, default=0.75,
                    help="STRING combined-score cutoff (default 0.75)")
    args = ap.parse_args()
    ensure_dirs()

    if args.string_csv:
        G = build_from_string_scores(args.string_csv, args.threshold)
        provenance = f"rebuilt from {args.string_csv} at score >= {args.threshold}"
    else:
        G = load_giant_component(COVID_EDGES)
        provenance = f"loaded shipped derived edge list {COVID_EDGES.name}"

    summary = (f"STRING >= {args.threshold} giant component\n"
               f"  source: {provenance}\n"
               f"  nodes : {G.number_of_nodes()}\n"
               f"  edges : {G.number_of_edges()}\n")
    print(summary)
    (GEN_LOGS / "network_summary.txt").write_text(summary)
    assert G.number_of_nodes() == 989 and G.number_of_edges() == 6328, \
        "network does not match the manuscript (989 nodes, 6328 edges)"
    print("OK: matches manuscript (989 nodes, 6,328 edges).")


if __name__ == "__main__":
    main()
