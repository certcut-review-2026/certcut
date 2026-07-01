"""
Complement-cascade enrichment of the blocking set.

Manuscript outputs:
    - Results IV.G (pathway enrichment); abstract
    - Reactome complement-cascade enrichment = 19.4x
    - hypergeometric p = 1.67e-5
    - degree-matched permutation p ~= 5e-5 (B=20,000, seed 20260523): the
      enrichment is reproduced in fewer than 0.05% of degree-matched draws
    - results/generated/tables/complement_enrichment.csv
Inputs:
    - data/derived_networks/string075_giant_component_edges.csv
    - data/annotations/reactome_complement_cascade_membership.csv  (34 proteins)
Outputs:
    - results/generated/tables/complement_enrichment.csv
Notes:
    Four of the six blocking-set proteins (C2, C3, C4A, SERPING1) belong to the
    Reactome complement cascade. Fold enrichment and the hypergeometric p-value use
    the 34-protein Reactome annotation against the 989-node background, matching the
    manuscript. The degree-matched permutation null draws size-6 protein sets
    matched on node degree and counts how often they contain at least as many
    complement members as the cut.

Manifest
--------
    complement_enrichment.csv -> Results IV.G / abstract (19.4x, hypergeometric &
                                 degree-matched permutation p-values)
"""
import argparse
import csv
import pandas as pd
from scipy import stats
from _common import COVID_EDGES, COMPLEMENT_ANN, GEN_TABLES, ensure_dirs
from certcut.graph_building import load_giant_component
from certcut.null_models import degree_matched_null

CUT = ["APOD", "C2", "C3", "C4A", "CST3", "SERPING1"]


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--edges", default=str(COVID_EDGES))
    ap.add_argument("--annotation", default=str(COMPLEMENT_ANN))
    ap.add_argument("--B", type=int, default=20000)
    ap.add_argument("--seed", type=int, default=20260523)
    ap.add_argument("--quick", action="store_true", help="fast smoke run: sets --B 2000")
    args = ap.parse_args()
    if args.quick:
        args.B = 2000
    ensure_dirs()

    G = load_giant_component(args.edges)
    background = G.number_of_nodes()
    complement = set(pd.read_csv(args.annotation).protein)
    K = len(complement)                       # 34, Reactome annotation size
    n = len(CUT)
    x = len(set(CUT) & complement)            # 4 (C2, C3, C4A, SERPING1)

    fold = (x / n) / (K / background)
    p_hyper = float(stats.hypergeom.sf(x - 1, background, K, n))
    score = lambda s: len(set(s) & complement)
    p_perm = degree_matched_null(G, CUT, score, B=args.B, seed=args.seed)["p_value"]

    print(f"background = {background}; complement annotation = {K}; cut hits = {x}")
    print(f"fold enrichment = {fold:.1f}x")
    print(f"hypergeometric p = {p_hyper:.2e}")
    print(f"degree-matched permutation p = {p_perm:.2e}  (B={args.B}, seed={args.seed})")

    with open(GEN_TABLES / "complement_enrichment.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["metric", "value"])
        w.writerow(["background_nodes", background])
        w.writerow(["complement_annotation_size", K])
        w.writerow(["cut_complement_hits", x])
        w.writerow(["fold_enrichment", f"{fold:.1f}"])
        w.writerow(["hypergeometric_p", f"{p_hyper:.3e}"])
        w.writerow(["degree_matched_permutation_p", f"{p_perm:.3e}"])
        w.writerow(["permutation_B", args.B])
        w.writerow(["permutation_seed", args.seed])

    assert abs(fold - 19.4) < 0.1 and abs(p_hyper - 1.67e-5) < 1e-6, \
        "did not reproduce 19.4x / p=1.67e-5"
    print("OK: reproduced 19.4x complement enrichment, hypergeometric p = 1.67e-5.")


if __name__ == "__main__":
    main()
