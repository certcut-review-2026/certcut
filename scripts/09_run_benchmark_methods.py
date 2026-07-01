"""
Matched-budget benchmark against competing network methods (Table III).

Manuscript outputs:
    - Results IV.F, Table III
    - Three nulls side by side at the k=6 budget: p_deg, p_axis (degree + axis
      proximity), p_axis+path (degree + axis + complement/coagulation membership)
    - At k=6, the vertex cut and the terminal-masked Bang edge cut each recover
      two strict targets (C3, SERPING1). Centrality/diffusion/module rankings
      recover at most one target -- exact betweenness recovers SERPING1 -- and
      none survives the matched nulls or the Bonferroni 0.05/13 threshold; only
      the cut and the Bang edge cut are significant.
    - Bonferroni denominator = 13 (the full pre-specified method panel; all 13
      appear in the full table, with non-implemented methods as documented
      zero-hit reference rows).
    - results/generated/tables/benchmark_tableIII_full.csv  (all methods, all nulls)
    - results/generated/tables/benchmark_tableIII_display.csv  (manuscript subset)
Inputs:
    - data/derived_networks/string075_giant_component_edges.csv
    - data/endpoints/covid_sources_sinks.csv
    - data/benchmark_targets/frozen_target_list.csv  (strict targets, frozen)
    - data/benchmark_methods/pre_specified_13_method_panel.csv
    - data/annotations/axis_membership.csv  (for the p_axis+path null)
Outputs:
    - results/generated/tables/benchmark_tableIII_full.csv
    - results/generated/tables/benchmark_tableIII_display.csv
Notes:
    p_deg controls for degree; p_axis additionally for terminal-axis proximity
    d(v,S)+d(v,T); p_axis+path additionally for broad complement/coagulation
    membership. The exact published p-values use B=20,000 with the recorded seed;
    reduce --B for a fast smoke run (the recovery pattern is exact regardless of B).

Manifest
--------
    benchmark_tableIII_full.csv    -> Table III (full method panel, three nulls)
    benchmark_tableIII_display.csv -> Table III (manuscript-displayed subset)
"""
import argparse
import csv
import pandas as pd
from _common import (COVID_EDGES, COVID_ENDPOINTS, TARGETS, METHOD_PANEL, DATA,
                     GEN_TABLES, ensure_dirs)
from certcut.graph_building import load_giant_component, load_endpoints
from certcut.benchmarking import competing_rankings, recovery_at_budget, three_null_pvalues


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--edges", default=str(COVID_EDGES))
    ap.add_argument("--endpoints", default=str(COVID_ENDPOINTS))
    ap.add_argument("--targets", default=str(TARGETS))
    ap.add_argument("--k", type=int, default=6)
    ap.add_argument("--B", type=int, default=20000)
    ap.add_argument("--seed", type=int, default=20260601)
    ap.add_argument("--quick", action="store_true", help="fast smoke run: sets --B 200")
    args = ap.parse_args()
    if args.quick:
        args.B = 200
    ensure_dirs()

    G = load_giant_component(args.edges)
    sources, sinks = load_endpoints(args.endpoints)
    targets = set(pd.read_csv(args.targets).protein)
    panel = pd.read_csv(METHOD_PANEL)
    bonferroni_denom = len(panel)

    # competing_rankings returns the IMPLEMENTED methods (the cut at its native
    # size 6, the Bang edge cut at its native endpoint set, ranked methods at
    # top-k). Method names match the panel exactly so the merge is clean.
    noms = competing_rankings(G, sources, sinks, k=args.k)

    # Build one row per panel method (all 13), so the Bonferroni denominator (13)
    # is transparent. Implemented methods are computed; the rest are documented
    # zero-hit reference rows (their published behavior recovers no strict target).
    rows = []
    for _, m in panel.iterrows():
        name, family = m["method"], m["family"]
        implemented = str(m["implemented"]).strip().lower() == "yes"
        shown = str(m["shown_in_display_table"]).strip().lower() == "yes"
        if implemented and name in noms:
            nominated = noms[name]
            hits_set = sorted(set(nominated) & targets)
            hits = len(hits_set)
            if hits > 0:
                pd_, pa_, pap_ = three_null_pvalues(G, nominated, targets, sources,
                                                    sinks, seed=args.seed, B=args.B)
            else:
                pd_ = pa_ = pap_ = None
            status = "computed"
            recovered = ";".join(hits_set)
        else:
            hits, pd_, pa_, pap_, recovered = 0, None, None, None, ""
            status = "reference_documented"
        rows.append({"method": name, "family": family,
                     "implemented": "yes" if implemented else "no",
                     "shown_in_display_table": "yes" if shown else "no",
                     "hits": hits, "precision_at_k": round(hits / args.k, 3),
                     "recovered": recovered,
                     "p_deg": _fmt(pd_), "p_axis": _fmt(pa_), "p_axis+path": _fmt(pap_),
                     "status": status})
        print({k: rows[-1][k] for k in ("method", "hits", "recovered", "p_deg",
                                        "p_axis", "p_axis+path", "status")})

    fields = ["method", "family", "implemented", "shown_in_display_table", "hits",
              "precision_at_k", "recovered", "p_deg", "p_axis", "p_axis+path", "status"]
    with open(GEN_TABLES / "benchmark_tableIII_full.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields); w.writeheader(); w.writerows(rows)
    with open(GEN_TABLES / "benchmark_tableIII_display.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields); w.writeheader()
        w.writerows([r for r in rows if r["shown_in_display_table"] == "yes"])

    print(f"\nBonferroni denominator = {bonferroni_denom}; threshold 0.05/{bonferroni_denom} "
          f"= {0.05/bonferroni_denom:.4f}")
    cut_row = next(r for r in rows if r["method"].startswith("CertCut"))
    assert cut_row["hits"] == 2, "CertCut should recover 2 strict targets at k=6"
    print("OK: wrote full and display Table III with p_deg, p_axis, p_axis+path.")


def _fmt(p):
    return "" if p is None else f"{p:.4f}"


if __name__ == "__main__":
    main()
