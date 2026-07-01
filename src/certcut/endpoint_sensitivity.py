"""
Endpoint-perturbation and negative-control analyses.

Purpose
-------
The cut is determined entirely by the chosen terminals, so its robustness is
tested by perturbing them: dropping one terminal at a time, swapping in broader
endpoint variants, and -- as negative controls -- replacing the biological
terminals with degree-matched random proteins to confirm the complement signal
is not an artifact of merely seeding any source/sink.

Manuscript relation
-------------------
    Results IV.E (endpoint sensitivity; SERPING1 and APOD recovered 13/13,
                  C3 12/13, CST3 11/13)
    Negative controls: source 5.5%, sink 2.5%, simultaneous 6.7%
    Outputs -> results/generated/tables/endpoint_sensitivity_runs.csv
               results/generated/tables/negative_control.csv
"""
from __future__ import annotations
import numpy as np

from .vertex_cut import min_vertex_cut


def leave_one_terminal_out(undirected_edges, sources, sinks, reference_cut=None):
    """Recompute the cut with each terminal removed in turn.

    Returns
    -------
    list[dict]: one row per dropped terminal with keys
        dropped, role, kappa, cut, overlap_with_reference
    """
    edges = list(undirected_edges)
    if reference_cut is None:
        reference_cut = set(min_vertex_cut(edges, sources, sinks)["cut"])
    reference_cut = set(reference_cut)
    rows = []
    for role, group, other in (("source", sources, sinks), ("sink", sinks, sources)):
        for drop in group:
            kept = [x for x in group if x != drop]
            S = kept if role == "source" else other
            T = other if role == "source" else kept
            res = min_vertex_cut(edges, S, T)
            cut = set(res["cut"])
            rows.append({"dropped": drop, "role": role, "kappa": res["kappa"],
                         "cut": sorted(cut),
                         "overlap_with_reference": sorted(cut & reference_cut)})
    return rows


def recovery_frequency(rows, proteins):
    """Fraction of leave-one-out runs in which each protein was recovered."""
    n = len(rows)
    return {p: sum(p in r["cut"] for r in rows) / n for p in proteins}


def degree_matched_terminal_control(G, sources, sinks, score_fn, which="both",
                                    B=1000, seed=20260601, obs_override=None):
    """Replace biological terminals with degree-matched random proteins.

    For each of ``B`` draws, sample random source/sink sets matched on degree to
    the real terminals, compute the resulting cut, and evaluate ``score_fn`` on
    it (e.g. number of complement-cascade members). Returns the fraction of
    random terminal choices that reach or exceed the real complement signal --
    the negative-control "false-positive" rate quoted in the paper.

    ``which`` in {"source", "sink", "both"} selects what is randomized.
    ``obs_override`` fixes the observed reference score; pass the complement
    count of the canonical representative cut so the baseline is independent of
    which equivalent minimum cut the solver happens to return.
    """
    rng = np.random.default_rng(seed)
    edges = list(G.edges())
    deg = {n: d for n, d in G.degree()}
    by_deg = {}
    for n, d in deg.items():
        by_deg.setdefault(d, []).append(n)
    if obs_override is not None:
        obs = float(obs_override)
    else:
        obs = float(score_fn(set(min_vertex_cut(edges, sources, sinks)["cut"])))

    def match(terms):
        out = []
        for t in terms:
            pool = by_deg.get(deg[t], [t])
            out.append(pool[int(rng.integers(len(pool)))])
        return out

    n_ge = 0
    for _ in range(B):
        S = match(sources) if which in ("source", "both") else list(sources)
        T = match(sinks) if which in ("sink", "both") else list(sinks)
        try:
            c = set(min_vertex_cut(edges, S, T)["cut"])
        except Exception:
            continue
        if float(score_fn(c)) >= obs:
            n_ge += 1
    return {"observed": obs, "rate_ge": (n_ge + 1) / (B + 1), "B": B, "which": which}
