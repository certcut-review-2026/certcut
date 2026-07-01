"""
Enumerate ALL minimum vertex cuts and compute per-protein membership frequency.

Purpose
-------
Because several optimal cuts can share the same minimum size, reporting a single
cut would be arbitrary. This module enumerates every minimum cut and ranks each
protein by how often it appears, separating an *essential core* (frequency 1.0,
present in every optimal cut) from *interchangeable* positions.

Method (Picard & Queyranne, 1980)
---------------------------------
1. Node-split the graph (see vertex_cut.build_split); a vertex cut becomes an
   s-t edge cut on internal arcs, with protected terminals at INF capacity.
2. Compute a maximum flow and build the residual graph.
3. Condense residual strongly connected components into a DAG. Every minimum
   s-t cut corresponds to a "closed set" X of SCCs that contains the
   super-source SCC, excludes the super-sink SCC, and is closed under residual
   out-edges. The cut is the set of saturated internal arcs leaving X.
4. Enumerate all valid closed sets; tally protein membership frequency.

Validated on the textbook two-cut network ({a,b}, {c,d}; each vertex freq 0.5);
see ``tests/test_vertex_cut_small_graph.py``.

Manuscript relation
-------------------
    Results IV.A  (exactly twelve minimum cuts; essential core
                   APOD, C3, CST3, SERPING1)
    Table (membership frequency) -> results/generated/tables/membership_frequency.csv
"""
from __future__ import annotations
from itertools import product
import networkx as nx

from .vertex_cut import build_split, INF


def _residual_graph(G, flow):
    """Directed graph of arcs with positive residual capacity (incl. reverse)."""
    R = nx.DiGraph()
    for u, v, d in G.edges(data=True):
        c, f = d["capacity"], flow[u].get(v, 0)
        if c - f > 0:
            R.add_edge(u, v)
        if f > 0:
            R.add_edge(v, u)
    R.add_nodes_from(G.nodes())
    return R


def enumerate_min_cuts(undirected_edges, sources, sinks, max_free: int = 22):
    """Enumerate every minimum protected-terminal vertex cut.

    Parameters
    ----------
    undirected_edges : iterable of (u, v)
    sources, sinks   : iterable of str -- protected terminals
    max_free : int
        Safety bound: if the residual DAG has more than this many "free"
        components the number of cuts can be exponential; the function then
        returns counts only (no exhaustive enumeration).

    Returns
    -------
    dict with keys:
        flow_value        : int        -- kappa(S, T)
        n_cuts            : int        -- number of distinct minimum cuts
        n_free_components : int
        frequency         : {protein: fraction of cuts containing it}
        cuts              : list[frozenset[str]]  -- all minimum cuts
    """
    G, S, T = build_split(undirected_edges, sources, sinks)
    flow_value, flow = nx.maximum_flow(G, S, T, flow_func=nx.algorithms.flow.preflow_push)
    R = _residual_graph(G, flow)

    sccs = list(nx.strongly_connected_components(R))
    comp_of = {n: i for i, c in enumerate(sccs) for n in c}
    D = nx.condensation(R, scc=sccs)
    src_c, snk_c = comp_of[S], comp_of[T]

    forced_src = nx.descendants(D, src_c) | {src_c}   # always source-side
    forced_snk = nx.ancestors(D, snk_c) | {snk_c}     # always sink-side
    free = [c for c in D.nodes() if c not in forced_src and c not in forced_snk]

    if len(free) > max_free:
        return {"flow_value": int(flow_value), "n_cuts": None,
                "n_free_components": len(free), "frequency": None, "cuts": None,
                "note": "too many free components for exhaustive enumeration"}

    def saturated_internal_cut(Xset):
        """Proteins whose removable internal arc leaves X while saturated."""
        cut = set()
        for u, v, d in G.edges(data=True):
            if (isinstance(u, tuple) and isinstance(v, tuple)
                    and u[0] == v[0] and u[1] == "in" and v[1] == "out"):
                if comp_of[u] in Xset and comp_of[v] not in Xset:
                    if d["capacity"] < INF and d["capacity"] - flow[u].get(v, 0) == 0:
                        cut.add(u[0])
        return frozenset(cut)

    cuts = set()
    for bits in product([0, 1], repeat=len(free)):
        F = {free[i] for i, b in enumerate(bits) if b}
        X = set(forced_src) | F
        ok = True
        for c in F:                       # closure under residual out-edges
            for succ in D.successors(c):
                if succ in forced_snk or succ not in X:
                    ok = False
                    break
            if not ok:
                break
        if ok:
            cuts.add(saturated_internal_cut(X))

    cuts = [c for c in cuts if len(c) == int(flow_value)]
    freq = {}
    for c in cuts:
        for p in c:
            freq[p] = freq.get(p, 0) + 1
    n = len(cuts)
    freq = {p: v / n for p, v in freq.items()}
    return {"flow_value": int(flow_value), "n_cuts": n,
            "n_free_components": len(free), "frequency": freq, "cuts": cuts}


def essential_core(frequency: dict) -> list:
    """Proteins present in *every* minimum cut (membership frequency == 1.0)."""
    return sorted(p for p, v in frequency.items() if abs(v - 1.0) < 1e-9)
