"""
Directed protected-terminal vertex cut (directionality robustness).

Purpose
-------
Test whether edge orientation changes the blocking set. Complement and
coagulation are biochemically directed cascades, so we recompute the cut on the
SAME STRING >= 0.75 network (989 nodes, 6,328 edges) with direction as the only
variable.

Two orientation regimes (manuscript Results IV, Directionality robustness):
  * curated:  orient only edges that carry a curated KEGG arc (hsa04610);
              edges without a curated direction stay bidirectional.
              -> cut unchanged (kappa = 6, same representative set).
  * full:     force every edge to a single orientation, using the curated arc
              where available and otherwise a low-to-high-degree topological
              rule. -> cut contracts to a two-protein separator (kappa = 2).
              The SPECIFIC pair depends on the heuristic orientation assigned to
              non-curated edges (the resolver); this implementation returns
              {C5, SERPINC1}. Because the pair is resolver-dependent, the
              manuscript reports kappa = 2 without naming a fixed pair.

Method
------
Same node-splitting maximum-flow machinery as the undirected case, but each
undirected interaction is replaced by directed arc(s) according to the chosen
orientation before splitting. Protected terminals keep infinite internal
capacity; removable proteins keep unit capacity.
"""
from __future__ import annotations
import networkx as nx

INF = 10 ** 9


def _orient(undirected_edges, arcs, mode, degree=None):
    """Return a set of directed arcs (u_out -> v_in pairs handled by caller).

    ``arcs`` maps frozenset({u, v}) -> (source, target) for curated directions.
    mode 'curated': curated pairs one-way, others both ways.
    mode 'full'   : curated pairs one-way; uncurated oriented low->high degree.
    """
    directed = []
    for u, v in undirected_edges:
        key = frozenset((u, v))
        if key in arcs:
            s, t = arcs[key]
            directed.append((s, t))
        elif mode == "curated":
            directed.append((u, v)); directed.append((v, u))
        else:  # full orientation by a topological low-to-high-degree rule
            du, dv = degree[u], degree[v]
            if (du, u) <= (dv, v):
                directed.append((u, v))
            else:
                directed.append((v, u))
    return directed


def directed_min_vertex_cut(undirected_edges, sources, sinks, kegg_arcs, mode="curated"):
    """Minimum protected-terminal vertex cut on an oriented version of the graph.

    Parameters
    ----------
    kegg_arcs : iterable of (source, target) curated directed arcs.
    mode : 'curated' or 'full'.

    Returns
    -------
    dict: {kappa, cut, mode}
    """
    edges = list(undirected_edges)
    nodes = {n for e in edges for n in e}
    degree = {}
    for u, v in edges:
        degree[u] = degree.get(u, 0) + 1
        degree[v] = degree.get(v, 0) + 1
    arc_map = {}
    for s, t in kegg_arcs:
        if s in nodes and t in nodes:
            arc_map[frozenset((s, t))] = (s, t)
    directed = _orient(edges, arc_map, mode, degree)

    G = nx.DiGraph()
    protected = set(sources) | set(sinks)
    for v in nodes:
        G.add_edge((v, "in"), (v, "out"), capacity=INF if v in protected else 1)
    for s, t in directed:
        G.add_edge((s, "out"), (t, "in"), capacity=INF)
    S, T = "__S__", "__T__"
    for s in sources:
        if s in nodes:
            G.add_edge(S, (s, "in"), capacity=INF)
    for t in sinks:
        if t in nodes:
            G.add_edge((t, "out"), T, capacity=INF)

    flow_value, partition = nx.minimum_cut(G, S, T, flow_func=nx.algorithms.flow.preflow_push)
    reach = set(partition[0])
    cut = sorted(v for v in nodes if (v, "in") in reach and (v, "out") not in reach
                 and v not in protected)
    return {"kappa": int(flow_value), "cut": cut, "mode": mode}
