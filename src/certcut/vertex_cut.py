"""
Protected-terminal minimum vertex cut via node splitting and maximum flow.

Purpose
-------
Compute the smallest set of *intermediate* proteins whose removal disconnects
every modeled route from the protected source set S to the protected sink set T
on an undirected interactome. This is the core operation of the paper.

Method
------
Node splitting (Ahuja-Magnanti-Orlin): each protein v becomes an arc
v_in -> v_out. Removing v <=> cutting that internal arc, so a minimum *vertex*
cut on the original graph equals a minimum *edge* cut on internal arcs of the
split graph, which a single maximum-flow computation solves exactly.

  * intermediate protein internal arc capacity = 1   (removable, unit cost)
  * source/sink internal arc capacity         = INF  (protected terminals)
  * every original interaction arc            = INF  (only proteins are cut)
  * super-source -> each S(in); each T(out) -> super-sink, both INF

"infinite" capacity is implemented as INF = 10**9, a value larger than the
number of removable vertices, so a finite cut can never route through an INF arc.

Manuscript relation
-------------------
    Methods III.E (Problem definition and computation)
    Results  IV.A (six-protein blocking set; kappa(S,T) = 6)

The novelty is this protected-terminal formulation; the max-flow solver
(preflow-push) is classical and used unmodified.
"""
from __future__ import annotations
import networkx as nx

INF = 10 ** 9


def build_split(undirected_edges, sources, sinks):
    """Construct the node-split flow network.

    Parameters
    ----------
    undirected_edges : iterable of (u, v)
        Edges of the undirected interactome.
    sources, sinks : iterable of str
        Protected terminal proteins (never returned in the cut).

    Returns
    -------
    (G, S, T) : (networkx.DiGraph, str, str)
        Directed split graph and the super-source / super-sink node keys.
        Protein internal arcs are ((v, "in"), (v, "out")).
    """
    G = nx.DiGraph()
    nodes = set()
    for u, v in undirected_edges:
        nodes.add(u)
        nodes.add(v)
    S, T = "__S__", "__T__"
    protected = set(sources) | set(sinks)
    for v in nodes:
        G.add_edge((v, "in"), (v, "out"), capacity=INF if v in protected else 1)
    for u, v in undirected_edges:
        if u == v:
            continue
        G.add_edge((u, "out"), (v, "in"), capacity=INF)
        G.add_edge((v, "out"), (u, "in"), capacity=INF)
    for s in sources:
        if s in nodes:
            G.add_edge(S, (s, "in"), capacity=INF)
    for t in sinks:
        if t in nodes:
            G.add_edge((t, "out"), T, capacity=INF)
    return G, S, T


def min_vertex_cut(undirected_edges, sources, sinks):
    """Compute the minimum protected-terminal vertex cut.

    Returns
    -------
    dict with keys:
        kappa     : int   -- cut size = kappa(S, T)
        cut       : list  -- sorted proteins in the (reachable-side) minimum cut
        flow_value: int   -- maximum flow value (equals kappa by max-flow/min-cut)

    The reported ``cut`` is the canonical source-side minimum cut: proteins whose
    internal arc is saturated and crosses from the residual-reachable side of S
    to the unreachable side. Several minimum cuts may exist; see
    ``cut_enumeration`` for the full set and the membership-frequency core.
    """
    edges = list(undirected_edges)
    G, S, T = build_split(edges, sources, sinks)
    flow_value, partition = nx.minimum_cut(G, S, T, flow_func=nx.algorithms.flow.preflow_push)
    reachable, _ = partition
    reachable = set(reachable)
    cut = []
    for v in {n for e in edges for n in e}:
        # internal arc (v,in)->(v,out) crosses the cut and is removable (cap < INF)
        if (v, "in") in reachable and (v, "out") not in reachable:
            cut.append(v)
    cut = sorted(p for p in cut if p not in set(sources) | set(sinks))
    return {"kappa": int(flow_value), "cut": cut, "flow_value": int(flow_value)}


def representative_cut(undirected_edges, sources, sinks):
    """Return just the sorted protein list of one minimum cut (convenience)."""
    return min_vertex_cut(undirected_edges, sources, sinks)["cut"]
