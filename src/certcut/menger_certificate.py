"""
Menger certificate: the vertex-disjoint initiator-to-effector routes.

Purpose
-------
By Menger's theorem the size of a minimum protected-terminal vertex cut equals
the maximum number of internally vertex-disjoint S-to-T paths. Exhibiting kappa
such paths, each crossing exactly one cut protein, certifies that no smaller
blocking set can exist on this network -- the optimality guarantee that
distinguishes the method from heuristic rankings.

Method
------
Decompose the integral maximum flow on the node-split graph into unit paths:
repeatedly trace a super-source -> super-sink path along positive-flow arcs and
subtract one unit, until the flow is exhausted. Each unit path is translated
back into its protein sequence; because intermediate internal arcs have unit
capacity, the paths are internally vertex-disjoint by construction.

Manuscript relation
-------------------
    Fig. 2  (Menger certificate: six vertex-disjoint routes, each crossing one
             cut protein)
    Results IV.A
    Output  -> results/generated/tables/menger_certificate_paths.csv
"""
from __future__ import annotations
import networkx as nx

from .vertex_cut import build_split


def menger_paths(undirected_edges, sources, sinks):
    """Return kappa internally vertex-disjoint S->T routes as protein sequences.

    Returns
    -------
    list[list[str]]
        Each inner list is the ordered protein sequence of one route
        (excluding the artificial super-source/super-sink), e.g.
        ['C1QA', 'C2', 'F2'] where the middle protein(s) are intermediates.
    """
    G, S, T = build_split(undirected_edges, sources, sinks)
    flow_value, flow = nx.maximum_flow(G, S, T, flow_func=nx.algorithms.flow.preflow_push)

    # Build the positive-flow graph with arcs inserted in a fixed sorted order, so
    # the BFS in shortest_path follows a deterministic adjacency and the path
    # decomposition is REPRODUCIBLE run-to-run (several equally-valid certificates
    # exist; sorted insertion fixes one canonical certificate). shortest_path
    # returns simple paths, so flow cycles cannot cause a loop.
    F = nx.DiGraph()
    arcs = sorted(((u, v, f) for u, d in flow.items() for v, f in d.items() if f > 0),
                  key=lambda e: (str(type(e[0])), str(e[0]), str(type(e[1])), str(e[1])))
    for u, v, f in arcs:
        F.add_edge(u, v, f=f)

    paths = []
    for _ in range(int(flow_value)):
        node_path = nx.shortest_path(F, S, T)        # deterministic simple path
        for u, v in zip(node_path, node_path[1:]):
            F[u][v]["f"] -= 1
            if F[u][v]["f"] == 0:
                F.remove_edge(u, v)
        proteins = [n[0] for n in node_path if isinstance(n, tuple) and n[1] == "in"]
        paths.append(proteins)
    paths.sort(key=lambda p: (len(p), p))            # canonical route ordering
    return paths


def verify_certificate(paths, cut, sources, sinks):
    """Check the certificate is valid for a given cut.

    Confirms (1) the routes are internally vertex-disjoint over intermediate
    proteins, and (2) every route crosses exactly one protein of ``cut``.

    Returns
    -------
    dict: {"internally_disjoint": bool, "each_crosses_one_cut": bool,
           "n_paths": int}
    """
    cut = set(cut)
    terminals = set(sources) | set(sinks)
    seen = {}
    disjoint = True
    for p in paths:
        for prot in p:
            if prot in terminals:
                continue
            seen[prot] = seen.get(prot, 0) + 1
            if seen[prot] > 1:
                disjoint = False
    each_one = all(sum(prot in cut for prot in p) == 1 for p in paths)
    return {"internally_disjoint": disjoint, "each_crosses_one_cut": each_one,
            "n_paths": len(paths)}
