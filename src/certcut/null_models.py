"""
Permutation null models for significance testing.

Purpose
-------
The blocking set is selected by topology alone. To test whether its biological
properties (complement-cascade enrichment; recovery of evidenced drug targets)
exceed chance, we compare the observed statistic against size-matched random
protein sets drawn under increasingly strict null models:

    degree_matched_null      -- random sets matched on node degree
    terminal_distance_null   -- additionally matched on axis proximity
                                d(v, S) + d(v, T)

The degree-matched null controls for the trivial fact that high-degree proteins
are easier to hit; the terminal-distance null further controls for simply being
close to the pre-specified endpoints, isolating the contribution of *compact
separation* from mere axis proximity.

Manuscript relation
-------------------
    Results IV.G  (pathway enrichment 19.4x; degree-matched permutation
                   reproduces it in fewer than 0.05% of draws, p ~= 5e-5)
    Results IV.F / Table III (benchmark; p_deg, p_axis)
    Methods / Reproducibility (B = 20,000; fixed seeds)

Exact p-values reported in the paper come from the benchmark scripts run with
their recorded seeds; this module provides the matched-sampling machinery.
"""
from __future__ import annotations
import numpy as np
import networkx as nx


def _decile_bins(values, n_bins=10):
    """Map each key to a quantile bin index over its numeric value."""
    items = sorted(values.items(), key=lambda kv: kv[1])
    keys = [k for k, _ in items]
    bins = {}
    n = len(keys)
    for rank, k in enumerate(keys):
        bins[k] = min(n_bins - 1, rank * n_bins // n)
    return bins


def _matched_sample(observed, candidate_bins, bin_to_nodes, rng):
    """Draw one random candidate per observed protein from its matched bin."""
    drawn = set()
    for v in observed:
        b = candidate_bins[v]
        pool = [x for x in bin_to_nodes[b] if x not in drawn]
        if not pool:                       # fall back to any unused candidate
            pool = [x for x in candidate_bins if x not in drawn]
        drawn.add(pool[int(rng.integers(len(pool)))])
    return drawn


def degree_matched_null(G, observed, score_fn, B=20000, seed=20260601,
                        n_bins=10, exclude=None):
    """Empirical p-value of ``score_fn(observed)`` under a degree-matched null.

    Parameters
    ----------
    G : networkx.Graph
    observed : iterable[str]   -- the protein set under test (e.g. the cut)
    score_fn : callable(set) -> float   -- larger = more extreme
    B : int                    -- number of permutations
    seed : int                 -- RNG seed (reproducibility)
    exclude : set | None       -- proteins never eligible (e.g. protected terminals)

    Returns
    -------
    dict: {observed, p_value, n_ge, B, null_mean}
    """
    rng = np.random.default_rng(seed)
    observed = [v for v in observed if v in G]
    exclude = set(exclude or [])
    deg = {n: d for n, d in G.degree() if n not in exclude}
    bins = _decile_bins(deg, n_bins)
    bin_to_nodes = {}
    for n, b in bins.items():
        bin_to_nodes.setdefault(b, []).append(n)
    obs_score = float(score_fn(set(observed)))
    n_ge = 0
    null = np.empty(B)
    for i in range(B):
        s = _matched_sample(observed, bins, bin_to_nodes, rng)
        sc = float(score_fn(s))
        null[i] = sc
        if sc >= obs_score:
            n_ge += 1
    return {"observed": obs_score, "p_value": (n_ge + 1) / (B + 1),
            "n_ge": n_ge, "B": B, "null_mean": float(null.mean())}


def multi_matched_null(G, observed, score_fn, key_values, B=20000, seed=20260601, n_bins=6):
    """General matched permutation null on one or more binned node properties.

    ``key_values`` is a list of dicts {node: value}; each is binned into quantiles
    and the joint bin defines the matching cell. With one key this is the
    degree-matched null; with [degree, axis-distance] it is the axis null; with
    [degree, axis-distance, axis-membership] it is the strict path null reported
    in Table III (p_deg, p_axis, p_axis+path).

    Returns dict: {observed, p_value, n_ge, B}.
    """
    rng = np.random.default_rng(seed)
    observed = [v for v in observed if v in G]
    bins = [_decile_bins({n: kv[n] for n in G if n in kv}, n_bins) for kv in key_values]
    joint = {}
    for n in G:
        if all(n in b for b in bins):
            joint[n] = tuple(b[n] for b in bins)
    bin_to_nodes = {}
    for n, b in joint.items():
        bin_to_nodes.setdefault(b, []).append(n)
    obs = float(score_fn(set(observed)))
    n_ge = 0
    for _ in range(B):
        drawn = set()
        for v in observed:
            pool = [x for x in bin_to_nodes.get(joint.get(v), []) if x not in drawn]
            if not pool:
                pool = [x for x in joint if x not in drawn]
            drawn.add(pool[int(rng.integers(len(pool)))])
        if float(score_fn(drawn)) >= obs:
            n_ge += 1
    return {"observed": obs, "p_value": (n_ge + 1) / (B + 1), "n_ge": n_ge, "B": B}


def axis_distance_map(G, sources, sinks):
    """Per-node terminal-axis distance d(v, S) + d(v, T) (for null matching)."""
    dS = nx.multi_source_dijkstra_path_length(G, set(s for s in sources if s in G))
    dT = nx.multi_source_dijkstra_path_length(G, set(t for t in sinks if t in G))
    big = G.number_of_nodes() + 1
    return {n: dS.get(n, big) + dT.get(n, big) for n in G}


def terminal_distance_null(G, sources, sinks, observed, score_fn, B=20000,
                           seed=20260601, n_bins=6):
    """Null matched jointly on degree and axis proximity d(v,S)+d(v,T).

    Each protein is binned by (degree decile, axis-distance bin); random sets
    draw one candidate from each observed protein's joint bin, so the null set
    sits at the same network position *and* the same distance from the
    pre-specified endpoints as the cut.
    """
    rng = np.random.default_rng(seed)
    observed = [v for v in observed if v in G]
    dS = nx.multi_source_dijkstra_path_length(G, set(s for s in sources if s in G))
    dT = nx.multi_source_dijkstra_path_length(G, set(t for t in sinks if t in G))
    big = G.number_of_nodes() + 1
    axis = {n: dS.get(n, big) + dT.get(n, big) for n in G}
    deg = {n: d for n, d in G.degree()}
    terminals = set(sources) | set(sinks)
    deg_bin = _decile_bins({n: deg[n] for n in G if n not in terminals}, n_bins)
    axis_bin = _decile_bins({n: axis[n] for n in G if n not in terminals}, n_bins)
    joint = {n: (deg_bin[n], axis_bin[n]) for n in deg_bin}
    bin_to_nodes = {}
    for n, b in joint.items():
        bin_to_nodes.setdefault(b, []).append(n)
    obs_score = float(score_fn(set(observed)))
    n_ge = 0
    for _ in range(B):
        drawn = set()
        for v in observed:
            pool = [x for x in bin_to_nodes.get(joint.get(v, None), []) if x not in drawn]
            if not pool:
                pool = [x for x in joint if x not in drawn]
            drawn.add(pool[int(rng.integers(len(pool)))])
        if float(score_fn(drawn)) >= obs_score:
            n_ge += 1
    return {"observed": obs_score, "p_value": (n_ge + 1) / (B + 1), "n_ge": n_ge, "B": B}
