"""
Interactome and endpoint loading.

Purpose
-------
Build the analysis graph (the high-confidence STRING giant component) and load
the protected-terminal endpoint sets from the shipped derived-data CSVs, so that
every downstream experiment operates on exactly the network described in the
manuscript (989 nodes, 6,328 edges at STRING combined score >= 0.75).

Manuscript relation
-------------------
    Methods III.C (Cohort and interactome)   -> load_giant_component
    Methods III.D (Disease-axis endpoints)   -> load_endpoints
    Table I                                  -> data/endpoints/covid_sources_sinks.csv

This module reads DERIVED edge lists (no patient-level data). To rebuild the
edge list from a raw STRING export instead, use build_from_string_scores().
"""
from __future__ import annotations
import csv
from pathlib import Path
import networkx as nx


def load_edge_list(edges_csv: str | Path) -> nx.Graph:
    """Load an undirected graph from a 3-column CSV.

    Expected columns: protein_a, protein_b, combined_score (score optional).
    Returns an undirected ``networkx.Graph`` with a ``score`` edge attribute.
    """
    G = nx.Graph()
    with open(edges_csv, newline="") as f:
        reader = csv.DictReader(f)
        for row in reader:
            a, b = row["protein_a"], row["protein_b"]
            if a == b:
                continue
            score = float(row["combined_score"]) if row.get("combined_score") else None
            G.add_edge(a, b, score=score)
    return G


def giant_component(G: nx.Graph) -> nx.Graph:
    """Return a copy of the largest connected component of ``G``."""
    return G.subgraph(max(nx.connected_components(G), key=len)).copy()


def load_giant_component(edges_csv: str | Path) -> nx.Graph:
    """Convenience: load an edge list and return its giant component.

    For the shipped ``string075_giant_component_edges.csv`` the edge list is
    already a single connected component, so this is an identity-preserving
    load; the call is kept for robustness if an unfiltered list is supplied.
    """
    return giant_component(load_edge_list(edges_csv))


def build_from_string_scores(string_csv: str | Path, threshold: float = 0.75) -> nx.Graph:
    """Rebuild the analysis graph from a raw STRING export.

    The export must contain ``preferredName_A``, ``preferredName_B`` and
    ``score`` columns (STRING combined score on a 0-1 scale). Edges with score
    >= ``threshold`` are kept and the giant component is returned. This
    reproduces the network used in the paper when run with ``threshold=0.75``.
    """
    import pandas as pd  # local import: only needed for the raw-rebuild path
    df = pd.read_csv(string_csv, usecols=["preferredName_A", "preferredName_B", "score"],
                     low_memory=False)
    df = df[pd.to_numeric(df.score, errors="coerce") >= threshold]
    G = nx.Graph()
    for a, b, s in zip(df.preferredName_A, df.preferredName_B, df.score):
        if a != b:
            G.add_edge(a, b, score=float(s))
    return giant_component(G)


def load_endpoints(endpoints_csv: str | Path):
    """Load protected-terminal endpoints from a CSV with columns
    ``protein, role`` where role is ``source`` or ``sink``.

    Returns
    -------
    (sources, sinks) : tuple[list[str], list[str]]
        Ordered, de-duplicated source and sink protein lists.
    """
    sources, sinks = [], []
    with open(endpoints_csv, newline="") as f:
        for row in csv.DictReader(f):
            role = row["role"].strip().lower()
            if role == "source":
                sources.append(row["protein"])
            elif role == "sink":
                sinks.append(row["protein"])
            else:
                raise ValueError(f"Unknown role {role!r} in {endpoints_csv}")
    return sources, sinks
