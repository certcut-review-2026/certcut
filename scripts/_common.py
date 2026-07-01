"""Shared path resolution and helpers for the experiment scripts.

Every script imports paths from here and adds ``src`` to the path, so the
repository runs from any working directory without installation.

Output policy (see the reviewer-facing REPRODUCIBILITY_STATUS.md):
    results/reference_manuscript/   curated, verified outputs that match the paper
    results/generated/{tables,figures,logs}/   everything scripts write at run time
Scripts NEVER overwrite the reference outputs; they write only under generated/.
"""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
DATA = ROOT / "data"
RESULTS = ROOT / "results"
REFERENCE = RESULTS / "reference_manuscript"
GENERATED = RESULTS / "generated"
GEN_TABLES = GENERATED / "tables"
GEN_FIGURES = GENERATED / "figures"
GEN_LOGS = GENERATED / "logs"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

# Canonical analysis inputs (shipped derived data; no real patient-level data).
COVID_EDGES = DATA / "derived_networks" / "string075_giant_component_edges.csv"
COVID_ENDPOINTS = DATA / "endpoints" / "covid_sources_sinks.csv"
IPF_EDGES = DATA / "derived_networks" / "ipf_string075_edges.csv"
IPF_ENDPOINTS = DATA / "endpoints" / "ipf_sources_sinks.csv"
NODE_METADATA = DATA / "derived_networks" / "string075_node_metadata.csv"
SEVERITY = DATA / "derived_networks" / "severity_de_per_protein.csv"
TARGETS = DATA / "benchmark_targets" / "frozen_target_list.csv"
METHOD_PANEL = DATA / "benchmark_methods" / "pre_specified_13_method_panel.csv"
COMPLEMENT_ANN = DATA / "annotations" / "reactome_complement_cascade_membership.csv"
KEGG_ARCS = DATA / "directionality" / "kegg_hsa04610_oriented_arcs.csv"


def ensure_dirs():
    for d in (REFERENCE, GEN_TABLES, GEN_FIGURES, GEN_LOGS):
        d.mkdir(parents=True, exist_ok=True)
