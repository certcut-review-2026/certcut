# MANIFEST — files mapped to the manuscript

## Scripts → manuscript outputs

| Script | Manuscript output | Result file(s) (under results/) | Verifies |
|--------|-------------------|----------------|----------|
| `01_build_string_network.py` | Methods III.C | `generated/logs/network_summary.txt` | 989 nodes, 6,328 edges |
| `02_run_primary_certcut.py` | Fig. 2; Results IV.A | `primary_cut.csv`, `menger_certificate_paths.csv` | κ = 6; Menger certificate; canonical cut |
| `03_enumerate_all_minimum_cuts.py` | Results IV.A | `all_minimum_cuts.csv`, `membership_frequency.csv` | 12 cuts; essential core |
| `04_run_network_robustness.py` | Table II | `network_robustness.csv` | κ = 9/6/3 at 0.70/0.75/0.85 |
| `05_run_endpoint_sensitivity.py` | Results IV.E | `endpoint_sensitivity_runs.csv`, `endpoint_recovery_frequency.csv`, `negative_control.csv` | APOD/SERPING1 13/13; degree-matched terminal controls reproduce the enrichment in 2.5–6.7% of draws |
| `06_run_directionality_analysis.py` | Results IV (Directionality) | `directionality.csv` | undirected κ=6; curated κ=6; full κ=2 |
| `07_run_external_corrob_demichev.py` | Fig. 4; Results IV | `severity_meta.csv` | per-protein meta g; CST3 I² = 88% |
| `08_run_covimapp_corrob.py` | Results IV (CoViMAPP) | `covimapp_corroboration.csv` | SERPING1 +1.25, C2 +0.55 |
| `09_run_benchmark_methods.py` | Table III | `benchmark_tableIII_full.csv`, `benchmark_tableIII_display.csv` | cut p_deg/p_axis/p_axis+path = 0.0007/0.0161/0.0004; Bonferroni denom 13 |
| `10_run_ipf_transfer.py` | Results IV (IPF) | `ipf_cut.csv` | non-degenerate axis; κ = 13 |
| `11_make_all_figures.py` | Fig. 3, Fig. 4 | `generated/figures/fig3_*.pdf`, `fig4_*.pdf` | regenerates data-driven figures |
| `12_run_prognostic_bootstrap.py` | Results IV (Prognostic) | `prognostic_bootstrap*.csv` | bootstrap C-index CIs (needs patient data; synthetic demo otherwise) |
| `13_run_complement_enrichment.py` | Results IV.G; abstract | `complement_enrichment.csv` | 19.4×; hypergeometric p = 1.67e-5; permutation p |

`figures_static/fig1_workflow.tex` and `fig2_menger_certificate.tex` hold the
TikZ source for Figures 1 and 2 (vector figures built in LaTeX).

## Library (`src/certcut/`) → role

| Module | Role |
|--------|------|
| `graph_building.py` | load interactome / endpoints; giant component |
| `vertex_cut.py` | node splitting + max-flow → minimum protected-terminal cut |
| `cut_enumeration.py` | enumerate all minimum cuts (Picard–Queyranne); essential core |
| `menger_certificate.py` | extract / verify the vertex-disjoint routes |
| `directed_vertex_cut.py` | directionality: curated / full edge orientation |
| `null_models.py` | degree-matched, terminal-distance, multi-key permutation nulls |
| `endpoint_sensitivity.py` | leave-one-terminal-out; degree-matched negative controls |
| `benchmarking.py` | competing methods; faithful Table III nulls (p_deg/p_axis/p_axis+path) |
| `prognostic.py` | PC1 signature + bootstrap C-index CIs + Cox hazard ratio |
| `plotting.py` | Fig. 3 scatter and Fig. 4 forest helpers |

## Data → description

| File | Description |
|------|-------------|
| `derived_networks/string0{70,75,85}_giant_component_edges.csv` | STRING giant components at three thresholds |
| `derived_networks/string075_node_metadata.csv` | degree, \|Welch t\|, role, blocking-set/core flags |
| `derived_networks/ipf_string075_edges.csv` | IPF TGF-β→ECM STRING subgraph |
| `derived_networks/severity_de_per_protein.csv` | per-cohort Hedges g / SE (Demichev) |
| `endpoints/covid_sources_sinks.csv`, `ipf_sources_sinks.csv` | protected terminals |
| `annotations/reactome_complement_cascade_membership.csv` | 34 Reactome complement proteins |
| `annotations/axis_membership.csv` | complement/coagulation flag for the p_axis+path null |
| `directionality/kegg_hsa04610_oriented_arcs.csv` | curated directed arcs |
| `benchmark_targets/frozen_target_list.csv` | frozen strict clinical targets |
| `benchmark_targets/covimapp_reported_smd.csv` | CoViMAPP reported effects |
| `benchmark_methods/pre_specified_13_method_panel.csv` | the 13-method panel (Bonferroni denominator) |
| `clinical/example_prognostic_synthetic.csv` | SYNTHETIC demo (not real patients) |
| `clinical/charite_patient_table_schema.md`, `how_to_obtain_charite_data.md` | prognostic-data docs |

## Outputs

`results/reference_manuscript/` holds curated outputs that match the paper and is
never overwritten; scripts write only to `results/generated/{tables,figures,logs}/`.

## Tests

| Test | Proves |
|------|--------|
| `tests/test_vertex_cut_small_graph.py` | cut size, two-cut enumeration, uniform frequency, forced bottleneck |
| `tests/test_menger_certificate.py` | #disjoint routes = κ; each route crosses one cut protein |

See **REPRODUCIBILITY_STATUS.md** for the per-claim exact / reviewer-data /
reference classification, and **PROVENANCE.md** + **SHA256SUMS** for data origins.
