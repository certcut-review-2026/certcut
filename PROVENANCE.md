# PROVENANCE

How each shipped derived file was produced. All human-derived quantities are
aggregate statistics from previously published, publicly available cohorts; no
patient-level data are redistributed.

| Source | What was used | Version / query | File(s) generated |
|--------|---------------|-----------------|-------------------|
| STRING v12.0 | functional-association combined score ≥ 0.75 (also 0.70, 0.85) | queried June 2026 | `data/derived_networks/string0{70,75,85}_giant_component_edges.csv` |
| STRING v12.0 | per-protein degree in the 0.75 giant component | derived | `data/derived_networks/string075_node_metadata.csv` (degree, role, flags) |
| Overmyer et al. | case-control \|Welch t\| (102 COVID-19 vs 23 non-COVID) | original cohort | `string075_node_metadata.csv` (abs_welch_t column) |
| Reactome | complement-cascade membership (34 proteins) | R-HSA-166658 | `data/annotations/reactome_complement_cascade_membership.csv` |
| Reactome + coagulation/acute-phase | axis-membership flag for the p_axis+path null | manual union | `data/annotations/axis_membership.csv` |
| KEGG hsa04610 | curated directed activation/inhibition arcs | Complement and coagulation cascades map | `data/directionality/kegg_hsa04610_oriented_arcs.csv` |
| Demichev et al. | per-cohort Hedges g / SE severity effects (WHO ≥6 vs <6) | Charité, Innsbruck cohorts | `data/derived_networks/severity_de_per_protein.csv` |
| CoViMAPP | reported SMDs for blocking-set proteins | published meta-analysis | `data/benchmark_targets/covimapp_reported_smd.csv` |
| Clinical reviews / trials | frozen host-directed COVID-19 drug-target list | frozen before scoring | `data/benchmark_targets/frozen_target_list.csv` |
| STRING v12.0 (IPF query) | TGF-β → ECM-remodeling subgraph (≥0.75) | queried June 2026 | `data/derived_networks/ipf_string075_edges.csv` |
| (synthetic) | simulated survival table for the prognostic code path | generated, not real | `data/clinical/example_prognostic_synthetic.csv` |

## Integrity

`SHA256SUMS` lists a checksum for every shipped data file. Verify with:

```bash
sha256sum -c SHA256SUMS
```

## Not redistributed (third-party / patient-level)

* Raw STRING / BioGRID / KEGG / Reactome database dumps.
* Patient-level Charité survival and proteomics tables (see
  `data/clinical/how_to_obtain_charite_data.md`).
* The CoViMAPP source dataset (only reported summary statistics are included).
