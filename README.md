# CertCut — protected-terminal minimum vertex cuts for disease-axis control points

Reproducibility repository for the manuscript
*"Blocking the Disease Axis: Protected-Terminal Vertex Cuts for Control-Point
Discovery in Severe COVID-19."*

This code computes the smallest set of intermediate proteins whose removal blocks
every modeled route from disease initiators (sources) to downstream effectors
(sinks) on a high-confidence interactome, certifies optimality with Menger's
theorem, and reproduces every experiment, table, and data-driven figure in the
paper.

> **Anonymity.** Anonymized for double-blind review: no author names,
> affiliations, emails, file paths, or acknowledgments. Ships only *derived,
> aggregate* data — no patient-level records.

## Quick start

```bash
pip install -r requirements.txt          # Python 3.10; or conda env create -f environment.yml
python3 -m pytest tests/                  # prove the core procedure on tiny graphs
bash run_core_reproduction.sh             # reproduce all deterministic manuscript values
bash run_smoke_tests.sh                   # fast: every script at reduced permutations
```

Outputs are written under `results/generated/`. Curated, verified outputs that
match the paper live in `results/reference_manuscript/` and are never overwritten.
Each script prints an `OK:` line asserting it reproduced the manuscript value.

## Repository layout

```
certcut-review/
  README.md  REPRODUCIBILITY.md  MANIFEST.md  PROVENANCE.md
  REPRODUCIBILITY_STATUS.md      claim -> (exact | reviewer-data | reference) table
  SHA256SUMS                     checksums for every shipped data file
  requirements.txt / environment.yml   pinned environment (Python 3.10)
  LICENSE                        MIT (author identity withheld)
  Makefile  run_smoke_tests.sh  run_core_reproduction.sh

  data/
    endpoints/         protected source/sink sets (COVID-19, IPF)
    derived_networks/  STRING 0.70/0.75/0.85 edge lists, node metadata,
                       IPF subgraph, severity effect sizes
    annotations/       Reactome complement membership; axis-membership flags
    directionality/    curated KEGG hsa04610 oriented arcs
    benchmark_targets/ frozen strict-target list; CoViMAPP reported effects
    benchmark_methods/ the pre-specified 13-method panel (Bonferroni denominator)
    clinical/          synthetic prognostic demo + patient-table schema/how-to

  src/certcut/         reusable library (algorithm, enumeration, certificate,
                       nulls, sensitivity, directed cut, benchmarking,
                       prognostic, plotting)
  scripts/             01–13, one per manuscript experiment
  figures_static/      TikZ source for Fig. 1 (workflow) and Fig. 2 (certificate)
  results/
    reference_manuscript/  verified outputs that match the paper
    generated/{tables,figures,logs}/  everything scripts write at run time
  tests/               tiny hand-checkable graph tests
```

## The thirteen experiment scripts

| # | Script | Reproduces |
|---|--------|-----------|
| 01 | build_string_network | 989 nodes, 6,328 edges |
| 02 | run_primary_certcut | κ = 6, canonical cut, Menger certificate |
| 03 | enumerate_all_minimum_cuts | 12 cuts, essential core |
| 04 | run_network_robustness | κ = 9/6/3 at 0.70/0.75/0.85 |
| 05 | run_endpoint_sensitivity | leave-one-out + negative controls |
| 06 | run_directionality_analysis | curated κ = 6; full orientation κ = 2 |
| 07 | run_external_corrob_demichev | severity meta; CST3 I² = 88% |
| 08 | run_covimapp_corrob | independent proteomic corroboration |
| 09 | run_benchmark_methods | Table III: p_deg, p_axis, p_axis+path, 13-method panel |
| 10 | run_ipf_transfer | IPF κ = 13 (non-degenerate) |
| 11 | make_all_figures | Fig. 3, Fig. 4 |
| 12 | run_prognostic_bootstrap | bootstrap C-index CIs (needs patient data; synthetic demo) |
| 13 | run_complement_enrichment | 19.4×, hypergeometric p = 1.67e-5, permutation p |

## Documentation convention

Every Python file has: a top docstring (purpose, manuscript outputs, inputs,
outputs, notes); function docstrings; sparse inline comments; a Manifest block
mapping it to the paper; and `argparse --help`.

## What reproduces exactly vs. needs reviewer data

See **REPRODUCIBILITY_STATUS.md** for a per-claim table. In short: all
deterministic results (cuts, certificate, robustness, enrichment, severity meta,
IPF, and the benchmark cut p-values) reproduce exactly from the shipped files;
the prognostic C-index analysis needs the third-party Charité survival table; a
few network-construction rows that require raw multi-channel score combination
are documented as reference outputs.
