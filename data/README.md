# Data dictionary

All files are **derived** aggregate data. No patient-level records are included.
Human-derived quantities are computed from previously published, publicly
available cohorts and are reproduced here only in summary form.

## endpoints/

### `covid_sources_sinks.csv`  (Table I)
Protected-terminal endpoints for the COVID-19 complement→coagulation axis.

| column | meaning |
|--------|---------|
| `protein` | gene symbol |
| `role` | `source` (complement/proteolytic initiator) or `sink` (coagulation/acute-phase effector) |
| `description` | short biological role |

Sources: C1QA, C1QB, C1QC, C1R, C1S, MASP2, CTSL.
Sinks: F2, FGA, FGB, FGG, VWF, SAA1.

### `ipf_sources_sinks.csv`
Protected endpoints for the idiopathic pulmonary fibrosis TGF-β→ECM axis.
Sources: TGFB1, TGFB2, TGFB3. Sinks: LOX, LOXL1, LOXL2, PLOD2, P4HA1, P4HA2, SERPINH1.

## derived_networks/

### `string075_giant_component_edges.csv`
The analysis network: STRING v12.0 high-confidence functional-association giant
component (combined score ≥ 0.75). 989 nodes, 6,328 undirected edges.

| column | meaning |
|--------|---------|
| `protein_a`, `protein_b` | edge endpoints (gene symbols) |
| `combined_score` | STRING combined score (0–1) |

*Rebuild from primary data:* `scripts/01_build_string_network.py --string-csv <raw STRING export>`.
A raw export has columns `preferredName_A`, `preferredName_B`, `score`; STRING is
publicly queryable at the combined-score threshold used here.

### `string075_node_metadata.csv`
Per-protein attributes for the 989 nodes.

| column | meaning |
|--------|---------|
| `protein` | gene symbol |
| `degree` | node degree in the giant component |
| `abs_welch_t` | \|Welch t\| between COVID-19 cases and non-COVID controls (original public cohort: 102 cases, 23 controls), protein layer preferred else transcript |
| `de_source` | `protein` or `transcript` (which layer supplied `abs_welch_t`) |
| `role` | `source`, `sink`, or `intermediate` |
| `in_blocking_set` | 1 if in the six-protein cut |
| `in_essential_core` | 1 if in the frequency-1.0 core |

### `ipf_string075_edges.csv`
STRING ≥ 0.75 functional subgraph for the IPF TGF-β→ECM neighborhood (the exact
induced subgraph returned by that query), used by the IPF transfer experiment.

### `severity_de_per_protein.csv`
Per-cohort held-out plasma severity effects (WHO ≥ 6 vs < 6) for the blocking-set
proteins, from the two independent Demichev cohorts.

| column | meaning |
|--------|---------|
| `cohort` | `Charite` or `Innsbruck` (others present but unused) |
| `protein` | gene symbol |
| `status` | only rows marked `ok` are used |
| `g`, `se`, `ci_lo`, `ci_hi` | Hedges g effect size, SE, 95% CI |
| `n_sev`, `n_mild` | group sizes |
| `t`, `p` | Welch statistic / p-value (reference) |

## benchmark_targets/

### `frozen_target_list.csv`
Strict clinical-target ground truth (host-directed targets of COVID-19
therapeutics in published reviews/trials), **frozen before scoring**.

| column | meaning |
|--------|---------|
| `protein` | gene symbol |
| `tier` | `strict` |
| `drug_or_mechanism` | the approved/clinically-tested agent |

### `covimapp_reported_smd.csv`
Standardized mean differences reported by an independent case-control proteomic
meta-analysis (CoViMAPP) for the blocking-set proteins. Aggregate published
statistics only; the third-party dataset is not redistributed here.

## clinical/

### `example_prognostic_synthetic.csv`  (SYNTHETIC — not real patients)
A small simulated table used only to exercise the prognostic bootstrap code path
(`scripts/12`). Columns: the six blocking-set proteins (APOD, C2, C3, C4A, CST3,
SERPING1), `WHO_peak`, `t_days`, `died`. The real Charite cohort is patient-level
third-party data and is **not** redistributed; supply it via `--data` to
reproduce the manuscript's prognostic numbers. Outputs from this synthetic file
are **not** the paper's values.
