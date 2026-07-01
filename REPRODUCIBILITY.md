# REPRODUCIBILITY — exact commands per manuscript output

All commands are run from the repository root. Outputs land in `results/`.
Each script prints an `OK:` line that asserts the manuscript value was reproduced.

## 0. Environment

```bash
pip install -r requirements.txt          # Python 3.10; or conda env create -f environment.yml
python3 -m pytest tests/ -q              # core procedure on tiny graphs
```

Pinned versions: networkx 3.4.2, numpy 2.2.6, pandas 2.3.3, scipy 1.15.3,
matplotlib 3.10.9.

## 1. Primary result — six-protein blocking set (Fig. 2, Results IV.A)

```bash
python3 scripts/02_run_primary_certcut.py
```
Reproduces κ(S,T) = 6, the canonical cut {APOD, C2, C3, C4A, CST3, SERPING1},
and the six-route Menger certificate.
→ `results/generated/tables/primary_cut.csv`, `results/generated/tables/menger_certificate_paths.csv`

## 2. All minimum cuts and the essential core (Results IV.A)

```bash
python3 scripts/03_enumerate_all_minimum_cuts.py
```
Reproduces exactly twelve minimum cuts and the essential core
{APOD, C3, CST3, SERPING1} (frequency 1.0).
→ `results/generated/tables/all_minimum_cuts.csv`, `results/generated/tables/membership_frequency.csv`

## 3. Network-construction robustness (Table II)

```bash
python3 scripts/04_run_network_robustness.py
```
→ `results/generated/tables/network_robustness.csv`  (κ = 9, 6, 3 at STRING 0.70, 0.75, 0.85)

The three STRING-threshold rows reproduce from the shipped edge lists. The
evidence-channel and database-union rows of manuscript Table II (STRING exp/db,
BioGRID) derive from a broader multi-database interactome whose raw identifier
mapping is not redistributed; they are provided as documented reference outputs in
`results/reference_manuscript/network_robustness_tableII_extended.csv`.

## 4. Endpoint sensitivity + negative controls (Results IV.E)

```bash
python3 scripts/05_run_endpoint_sensitivity.py                       # full negative-control B=1000
python3 scripts/05_run_endpoint_sensitivity.py --quick               # fast (--neg-B 5)
python3 scripts/05_run_endpoint_sensitivity.py --skip-negative-controls  # leave-one-out only (instant)
```
Deterministic leave-one-out recovery: SERPING1 13/13, APOD 13/13, C3 12/13,
CST3 11/13 (C2, C4A 0/13); degree-matched terminal controls reproduce the enrichment in 5.5% / 2.5% / 6.7% of draws (source / sink / both, default --neg-B 1000).

> **Note:** the full terminal negative controls (`--neg-B 1000`) are computationally
> slower (minutes) and are **not** part of `run_smoke_tests.sh`, which uses
> `--skip-negative-controls`. Run the full controls separately with the command
> above to reproduce the 5.5% / 2.5% / 6.7% reference rates.
→ `results/generated/tables/endpoint_sensitivity_runs.csv`,
  `results/generated/tables/endpoint_recovery_frequency.csv`,
  `results/generated/tables/negative_control.csv`

## 5. Directionality robustness (Results IV)

```bash
python3 scripts/06_run_directionality_analysis.py                    # undirected + recorded oriented
python3 scripts/06_run_directionality_analysis.py --kegg-arcs arcs.csv  # orient with curated arcs
```
→ `results/generated/tables/directionality.csv`

## 6. Held-out severity meta-analysis (Fig. 4, Results IV)

```bash
python3 scripts/07_run_external_corrob_demichev.py
```
Reproduces APOD −1.60, CST3 +1.11 (I² = 88%), SERPING1 +0.33, C4A −0.46, etc.
→ `results/generated/tables/severity_meta.csv`

## 7. Independent proteomic corroboration (Results IV)

```bash
python3 scripts/08_run_covimapp_corrob.py
```
→ `results/generated/tables/covimapp_corroboration.csv`

## 8. Matched-budget benchmark (Table III)

```bash
python3 scripts/09_run_benchmark_methods.py             # default B=20000
python3 scripts/09_run_benchmark_methods.py --quick     # fast smoke test (B=200)
```
The full table lists all 13 pre-specified methods (Bonferroni denominator);
non-implemented methods appear as documented zero-hit reference rows. At k = 6 the
vertex cut and the terminal-masked Bang edge cut each recover two strict targets
(C3, SERPING1); exact betweenness recovers one (SERPING1) but not significantly,
and only the cut and the Bang edge cut survive the matched nulls.
→ `results/generated/tables/benchmark_tableIII_full.csv` (13 rows) and
  `results/generated/tables/benchmark_tableIII_display.csv` (manuscript subset)

## 9. IPF transfer (Results IV)

```bash
python3 scripts/10_run_ipf_transfer.py
```
Reproduces the non-degenerate IPF axis with κ = 13.
→ `results/generated/tables/ipf_cut.csv`

## 9b. Exploratory prognostic signal — bootstrap C-index CIs (Results IV)

```bash
# real reproduction needs a patient-level survival table (not redistributed):
python3 scripts/12_run_prognostic_bootstrap.py --data /path/to/charite_patients.csv
# code-path smoke test on the shipped SYNTHETIC demo (numbers are not the paper's):
python3 scripts/12_run_prognostic_bootstrap.py
```
With the cohort data, reproduces WHO peak alone C = 0.61 [0.49, 0.71]; + PC1 = 0.70
[0.60, 0.80]; paired ΔC = +0.09 [0.00, 0.20]; P(ΔC > 0) = 0.98; PC1 hazard ratio
1.31 [1.00, 1.72]. Requires `lifelines`. Patient table schema: columns APOD, C2,
C3, C4A, CST3, SERPING1, WHO_peak, t_days, died.
→ `results/generated/tables/prognostic_bootstrap.csv`

## 10. Data-driven figures (Fig. 3, Fig. 4)

```bash
python3 scripts/11_make_all_figures.py
```
→ `results/generated/figures/fig3_degree_t_scatter.pdf`, `results/generated/figures/fig4_severity_forest.pdf`

## 11. Complement-cascade enrichment (Results IV.G, abstract)

```bash
python3 scripts/13_run_complement_enrichment.py          # default B=20000
python3 scripts/13_run_complement_enrichment.py --quick  # fast smoke test (B=2000)
```
Reproduces 19.4× fold enrichment and hypergeometric p = 1.67e-5 (both exact); the
degree-matched permutation reproduces the enrichment in fewer than 0.05% of draws
(p ≈ 5e-5, B=20,000, seed 20260523).
→ `results/generated/tables/complement_enrichment.csv`

## Outputs: reference vs. generated

Verified copies that match the paper live in `results/reference_manuscript/` and
are never overwritten; scripts write to `results/generated/`. After a run, compare
them with:

```bash
python3 scripts/compare_generated_to_reference.py
```

## Approximate runtimes (single modern CPU core)

| Script | Default | --quick |
|--------|---------|---------|
| 01–04, 06, 07, 08, 10, 11 | seconds each | — |
| 05 (endpoint sensitivity) | ~3–6 min (neg-B 1000) | seconds (`--skip-negative-controls`) / ~1 min (`--quick`) |
| 09 (benchmark, B=20000) | ~2–5 min | seconds (`--quick`) |
| 13 (enrichment, B=20000) | ~30–60 s | seconds (`--quick`) |
| 12 (prognostic) | needs `lifelines` + patient table | synthetic demo: seconds |

## Run everything

```bash
bash run_core_reproduction.sh   # deterministic values, fast
bash run_smoke_tests.sh         # every script at reduced permutations (~2–3 min)
```
