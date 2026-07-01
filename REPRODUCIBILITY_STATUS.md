# REPRODUCIBILITY STATUS

Every numerical claim falls into one of three categories:
**(E)** exactly reproducible from the shipped files; **(R)** reproducible with
third-party raw data the reviewer supplies; **(D)** documented reference output
because redistribution is not permitted.

| Claim / table / figure | Data included | Code included | Reproduction | Notes |
|---|---|---|---|---|
| Network (989 nodes, 6,328 edges) | yes | yes | **E** | `01`; rebuildable from raw STRING via `--string-csv` |
| Primary cut κ = 6 + canonical representative | yes | yes | **E** | `02`; deterministic |
| Menger certificate (6 disjoint routes) | yes | yes | **E** | `02`; verified by tests |
| All 12 minimum cuts + essential core | yes | yes | **E** | `03`; deterministic |
| Network robustness κ = 9/6/3 (thresholds) | yes | yes | **E** | `04`; 0.70/0.75/0.85 edge lists shipped |
| Network robustness — Table II exp/db + BioGRID rows | partial | yes | **D** | documented reference in `results/reference_manuscript/network_robustness_tableII_extended.csv`; raw multi-database edge construction / id-mapping not redistributed (see PROVENANCE) |
| Directionality: curated orientation κ = 6 | yes | yes | **E** | `06`; KEGG arcs shipped; cut unchanged |
| Directionality: full orientation κ = 2 | yes | yes | **E/D** | `06`; κ = 2 is exact; the specific pair depends on the heuristic orientation assigned to non-curated edges |
| Endpoint sensitivity (leave-one-out) | yes | yes | **E** | `05`; recovery fractions |
| Negative controls (degree-matched terminals) 5.5% / 2.5% / 6.7% | yes | yes | **E** | `05`; default `--neg-B 1000`, seed 20260601 (source / sink / both replacement) |
| Complement enrichment 19.4×, hypergeometric p = 1.67e-5 | yes | yes | **E** | `13`; exact |
| Complement degree-matched permutation p | yes | yes | **E** | `13`; reproduces p ≈ 5e-5 with B = 20,000, seed 20260523 (fewer than 0.05% of degree-matched draws) |
| Benchmark Table III — cut p_deg/p_axis/p_axis+path | yes | yes | **E** | `09`; reproduces 0.0007 / 0.0161 / 0.0004 |
| Benchmark — competing methods (CertCut 2, Bang 2, others 0) | yes | yes | **E** | `09`; exact method panel ported; Bang edge cut 0.0028 / 0.0474 / 0.0007. Exact betweenness recovers one strict target (SERPING1), not significant (p_deg 0.056) and not surviving Bonferroni |
| Severity meta (Fig. 4); CST3 I² = 88% | yes | yes | **E** | `07`; exact (APOD −1.60, CST3 +1.11, …) |
| Figure 3 (degree vs \|Welch t\|) | yes | yes | **E** | `11`; regenerated from node metadata |
| Figure 4 (severity forest) | yes | yes | **E** | `11`; regenerated from severity table |
| Figures 1 & 2 (workflow, Menger certificate) | yes (TikZ) | n/a | **E** | `figures_static/`; Fig. 2 routes also exported by `02` |
| CoViMAPP corroboration (SERPING1 +1.25, C2 +0.55) | yes | yes | **E** | `08`; reported summary statistics |
| IPF transfer κ = 13 (non-degenerate) | yes | yes | **E** | `10`; exact |
| Prognostic bootstrap C-index CIs (0.61→0.70, ΔC, HR) | no (patient-level) | yes | **R** | `12`; supply the Charité table via `--data`; synthetic demo ships to exercise the code |

**Legend.** E = exact from included files · R = reproducible with reviewer-supplied
third-party data · D = documented reference (redistribution not permitted).

Permutation-based values use fixed seeds; run the scripts with their default `--B`
to reproduce the published figures (reduce `--B` only for a fast smoke test).
