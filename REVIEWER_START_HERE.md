# Reviewer — start here

This is the reproducibility repository for the manuscript on protected-terminal
minimum vertex cuts for disease-axis control-point discovery. Three commands take
you from a clean checkout to the manuscript's deterministic results.

## 1. Install (Python 3.10)

```bash
pip install -r requirements.txt        # or: conda env create -f environment.yml
```

## 2. Prove the core procedure on tiny, hand-checkable graphs

```bash
python3 -m pytest tests/ -q            # 5 tests; or run the two test files directly
```

## 3. Reproduce the deterministic manuscript values (fast)

```bash
bash run_core_reproduction.sh
```
Each script prints an `OK:` line asserting the manuscript value. You should see:
989 nodes / 6,328 edges; κ = 6 and the canonical cut {APOD, C2, C3, C4A, CST3,
SERPING1}; twelve minimum cuts and the essential core {APOD, C3, CST3, SERPING1};
κ = 9/6/3 across STRING thresholds; directionality κ = 6 (curated) / 2 (full);
severity meta with CST3 I² = 88%; IPF κ = 13; complement enrichment 19.4×,
hypergeometric p = 1.67e-5.

## 4. (Optional) Permutation-based results and the full smoke test

```bash
bash run_smoke_tests.sh                                  # every script, reduced permutations (~2–3 min)
python3 scripts/09_run_benchmark_methods.py              # Table III at full B=20000 (~minutes)
python3 scripts/05_run_endpoint_sensitivity.py           # negative controls at full B=1000 (~minutes)
python3 scripts/compare_generated_to_reference.py        # diff your run vs. the verified reference set
```

## Where things are

- `README.md` — overview and repository map.
- `REPRODUCIBILITY.md` — exact command, expected result, and output file per figure/table, with runtimes.
- `REPRODUCIBILITY_STATUS.md` — per-claim table: exactly reproducible / needs reviewer-supplied data / documented reference.
- `MANIFEST.md` — each script/module/data file mapped to its manuscript output.
- `PROVENANCE.md` + `SHA256SUMS` — data origins and integrity (`sha256sum -c SHA256SUMS`).
- `results/reference_manuscript/` — verified outputs; `results/generated/` — your run's outputs.

## What needs data you must supply

Only the exploratory prognostic analysis (`scripts/12`) needs patient-level
survival data, which is third-party and not redistributed. It ships a clearly
labeled synthetic demo so the code path runs; see `data/clinical/` for the schema
and how to obtain the real cohort.
