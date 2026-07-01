# results/

This folder is split so a reviewer's quick run can never overwrite the verified
numbers:

```
results/reference_manuscript/      curated outputs that match the paper (verified)
results/generated/tables/          CSV tables written by scripts at run time
results/generated/figures/         regenerated Fig. 3 and Fig. 4 (PDF + PNG)
results/generated/logs/            run summaries
```

Scripts write **only** to `results/generated/`. The files in
`results/reference_manuscript/` are the reference values to compare against and
are never modified by the scripts.

Deterministic results (the cut, the twelve minimum cuts, the essential core, the
Menger certificate, the threshold robustness κ = 9/6/3, IPF κ = 13, the severity
meta-effects, the complement fold/hypergeometric enrichment, and the benchmark
recovery pattern) reproduce **exactly** on any machine.

Permutation-based values (`negative_control.csv`, the permutation p in
`complement_enrichment.csv`, and the `p_*` columns in `benchmark_tableIII_*.csv`)
use fixed seeds. Run the corresponding scripts with their default `--B` to
reproduce the published p-values; the `--quick` flag uses reduced permutations for
a fast smoke test.

To compare a fresh run against the reference set:

```bash
python3 scripts/compare_generated_to_reference.py
```
