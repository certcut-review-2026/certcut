# Patient-level survival table schema (prognostic analysis)

`scripts/12_run_prognostic_bootstrap.py --data <file.csv>` expects one row per
patient with these columns:

| column | type | meaning |
|--------|------|---------|
| APOD, C2, C3, C4A, CST3, SERPING1 | float | plasma abundance of each blocking-set protein (any consistent normalization; PC1 is computed on z-scores) |
| WHO_peak | int/float | peak WHO ordinal severity during admission |
| t_days | float | follow-up time in days (time to death or censoring) |
| died | 0/1 | event indicator (1 = death) |

Rows with missing values in these columns are dropped (complete-case). PC1 is
computed by SVD on the z-scored six-protein matrix and uses no outcome labels.
