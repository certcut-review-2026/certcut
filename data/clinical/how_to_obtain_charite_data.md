# Obtaining the patient-level survival data

The prognostic analysis uses the Charité COVID-19 plasma-proteomics cohort with
survival follow-up (Demichev et al.). This is third-party, patient-level data and
is **not redistributed** in this repository.

To reproduce the manuscript's prognostic numbers:
1. Obtain the Charité cohort proteomics + clinical outcome tables from the
   original public source (see the manuscript's data-availability citations).
2. Assemble a CSV matching `charite_patient_table_schema.md` (the six blocking-set
   proteins, WHO_peak, t_days, died).
3. Run: `python3 scripts/12_run_prognostic_bootstrap.py --data your_table.csv`

Without it, the script runs on the shipped SYNTHETIC demo file and prints a clear
warning that the output is not the manuscript's values.
