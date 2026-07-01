"""
Independent proteomic corroboration against CoViMAPP.

Manuscript outputs:
    - Results IV (Independent proteomic corroboration)
    - Blocking-set proteins checked against an independent case-control
      meta-analysis of soluble blood proteins (~1,039 patients)
    - results/generated/tables/covimapp_corroboration.csv
Inputs:
    - data/benchmark_targets/covimapp_reported_smd.csv
      (the standardized mean differences reported in the source publication for
       the blocking-set proteins; aggregate published summary statistics only)
    - OR a full CoViMAPP export via --covimapp-csv (protein, smd, p_value)
Outputs:
    - results/generated/tables/covimapp_corroboration.csv
Notes:
    This is a patient-versus-control contrast (not within-patient severity), so a
    protein can rise relative to controls yet fall with severity (complement
    consumption). It corroborates disease relevance in an independent proteomic
    contrast; the underlying dataset is third-party and is not redistributed
    here -- only the reported values for the blocking-set proteins are included.

Manifest
--------
    covimapp_corroboration.csv -> Results IV (independent proteomic corroboration)
"""
import argparse
import shutil
import pandas as pd
from _common import DATA, RESULTS, ensure_dirs, GEN_TABLES

DEFAULT = DATA / "benchmark_targets" / "covimapp_reported_smd.csv"
BLOCKING_SET = ["APOD", "C2", "C3", "C4A", "CST3", "SERPING1"]


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--covimapp-csv", default=str(DEFAULT),
                    help="CoViMAPP table (protein, smd, p_value); defaults to the "
                         "shipped reported values for the blocking-set proteins")
    args = ap.parse_args()
    ensure_dirs()

    df = pd.read_csv(args.covimapp_csv)
    sub = df[df.protein.isin(BLOCKING_SET)].copy()
    out = GEN_TABLES / "covimapp_corroboration.csv"
    sub.to_csv(out, index=False)
    print(sub.to_string(index=False))
    print(f"OK: wrote {out}")


if __name__ == "__main__":
    main()
