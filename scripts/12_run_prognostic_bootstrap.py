"""
Exploratory prognostic signal with bootstrap C-index confidence intervals.

Manuscript outputs:
    - Results IV (Exploratory prognostic signal)
    - WHO peak alone C = 0.61 [0.49, 0.71]; + signature PC1 = 0.70 [0.60, 0.80];
      paired Delta C = +0.09 [0.00, 0.20]; P(Delta C > 0) = 0.98;
      PC1 hazard ratio 1.31 [1.00, 1.72]
    - results/generated/tables/prognostic_bootstrap.csv
Inputs:
    - a PATIENT-LEVEL survival table (--data) with columns:
        APOD, C2, C3, C4A, CST3, SERPING1,  (the six blocking-set proteins)
        WHO_peak,                            (peak WHO severity)
        t_days, died                        (time-to-event and event indicator)
      The real Charite cohort is third-party and is NOT redistributed; obtain it
      from the original public source. A tiny SYNTHETIC demo file ships only to
      exercise the code path.
Outputs:
    - results/generated/tables/prognostic_bootstrap.csv
Notes:
    PC1 of the six proteins is computed by SVD on the z-scored complete-case
    matrix and uses NO outcome labels. Cox models (ridge penalizer 0.1) for WHO
    peak and WHO peak + PC1 are fit on the SAME complete-case set so the
    comparison is paired. This signal is exploratory and underpowered (19 deaths
    in the cohort): the lower confidence bounds touch the null.

Manifest
--------
    prognostic_bootstrap.csv -> Results IV (exploratory prognostic signal,
                                bootstrap C-index CIs, Cox HR)
"""
import argparse
import csv
import pandas as pd
from _common import DATA, RESULTS, ensure_dirs, GEN_TABLES
from certcut.prognostic import bootstrap_cindex_ci, CUT

DEMO = DATA / "clinical" / "example_prognostic_synthetic.csv"


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data", default=str(DEMO),
                    help="patient-level survival CSV (defaults to the SYNTHETIC demo)")
    ap.add_argument("--B", type=int, default=1000, help="bootstrap resamples")
    ap.add_argument("--seed", type=int, default=20260601)
    args = ap.parse_args()
    ensure_dirs()

    df = pd.read_csv(args.data)
    res = bootstrap_cindex_ci(df, cut=CUT, B=args.B, seed=args.seed)

    if str(args.data) == str(DEMO):
        print("** Running on the SYNTHETIC demo file: numbers below are NOT the "
              "manuscript values. **")
    print(f"n = {res['n']}, deaths = {res['deaths']}, B = {res['B']}, seed = {res['seed']}")
    print(f"WHO peak alone   C = {res['c_who']:.2f}  {res['c_who_ci']}")
    print(f"WHO peak + PC1   C = {res['c_who_pc1']:.2f}  {res['c_who_pc1_ci']}")
    print(f"Delta C (paired)   = {res['delta_c']:+.2f}  {res['delta_c_ci']}  "
          f"P(>0) = {res['p_delta_gt0']}")
    print(f"PC1 hazard ratio   = {res['pc1_hazard_ratio']:.2f}  {res['pc1_hr_ci']}")

    with open((GEN_TABLES / ("prognostic_bootstrap_synthetic_demo.csv" if str(args.data)==str(DEMO) else "prognostic_bootstrap.csv")), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["metric", "estimate", "ci_lo", "ci_hi"])
        w.writerow(["C_WHO", res["c_who"], *res["c_who_ci"]])
        w.writerow(["C_WHO_plus_PC1", res["c_who_pc1"], *res["c_who_pc1_ci"]])
        w.writerow(["delta_C", res["delta_c"], *res["delta_c_ci"]])
        w.writerow(["P_delta_gt_0", res["p_delta_gt0"], "", ""])
        w.writerow(["PC1_hazard_ratio", res["pc1_hazard_ratio"], *res["pc1_hr_ci"]])
        w.writerow(["n", res["n"], "", ""])
        w.writerow(["deaths", res["deaths"], "", ""])
    print("OK: wrote results/generated/tables/prognostic_bootstrap.csv")


if __name__ == "__main__":
    main()
