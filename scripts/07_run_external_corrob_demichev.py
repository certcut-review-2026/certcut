"""
External corroboration: held-out plasma severity effects (Demichev cohorts).

Manuscript outputs:
    - Results IV (Coverage / external corroboration), Fig. 4
    - Fixed-effect meta per blocking-set protein; CST3 heterogeneous (I^2 = 88%)
    - results/generated/tables/severity_meta.csv
Inputs:
    - data/derived_networks/severity_de_per_protein.csv
      (per-cohort Hedges g and SE for each blocking-set protein; derived from the
       two public Demichev plasma cohorts, WHO >= 6 vs < 6 -- no patient-level data)
Outputs:
    - results/generated/tables/severity_meta.csv
Notes:
    These associations are external disease-relevance checks, not part of the cut
    objective and not definitive validation of mechanism. CST3's fixed-effect
    summary is reported for display consistency but interpreted as heterogeneous
    and cohort-specific.

Manifest
--------
    severity_meta.csv -> Fig. 4 / Results IV (per-protein meta effect, I^2)
"""
import argparse
import csv
import numpy as np
import pandas as pd
from _common import SEVERITY, RESULTS, ensure_dirs, GEN_TABLES


def fixed_effect_meta(g, se):
    w = 1.0 / np.asarray(se, float) ** 2
    gm = float(np.sum(w * g) / np.sum(w))
    sem = float(np.sqrt(1.0 / np.sum(w)))
    Q = float(np.sum(w * (np.asarray(g, float) - gm) ** 2))
    df = len(g) - 1
    I2 = max(0.0, (Q - df) / Q) * 100 if Q > 0 else 0.0
    return gm, gm - 1.96 * sem, gm + 1.96 * sem, I2


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--severity", default=str(SEVERITY))
    ap.add_argument("--cohorts", nargs="+", default=["Charite", "Innsbruck"])
    args = ap.parse_args()
    ensure_dirs()

    de = pd.read_csv(args.severity)
    de = de[(de.cohort.isin(args.cohorts)) & (de.status == "ok")]
    proteins = ["CST3", "SERPING1", "C2", "C3", "C4A", "APOD"]
    out = []
    for p in proteins:
        sub = de[de.protein == p]
        gm, lo, hi, I2 = fixed_effect_meta(sub.g.values, sub.se.values)
        out.append({"protein": p, "g_meta": round(gm, 2), "ci_lo": round(lo, 2),
                    "ci_hi": round(hi, 2), "I2_percent": round(I2),
                    "heterogeneous": I2 >= 50})
        print(f"{p:9s} g={gm:+.2f} [{lo:+.2f},{hi:+.2f}] I2={I2:.0f}%")

    with open(GEN_TABLES / "severity_meta.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["protein", "g_meta", "ci_lo", "ci_hi",
                                          "I2_percent", "heterogeneous"])
        w.writeheader()
        w.writerows(out)
    print(f"OK: wrote {GEN_TABLES / 'severity_meta.csv'}")


if __name__ == "__main__":
    main()
