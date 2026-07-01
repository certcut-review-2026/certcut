"""
Exploratory prognostic analysis with bootstrap C-index confidence intervals.

Purpose
-------
Test whether the fixed, topology-derived blocking-set signature adds
mortality-associated information beyond WHO peak severity, with honest
uncertainty. The blocking set was defined WITHOUT outcome labels, so this is an
out-of-objective check.

Method
------
  * Summarize the six blocking-set proteins by their first principal component
    (PC1) computed by SVD on the z-scored complete-case matrix (no outcome
    labels enter PC1).
  * Fit Cox proportional-hazards models (lifelines, ridge penalizer 0.1) for
    WHO peak alone and WHO peak + PC1 on the SAME complete-case set, so the
    comparison is paired.
  * Bootstrap (resample patients with replacement) to get 95% CIs for each
    Harrell C-index, the paired Delta-C, P(Delta-C > 0), and the per-SD Cox
    hazard ratio for PC1.

Manuscript relation
-------------------
    Results IV (Exploratory prognostic signal)
    Reported: WHO alone C = 0.61 [0.49, 0.71]; +PC1 0.70 [0.60, 0.80];
              Delta C = +0.09 [0.00, 0.20]; P(Delta C > 0) = 0.98;
              PC1 hazard ratio 1.31 [1.00, 1.72]
    Honest caveat in the paper: the lower CI bounds touch the null (19 deaths,
    underpowered).

Data note
---------
This analysis requires PATIENT-LEVEL survival data and is therefore the one part
of the study that cannot be reproduced from the shipped derived data alone. The
Charite cohort is third-party and is NOT redistributed here; supply a
patient-level table with the documented schema (see scripts/12). A tiny
SYNTHETIC demo file is included only to exercise the code path.
"""
from __future__ import annotations
import numpy as np
import pandas as pd
from lifelines import CoxPHFitter
from lifelines.utils import concordance_index

CUT = ["APOD", "C2", "C3", "C4A", "CST3", "SERPING1"]


def pc1(matrix: np.ndarray) -> np.ndarray:
    """First principal component of a z-scored matrix, via SVD (no labels)."""
    z = (matrix - matrix.mean(0)) / matrix.std(0)
    _, _, Vt = np.linalg.svd(z, full_matrices=False)
    return z @ Vt[0]


def _cindex(df: pd.DataFrame, cols):
    """Harrell C-index of a penalized Cox model for ``cols`` (+ survival)."""
    cph = CoxPHFitter(penalizer=0.1)
    cph.fit(df[cols + ["t_days", "died"]], "t_days", "died")
    c = concordance_index(df["t_days"], -cph.predict_partial_hazard(df), df["died"])
    return c, cph


def bootstrap_cindex_ci(df: pd.DataFrame, cut=CUT, B: int = 1000, seed: int = 20260601):
    """Paired bootstrap C-index comparison: WHO peak vs WHO peak + signature PC1.

    Parameters
    ----------
    df : DataFrame with columns ``cut`` + ['WHO_peak', 't_days', 'died'].
    B  : bootstrap resamples.
    seed : RNG seed (reproducibility).

    Returns
    -------
    dict with point estimates, 95% bootstrap CIs for C0, C1, Delta-C,
    P(Delta-C > 0), and the PC1 hazard ratio with its model CI.
    """
    rng = np.random.default_rng(seed)
    d = df.dropna(subset=cut + ["WHO_peak", "t_days", "died"]).reset_index(drop=True)
    d = d.copy()
    d["PC1"] = pc1(d[cut].astype(float).values)
    n, deaths = len(d), int(d["died"].sum())

    c0, _ = _cindex(d, ["WHO_peak"])
    c1, cph1 = _cindex(d, ["WHO_peak", "PC1"])
    hr = float(np.exp(cph1.params_["PC1"]))
    hr_lo = float(np.exp(cph1.confidence_intervals_.loc["PC1"].iloc[0]))
    hr_hi = float(np.exp(cph1.confidence_intervals_.loc["PC1"].iloc[1]))

    b0, b1, bd = [], [], []
    for _ in range(B):
        s = d.iloc[rng.integers(0, n, n)].reset_index(drop=True)
        try:
            x0, _ = _cindex(s, ["WHO_peak"])
            x1, _ = _cindex(s, ["WHO_peak", "PC1"])
        except Exception:
            continue
        b0.append(x0); b1.append(x1); bd.append(x1 - x0)

    pct = lambda a: [round(float(v), 2) for v in np.percentile(a, [2.5, 97.5])]
    return {
        "n": n, "deaths": deaths, "B": B, "seed": seed,
        "c_who": round(float(c0), 2), "c_who_ci": pct(b0),
        "c_who_pc1": round(float(c1), 2), "c_who_pc1_ci": pct(b1),
        "delta_c": round(float(c1 - c0), 2), "delta_c_ci": pct(bd),
        "p_delta_gt0": round(float(np.mean(np.array(bd) > 0)), 3),
        "pc1_hazard_ratio": round(float(hr), 2),
        "pc1_hr_ci": [round(float(hr_lo), 2), round(float(hr_hi), 2)],
    }
