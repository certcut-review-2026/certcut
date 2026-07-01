"""
Figure helpers (matplotlib).

Purpose
-------
Regenerate the two data-driven figures from the shipped derived tables:

    forest_plot       -- Fig. 4 severity forest (per-cohort + fixed-effect meta)
    degree_t_scatter  -- Fig. 3 degree vs. |Welch t| (blocking set vs. hubs vs.
                         classifier), demonstrating the blocking set is ordinary
                         on both axes.

The manuscript's Fig. 1 (pipeline) and Fig. 2 (Menger certificate) are vector
TikZ figures built in LaTeX and are not reproduced here; the certificate paths
behind Fig. 2 are exported as a table by scripts/02_run_primary_certcut.py.

All colours use the Okabe-Ito colour-blind-safe palette.
"""
from __future__ import annotations
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon

OKABE = {"blue": "#0072B2", "orange": "#E69F00", "black": "#202124",
         "band": "#F3F5F8", "zero": "#5F6368", "vermillion": "#D55E00"}


def _fixed_effect_meta(g, se):
    w = 1.0 / np.asarray(se) ** 2
    gm = float(np.sum(w * g) / np.sum(w))
    sem = float(np.sqrt(1.0 / np.sum(w)))
    Q = float(np.sum(w * (np.asarray(g) - gm) ** 2))
    df = len(g) - 1
    I2 = max(0.0, (Q - df) / Q) * 100 if Q > 0 else 0.0
    return gm, gm - 1.96 * sem, gm + 1.96 * sem, I2


def forest_plot(severity_csv, out_pdf, proteins=("CST3", "SERPING1", "C2", "C3", "C4A", "APOD"),
                cohorts=("Charite", "Innsbruck")):
    """Severity forest plot: per-cohort estimates + fixed-effect meta per protein.

    Reads ``severity_de_per_protein.csv`` (columns: cohort, protein, status, g,
    se, ci_lo, ci_hi, n_sev, n_mild) and writes a vector PDF (+ PNG).
    """
    de = pd.read_csv(severity_csv)
    de = de[(de.cohort.isin(cohorts)) & (de.status == "ok")]
    col = {cohorts[0]: OKABE["blue"], cohorts[1]: OKABE["orange"]}
    rows, spans, y = [], [], 0.0
    for prot in proteins:
        sub = de[de.protein == prot]
        start = y
        gm, lo, hi, I2 = _fixed_effect_meta(sub.g.values, sub.se.values)
        lab = f"{prot}  meta" + (f"  (I^2={I2:.0f}%)" if I2 >= 50 else "")
        rows.append((lab, "meta", gm, lo, hi, OKABE["black"], True)); y += 1
        for c in cohorts:
            r = sub[sub.cohort == c]
            if len(r):
                r = r.iloc[0]
                rows.append((f"   {c} ({int(r.n_sev)}/{int(r.n_mild)})", "cohort",
                             float(r.g), float(r.ci_lo), float(r.ci_hi), col[c], False)); y += 1
        spans.append((start - 0.45, y - 0.55)); y += 0.55
    fig, ax = plt.subplots(figsize=(7.4, 4.6))
    for i, (a, b) in enumerate(spans):
        if i % 2 == 0:
            ax.axhspan(y - b, y - a, color=OKABE["band"], zorder=0)
    ax.axvline(0, color=OKABE["zero"], lw=1.0, zorder=1)
    ticks, labels = [], []
    for i, (lab, kind, g, lo, hi, c, bold) in enumerate(rows):
        yy = y - (i + 0.5); ticks.append(yy); labels.append(lab)
        if kind == "cohort":
            ax.plot([lo, hi], [yy, yy], color=c, lw=1.9, solid_capstyle="round", zorder=3)
            ax.plot([g], [yy], "o", color=c, ms=5.4, mec="white", mew=0.6, zorder=4)
        else:
            ax.plot([lo, hi], [yy, yy], color=c, lw=1.1, zorder=3)
            ax.add_patch(Polygon([[lo, yy], [g, yy + 0.26], [hi, yy], [g, yy - 0.26]],
                                 facecolor=c, edgecolor="white", lw=0.6, zorder=4))
        ax.text(2.25, yy, f"{g:+.2f} [{lo:+.2f}, {hi:+.2f}]", va="center", ha="left",
                fontsize=8.2, family="DejaVu Sans Mono", fontweight="bold" if bold else "normal")
    ax.set_yticks(ticks); ax.set_yticklabels(labels, fontsize=8.4)
    ax.set_ylim(min(ticks) - 0.7, y + 0.1); ax.set_xlim(-2.7, 3.5)
    ax.set_xticks([-2, -1, 0, 1, 2])
    ax.set_xlabel("Hedges g (severe vs mild disease)")
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.set_title("Severity effects for structural control-point proteins",
                 loc="left", fontweight="bold", fontsize=11)
    plt.tight_layout()
    Path(out_pdf).parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_pdf, bbox_inches="tight")
    fig.savefig(str(out_pdf).replace(".pdf", ".png"), dpi=200, bbox_inches="tight")
    plt.close(fig)
    return out_pdf


def degree_t_scatter(node_metadata_csv, out_pdf, n_hubs=6):
    """Degree (log) vs. |Welch t| scatter; highlights the blocking set, the
    top-degree hubs, and the differential-expression outlier (classifier).

    Demonstrates the central claim of Fig. 3: the blocking-set proteins are
    ordinary on both axes, so neither centrality nor differential expression
    would prioritize them.
    """
    md = pd.read_csv(node_metadata_csv).dropna(subset=["abs_welch_t"])
    cut = md[md.in_blocking_set == 1]
    hubs = md.sort_values("degree", ascending=False).head(n_hubs)
    classifier = md.sort_values("abs_welch_t", ascending=False).head(1)
    fig, ax = plt.subplots(figsize=(5.2, 4.0))
    ax.scatter(md.degree, md.abs_welch_t, s=5, c="#999999", alpha=0.4, linewidths=0,
               label="other measured proteins")
    ax.scatter(hubs.degree, hubs.abs_welch_t, s=42, c=OKABE["blue"], edgecolors="white",
               linewidths=0.5, label="centrality hubs", zorder=3)
    ax.scatter(classifier.degree, classifier.abs_welch_t, s=48, marker="s",
               c="#009E73", edgecolors="white", linewidths=0.5, label="classifier", zorder=3)
    ax.scatter(cut.degree, cut.abs_welch_t, s=70, marker="^", c=OKABE["vermillion"],
               edgecolors="white", linewidths=0.6, label="blocking set", zorder=4)
    for _, r in cut.iterrows():
        ax.annotate(r.protein, (r.degree, r.abs_welch_t), fontsize=7,
                    xytext=(4, 2), textcoords="offset points", color=OKABE["vermillion"])
    ax.set_xscale("log")
    ax.set_xlabel("node degree in STRING network (log scale)")
    ax.set_ylabel("case-control association  |Welch t|")
    ax.set_title("Structural control points are not hubs or biomarkers",
                 fontsize=10, fontweight="bold")
    ax.legend(fontsize=7, frameon=True, loc="upper right")
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    plt.tight_layout()
    Path(out_pdf).parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_pdf, bbox_inches="tight")
    fig.savefig(str(out_pdf).replace(".pdf", ".png"), dpi=200, bbox_inches="tight")
    plt.close(fig)
    return out_pdf
