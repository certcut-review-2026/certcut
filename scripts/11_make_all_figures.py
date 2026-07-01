"""
Regenerate the data-driven manuscript figures.

Manuscript outputs:
    - Fig. 3: degree vs. |Welch t| scatter (structural control points are not
      hubs or biomarkers)
    - Fig. 4: severity forest plot (per-cohort + fixed-effect meta)
    - results/generated/figures/fig3_degree_t_scatter.pdf
    - results/generated/figures/fig4_severity_forest.pdf
Inputs:
    - data/derived_networks/string075_node_metadata.csv  (degree, |Welch t|)
    - data/derived_networks/severity_de_per_protein.csv
Outputs:
    - results/generated/figures/fig3_degree_t_scatter.pdf (+ .png)
    - results/generated/figures/fig4_severity_forest.pdf  (+ .png)
Notes:
    Fig. 1 (pipeline) and Fig. 2 (Menger certificate) in the manuscript are
    vector TikZ figures built in LaTeX; the certificate routes behind Fig. 2 are
    exported as a table by 02_run_primary_certcut.py.

Manifest
--------
    fig3_degree_t_scatter.pdf -> Fig. 3
    fig4_severity_forest.pdf  -> Fig. 4
"""
import argparse
from _common import NODE_METADATA, SEVERITY, RESULTS, ensure_dirs, GEN_FIGURES
from certcut.plotting import forest_plot, degree_t_scatter


def main():
    argparse.ArgumentParser(description=__doc__,
                            formatter_class=argparse.RawDescriptionHelpFormatter).parse_args()
    ensure_dirs()
    figs = GEN_FIGURES
    p3 = degree_t_scatter(NODE_METADATA, figs / "fig3_degree_t_scatter.pdf")
    p4 = forest_plot(SEVERITY, figs / "fig4_severity_forest.pdf")
    print("wrote", p3)
    print("wrote", p4)
    print("OK: regenerated Fig. 3 and Fig. 4.")


if __name__ == "__main__":
    main()
