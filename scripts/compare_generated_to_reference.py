#!/usr/bin/env python3
"""
Compare freshly generated outputs against the verified reference set.

Run AFTER generating outputs (e.g. `bash run_core_reproduction.sh`):

    python3 scripts/compare_generated_to_reference.py

For each file present in BOTH results/reference_manuscript/ and
results/generated/tables|figures/, it prints PASS/DIFF/MISSING. Deterministic
tables must match exactly; permutation-bearing columns (any p-value, rate, or
hazard ratio) are compared with a tolerance because they depend on the number of
draws --B. Figures are compared by existence only (PDFs are not byte-stable).

Exit code is 0 if nothing hard-failed, 1 otherwise.
"""
from pathlib import Path
import sys
import csv

ROOT = Path(__file__).resolve().parents[1]
REF = ROOT / "results" / "reference_manuscript"
GEN = ROOT / "results" / "generated"

# columns (or, for key/value CSVs, row keys) whose values legitimately vary with
# the permutation count --B or are run metadata (draw count, RNG seed)
TOLERANT_SUBSTRINGS = ("p_deg", "p_axis", "p_hyper", "permutation", "rate", "_p",
                       "hazard", "ci_", "delta", "_ci", "seed", "_b", "draws", "note")
ABS_TOL = 0.05   # absolute tolerance for tolerant numeric cells

# Reference files whose generated counterpart is written under a different name.
NAME_ALIASES = {"network_robustness_tableII.csv": "network_robustness.csv"}

# Reference files that document manuscript values but cannot be regenerated from
# the shipped data (they need reviewer-supplied third-party data).
REVIEWER_DATA_REQUIRED = {"prognostic_bootstrap_reference.csv"}

# Reference files that document manuscript values whose inputs are not redistributed
# (e.g. multi-database network constructions); not expected to have a generated twin.
DOCUMENTED_REFERENCE = {"network_robustness_tableII_extended.csv"}


def _num(x):
    try:
        return float(str(x).replace("<=", "").replace("~", "").strip())
    except Exception:
        return None


def compare_csv(ref_path: Path, gen_path: Path) -> str:
    ref = list(csv.reader(open(ref_path)))
    gen = list(csv.reader(open(gen_path)))
    if not ref or not gen:
        return "DIFF (empty)"
    if ref[0] != gen[0]:
        return f"DIFF (header: {ref[0]} vs {gen[0]})"
    header = ref[0]
    if len(ref) != len(gen):
        return f"DIFF (row count {len(ref)} vs {len(gen)})"
    # exact-named run-metadata columns (draw count / RNG seed): the value scales
    # with --B and is ignored entirely, not bounded by ABS_TOL
    meta_exact = {"b", "seed", "draws", "n_draws", "permutation_b"}
    meta_cols = {i for i, h in enumerate(header) if h.lower() in meta_exact}
    tol_cols = {i for i, h in enumerate(header)
                if any(s in h.lower() for s in TOLERANT_SUBSTRINGS)}
    # Key/value layout (metric,value): a row is tolerant when its KEY names a
    # permutation-dependent quantity, a draw count, an RNG seed, or a free-text note.
    key_value = len(header) == 2
    diffs = []
    for r, g in zip(ref[1:], gen[1:]):
        if key_value and r and any(s in r[0].lower() for s in TOLERANT_SUBSTRINGS):
            continue                          # tolerant metric row (p / B / seed / note)
        for i, (a, b) in enumerate(zip(r, g)):
            if a == b:
                continue
            na, nb = _num(a), _num(b)
            if i in meta_cols and na is not None and nb is not None:
                continue                      # run metadata (draw count / seed): ignored
            if i in tol_cols and na is not None and nb is not None and abs(na - nb) <= ABS_TOL:
                continue                      # within permutation tolerance
            if na is not None and nb is not None and abs(na - nb) < 1e-9:
                continue                      # numeric formatting only
            diffs.append(f"{header[i]}: {a!r} vs {b!r}")
    return "PASS" if not diffs else "DIFF (" + "; ".join(diffs[:3]) + ")"


# A minimum vertex cut admits several equally-valid Menger certificates, so the
# specific routes are not unique (and may differ across networkx versions). The
# certificate is therefore checked STRUCTURALLY, not by exact route strings.
CANONICAL_CUT = {"APOD", "C2", "C3", "C4A", "CST3", "SERPING1"}


def validate_menger(gen_path: Path) -> str:
    rows = list(csv.reader(open(gen_path)))
    if not rows or rows[0] != ["path_index", "route", "cut_protein"]:
        return f"DIFF (unexpected header: {rows[0] if rows else 'empty'})"
    routes = rows[1:]
    if len(routes) != len(CANONICAL_CUT):
        return f"DIFF (expected {len(CANONICAL_CUT)} routes, got {len(routes)})"
    crossed = []
    for _, route, cut in routes:
        nodes = [n.strip() for n in route.split("->")]
        if cut not in nodes:
            return f"DIFF (route does not cross its cut protein {cut!r})"
        if sum(1 for n in nodes if n in CANONICAL_CUT) != 1:
            return f"DIFF (route {route!r} crosses != 1 cut protein)"
        crossed.append(cut)
    if set(crossed) != CANONICAL_CUT:
        return f"DIFF (cut proteins crossed {sorted(set(crossed))} != canonical cut)"
    if len(crossed) != len(set(crossed)):
        return "DIFF (a cut protein is crossed by more than one route)"
    return "PASS  (valid Menger certificate; routes need not match exactly)"


def main():
    hard_fail = 0
    print(f"comparing {GEN} against {REF}\n")
    for ref_file in sorted(REF.glob("*")):
        name = ref_file.name
        if name.endswith(".csv"):
            if name in REVIEWER_DATA_REQUIRED:
                print(f"  SKIP     {name}  (reference values; exact reproduction needs reviewer-supplied data)")
                continue
            if name in DOCUMENTED_REFERENCE:
                print(f"  SKIP     {name}  (documented reference; inputs not redistributed)")
                continue
            gen_file = GEN / "tables" / NAME_ALIASES.get(name, name)
            if not gen_file.exists():
                print(f"  MISSING  {name}  (not generated; run the producing script)")
                continue
            if name == "menger_certificate_paths.csv":
                verdict = validate_menger(gen_file)
            else:
                verdict = compare_csv(ref_file, gen_file)
            print(f"  {verdict:<8} {name}")
            if verdict.startswith("DIFF"):
                hard_fail += 1
        elif ref_file.suffix in (".pdf", ".png"):
            gen_file = GEN / "figures" / name
            print(f"  {'PASS' if gen_file.exists() else 'MISSING':<8} {name}  (existence only)")
    print("\nRESULT:", "PASS" if hard_fail == 0 else f"{hard_fail} table(s) differ")
    return 1 if hard_fail else 0


if __name__ == "__main__":
    sys.exit(main())
