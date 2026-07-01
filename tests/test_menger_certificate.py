"""
Tiny-graph tests for the Menger certificate (vertex-disjoint routes).

Confirms that the number of internally vertex-disjoint source-to-sink routes
equals the minimum vertex-cut size, and that each route crosses exactly one cut
protein -- the certificate property the manuscript draws as Fig. 2.

Run:  python3 -m pytest tests/   (or  python3 tests/test_menger_certificate.py)
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from certcut.vertex_cut import min_vertex_cut
from certcut.menger_certificate import menger_paths, verify_certificate

DIAMOND = [("s", "a"), ("s", "b"), ("a", "c"), ("a", "d"),
           ("b", "c"), ("b", "d"), ("c", "t"), ("d", "t")]


def test_certificate_matches_cut_size():
    res = min_vertex_cut(DIAMOND, {"s"}, {"t"})
    paths = menger_paths(DIAMOND, {"s"}, {"t"})
    assert len(paths) == res["kappa"] == 2


def test_certificate_validity():
    res = min_vertex_cut(DIAMOND, {"s"}, {"t"})
    paths = menger_paths(DIAMOND, {"s"}, {"t"})
    chk = verify_certificate(paths, res["cut"], {"s"}, {"t"})
    assert chk["internally_disjoint"]
    assert chk["each_crosses_one_cut"]
    assert chk["n_paths"] == 2


if __name__ == "__main__":
    test_certificate_matches_cut_size()
    test_certificate_validity()
    print("all Menger-certificate tests passed")
