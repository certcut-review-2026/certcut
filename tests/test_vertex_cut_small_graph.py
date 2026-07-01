"""
Tiny-graph unit tests for the protected-terminal vertex cut and enumeration.

These prove the core procedure on hand-checkable graphs, independent of the
biological data:

  * a 4-node diamond with two symmetric routes has minimum vertex cut size 2,
    exactly two minimum cuts ({a,b}, {c,d}), and uniform membership frequency 0.5
  * a single forced bottleneck has cut size 1 and that node in every cut

Run:  python3 -m pytest tests/   (or  python3 tests/test_vertex_cut_small_graph.py)
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from certcut.vertex_cut import min_vertex_cut
from certcut.cut_enumeration import enumerate_min_cuts, essential_core


# s -> {a,b} -> {c,d} -> t : two internally disjoint routes, cut size 2
DIAMOND = [("s", "a"), ("s", "b"), ("a", "c"), ("a", "d"),
           ("b", "c"), ("b", "d"), ("c", "t"), ("d", "t")]


def test_min_vertex_cut_size():
    res = min_vertex_cut(DIAMOND, {"s"}, {"t"})
    assert res["kappa"] == 2
    assert set(res["cut"]).issubset({"a", "b", "c", "d"})


def test_enumeration_counts_and_frequency():
    r = enumerate_min_cuts(DIAMOND, {"s"}, {"t"})
    assert r["flow_value"] == 2
    assert r["n_cuts"] == 2
    assert set(r["frequency"]) == {"a", "b", "c", "d"}
    assert all(abs(v - 0.5) < 1e-9 for v in r["frequency"].values())
    assert essential_core(r["frequency"]) == []   # nothing in every cut


def test_forced_bottleneck():
    # s -> x -> t with x the only intermediate -> unique cut {x}
    edges = [("s", "x"), ("x", "t")]
    r = enumerate_min_cuts(edges, {"s"}, {"t"})
    assert r["flow_value"] == 1
    assert r["n_cuts"] == 1
    assert essential_core(r["frequency"]) == ["x"]


if __name__ == "__main__":
    test_min_vertex_cut_size()
    test_enumeration_counts_and_frequency()
    test_forced_bottleneck()
    print("all small-graph tests passed")
