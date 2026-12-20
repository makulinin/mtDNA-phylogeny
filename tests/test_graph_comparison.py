from utils.graph_comparison import compare_graphs, compare_states
from utils.graph_reconstruction import Site, SparseState, audit_reference
from test_graph_reconstruction import graph


def test_comparison_respects_ambiguity_and_missing_insertions():
    y = SparseState({1: Site("resolved", frozenset("G")), 3: Site("unsupported")}, insertion_absence_known=False)
    m = SparseState({1: Site("ambiguous", frozenset("AG")), 2: Site("resolved", frozenset("G")),
                     (2, 1): Site("resolved", frozenset("C"))})
    result = compare_states(y, m, "AAA", details=True)
    assert result["sequence_status"] == "different"
    assert result["n_compatible"] == 1
    assert result["n_differences"] == 1
    assert result["n_unknown"] == 2
    assert next(row for row in result["positions"] if row["coordinate"] == (2, 1))["status"] == "unavailable"


def test_mapping_keeps_names_and_strict_ancestors():
    y = graph("YFull", "L", [], ("L", "H2a2a1", []), ("L", "X1'3", ["A1G"]),
              ("X1'3", "X3", []), ("X1'3", "X3*", None))
    m = graph("mitoLEAF", "mt-MRCA", [], ("mt-MRCA", "X1'3", ["1G"]), ("mt-MRCA", "x3", ["1G"]))
    ya, ma = audit_reference(y, "AA"), audit_reference(m, "AA")
    rows = {row["name_key"]: row for row in compare_graphs(y, m, ya.states, ma.states, "AA")}
    assert "x3*" not in rows
    assert rows["x1'3"]["sequence_status"] == "equal"
    assert rows["x3"]["match_basis"] == "normalized"
    assert rows["x3"]["YFull_shared_ancestor"] == "X1'3"
    assert rows["x3"]["topology_status"] == "different"
