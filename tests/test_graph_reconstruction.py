import networkx as nx

from utils.graph import PhylogeneticGraph
from utils.graph_reconstruction import audit_reference, reconstruct_root


def graph(source, root, events, *edges):
    tree = nx.DiGraph(root=root, root_mutations=events, reference_source=source)
    tree.add_node(root)
    for parent, child, mutations in edges:
        tree.add_edge(parent, child, mutations=mutations, verified=False)
        tree.nodes[child]["is_star"] = source == "YFull" and child.endswith("*")
    return PhylogeneticGraph(tree)


def test_yfull_anchor_roundtrip_and_return():
    tree = graph("YFull", "L", ["!G1A"], ("L", "a", ["G1T!"]),
                 ("a", "H2a2a1", ["T1A", "A2C", "C2A"]))
    result = reconstruct_root(tree, "AA")
    assert result.report["roundtrip"] is True
    assert result.report["path_events"] == 4
    assert result.state.at(1, "AA").alleles == {"G"}
    assert result.state.at(2, "AA").alleles == {"A"}
    assert result.report["n_snv_differences"] == 1


def test_mitoleaf_partial_and_sibling_isolation():
    tree = graph("mitoLEAF", "mt-MRCA", ["1G", "2M", "3.1c"],
                 ("mt-MRCA", "bad", ["A1", "3-", "-5.1"]),
                 ("bad", "recovered", ["2T"]),
                 ("mt-MRCA", "sibling", []),
                 ("mt-MRCA", "missing", None))
    audit = audit_reference(tree, "AACAA")
    assert audit.states["mt-MRCA"].at((3, 1), "AACAA").alleles == {"C"}
    assert audit.states["sibling"].at(2, "AACAA").alleles == {"A", "C"}
    assert audit.states["sibling"].at(1, "AACAA").alleles == {"G"}
    assert audit.states["recovered"].at(2, "AACAA").alleles == {"T"}
    assert audit.states["recovered"].at(1, "AACAA").status == "unknown"
    assert audit.states["missing"].at(1, "AACAA").status == "unknown"
    event = next(row for row in audit.back if row["back_mutation"] == "G1A")
    assert event["return_to_rcrs"] and not event["return_to_mrca"]


def test_order_conflicts_and_recurrences():
    tree = graph("YFull", "L", [], ("L", "H2a2a1", []),
                 ("L", "a", ["A1G", "G1T", "T1A", "A1G", "G1A", "C2T", "A3T"]),
                 ("a", "descendant", ["A1G"]),
                 ("L", "b", ["A1G"]))
    audit = audit_reference(tree, "AAA")
    assert audit.states["a"].at(2, "AAA").status == "conflict"
    assert audit.states["a"].at(3, "AAA").alleles == {"T"}
    first, second = [row for row in audit.back if row["back_target"] == "a" and row["back_mutation"].endswith("A")]
    assert first["return_to_ancestor"] and not first["exact_inverse"]
    assert second["exact_inverse"]
    repeated = next(row for row in audit.recurrent if row["mutation"] == "A1G")
    assert repeated["n_same_edge_repeats"] == 1
    assert repeated["repeated_on_path"] and repeated["independent_branches"]


def test_noninvertible_anchor_preserves_other_positions():
    tree = graph("YFull", "L", [], ("L", "H2a2a1", ["C1A", "A2AT"]))
    root = reconstruct_root(tree, "AA")
    assert root.report["roundtrip"] is None
    assert root.state.at(1, "AA").alleles == {"C"}
    assert root.state.at(2, "AA").status == "unsupported"


def test_located_unsupported_variant_and_wrong_return():
    tree = graph("mitoLEAF", "mt-MRCA", ["1G"], ("mt-MRCA", "next", ["C1", "2g", "3-"]))
    audit = audit_reference(tree, "AAA")
    assert audit.states["next"].at(1, "AAA").status == "conflict"
    assert audit.states["next"].at(2, "AAA").status == "unsupported"
    assert audit.states["next"].at(3, "AAA").alleles == {"-"}
