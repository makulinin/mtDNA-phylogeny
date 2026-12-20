"""Модульные тесты graph.py на искусственных данных (python -m unittest -v)."""
import json
import tempfile
import unittest
from pathlib import Path

import networkx as nx
from Bio.Seq import Seq
from utils.graph import PhylogeneticGraph


class TestPhylogeneticGraph(unittest.TestCase):
    def setUp(self) -> None:
        G = nx.DiGraph(root="R", root_mutations=["A1G"])
        for node in ("R", "H", "J"):
            G.add_node(node, HG=None, profiles=[], is_superhaplo=False, is_phylo_superhaplo=False)
        G.add_edge("R", "H", mutations=["G1A", "C2T"], verified=False, branch_length=0.1)
        G.add_edge("R", "J", mutations=[], verified=False, branch_length=0.2)
        self.graph = PhylogeneticGraph(G, reference_sequence=Seq("ACGT"))

    def test_root(self) -> None:
        self.assertEqual(self.graph.root_sequence, Seq("GCGT"))
        self.assertEqual(self.graph.reconstruct_root_sequence(), Seq("GCGT"))

    def test_reconstruct_and_signature(self) -> None:
        self.assertEqual(self.graph.reconstruct_sequence("H"), Seq("ATGT"))
        self.assertEqual(self.graph.get_node_mutation_history("H"), ["G1A", "C2T"])
        self.assertEqual(self.graph.get_node_signature("H"), ["C2T"])
        self.assertEqual(self.graph.get_ancestral_state("H", 1), "A")
        self.assertEqual(self.graph.get_ancestral_state("H", 2), "T")

    def test_reference(self) -> None:
        self.graph.add_reference_node("H")
        self.assertTrue(self.graph.validate()["valid"])
        self.assertEqual(self.graph.reconstruct_sequence("rCRS"), Seq("ACGT"))
        self.assertEqual(self.graph.get_edge_mutations("H", "rCRS"), ["T2C"])
        self.assertEqual(self.graph.get_node_signature("rCRS"), [])

    def test_distances(self) -> None:
        self.assertEqual(self.graph.get_distance("H", "J"), 2)
        self.assertAlmostEqual(self.graph.get_distance("H", "J", "branch_length"), 0.3)
        self.assertEqual(self.graph.get_mutation_distance("H", "J"), 2)
        self.assertEqual(self.graph.get_distance("H", "J", "mutation_count"), 2)
        self.assertEqual(self.graph.get_sequence_distance("R", "H"), 2)
        self.graph.add_reference_node("H")
        self.assertEqual(self.graph.get_mutation_distance("R", "rCRS"), 3)
        self.assertEqual(self.graph.get_sequence_distance("R", "rCRS"), 1)

    def test_copy_and_subtree(self) -> None:
        self.graph.add_reference_node("H")
        cp = self.graph.copy()
        cp.remove_node("J")
        self.assertIn("J", self.graph.G)
        sub = self.graph.get_subtree("H")
        self.assertEqual(sub.root_sequence, Seq("ATGT"))
        self.assertEqual(sub.root_signature, ["C2T"])
        self.assertEqual(sub.reconstruct_sequence("rCRS"), Seq("ACGT"))
        self.assertTrue(sub.validate()["valid"])

    def test_unknown_vs_empty(self) -> None:
        self.assertEqual(self.graph.reconstruct_sequence("J"), Seq("GCGT"))
        self.graph.set_edge_mutations("R", "J", None)
        self.assertTrue(self.graph.validate()["valid"])
        with self.assertRaises(ValueError):
            self.graph.reconstruct_sequence("J")
        with self.assertRaises(ValueError):
            self.graph.get_mutation_distance("H", "J")

    def test_get_edge_mutations_copy(self) -> None:
        mutations = self.graph.get_edge_mutations("R", "H")
        mutations.clear()
        self.assertEqual(len(self.graph.get_edge_mutations("R", "H")), 2)

    def test_find_mutation_position(self) -> None:
        self.graph.set_edge_mutations("R", "J", None)
        self.graph.set_edge_mutations("R", "H", ["G1A", "A1G"])
        self.assertEqual([(u, v) for u, v, _ in self.graph.find_mutation_position(1)], [("R", "H")])

    def test_topology_diagnostics(self) -> None:
        cases = [
            ([("H", "R")], "cycles"),
            ([("J", "H")], "multiple_parents"),
            ([("H", "J"), ("J", "H")], "unreachable_nodes"),
        ]
        for additions, field in cases:
            with self.subTest(field=field):
                graph = self.graph.copy()
                if field == "unreachable_nodes":
                    graph.G.remove_edges_from([("R", "H"), ("R", "J")])
                graph.G.add_edges_from(additions)
                self.assertTrue(graph.validate(check_attributes=False)[field])
        self.graph.G.add_node("isolated")
        report = self.graph.validate(check_attributes=False)
        self.assertFalse(report["is_connected"])
        self.assertEqual(len(report["roots"]), 2)

    def test_remove_root_and_leaf_status(self) -> None:
        with self.assertRaises(ValueError):
            self.graph.remove_node("R")
        self.graph.add_reference_node("H")
        self.graph.remove_node("rCRS")
        self.assertTrue(self.graph.nodes["H"]["is_leaf"])

    def test_add_edge(self) -> None:
        self.graph.add_node("K")
        self.graph.add_edge("H", "K", [])
        self.assertTrue(self.graph.validate()["valid"])
        with self.assertRaises(ValueError):
            self.graph.add_edge("K", "R", [])
        with self.assertRaises(ValueError):
            self.graph.add_edge("J", "K", [])
        with self.assertRaises(nx.NodeNotFound):
            self.graph.add_edge("K", "missing", [])

    def test_invalid_mutations(self) -> None:
        for mutation in ("A1T", "G5C", "309.1C", "N1A"):
            with self.subTest(mutation=mutation), self.assertRaises(ValueError):
                self.graph.apply_mutations(Seq("GCGT"), [mutation])
        with self.assertRaises(ValueError):
            self.graph.get_sequence_mutations(Seq("NC"), Seq("AC"))
        self.assertEqual(self.graph.get_sequence_mutations(Seq("NC"), Seq("NT")), ["C2T"])

    def test_inconsistent_root(self) -> None:
        with self.assertRaises(ValueError):
            PhylogeneticGraph(self.graph.G, reference_sequence=Seq("ACGT"), root_sequence=Seq("ACGT"))

    def test_import_mitoleaf(self) -> None:
        data = {"name": "R", "HG": "A1G", "children": [{"name": "H", "HG": "G1A C2T"}]}
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "tree.json"
            path.write_text(json.dumps(data))
            unconfirmed = PhylogeneticGraph.from_mitoleaf(path, reference_sequence=Seq("ACGT"))
            self.assertIsNone(unconfirmed.root_sequence)
            with self.assertRaises(ValueError):
                unconfirmed.reconstruct_root_sequence()
            graph = PhylogeneticGraph.from_mitoleaf(path, reference_sequence=Seq("ACGT"), reference_parent="H",
                                                    root_signature_is_reference_relative=True, mutations_are_branch_events=True)
            self.assertEqual(graph.reconstruct_sequence("rCRS"), Seq("ACGT"))
            self.assertTrue(graph.validate()["valid"])

    def test_import_yfull(self) -> None:
        data = {"id": "R", "snps": "A1G", "children": [{"id": "H", "name": "original", "snps": "G1A, C2T"},
                                                           {"id": "R*", "snps": ""}, {"id": "J"}]}
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "tree.json"
            path.write_text(json.dumps(data))
            graph = PhylogeneticGraph.from_yfull(path)
            self.assertNotIn("R*", graph.G)
            self.assertEqual(graph.get_edge_mutations("R", "H"), ["G1A", "C2T"])
            self.assertEqual(graph.nodes["H"]["source_attributes"]["name"], "original")
            self.assertIsNone(graph.edges["R", "J"]["mutations"])
            graph = PhylogeneticGraph.from_yfull(path, include_star_nodes=True, reference_sequence=Seq("ACGT"),
                                                 root_sequence=Seq("GCGT"))
            self.assertIn("R*", graph.G)
            self.assertEqual(graph.get_edge_mutations("R", "R*"), [])
            with self.assertRaises(ValueError):
                graph.reconstruct_sequence("H")

    def test_import_newick(self) -> None:
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "tree.nwk"
            path.write_text("(H:0.1,J:0.2)R;")
            graph = PhylogeneticGraph.from_newick(path, root_sequence=Seq("ACGT"))
            self.assertTrue(graph.validate()["valid"])
            self.assertEqual(graph.get_leaves(), [1, 2])
            with self.assertRaises(ValueError):
                graph.reconstruct_sequence(1)

    def test_invalid_topology_and_attribute(self) -> None:
        with self.assertRaises(ValueError):
            PhylogeneticGraph(nx.DiGraph([(1, 2), (2, 1)]))
        self.graph.edges["R", "H"]["mutation_count"] = 999
        self.assertFalse(self.graph.validate()["valid"])
        self.assertEqual(self.graph.get_distance("R", "H", "mutation_count"), 2)


if __name__ == "__main__":
    unittest.main()
