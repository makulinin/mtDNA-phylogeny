from __future__ import annotations

import networkx as nx
from itertools import islice
from collections.abc import Hashable
from typing import Any


class GraphValidation:
    # Graph validation

    def is_dag(self) -> bool:
        """Проверяет отсутствие ориентированных циклов."""
        return nx.is_directed_acyclic_graph(self.G)

    def is_connected(self) -> bool:
        """Проверяет слабую связность ориентированного графа."""
        return (len(self.G) > 0 and nx.is_weakly_connected(self.G))

    def is_arborescence(self) -> bool:
        """Проверяет, является ли граф ориентированным деревом."""
        return (len(self.G) > 0 and nx.is_arborescence(self.G))

    def find_roots(self) -> list[Hashable]:
        """Возвращает все вершины без родителей."""
        return [node for node, degree in self.G.in_degree() if degree == 0]

    def find_cycles(self, limit: int = 100) -> list[list[Hashable]]:
        """Возвращает до limit простых ориентированных циклов."""
        return list(islice(nx.simple_cycles(self.G), limit))

    def find_multiple_parents(self) -> dict[Hashable, list[Hashable]]:
        """Возвращает вершины с несколькими родителями."""
        return {node: list(self.G.predecessors(node)) for node, degree in self.G.in_degree() if degree > 1}

    def find_unreachable_nodes(self, root: Hashable | None = None) -> set[Hashable]:
        """
        Возвращает вершины, недостижимые из заданного корня.
        """
        if root is None:
            root = self.G.graph.get("root")
        if root is None:
            roots = self.find_roots()
            if len(roots) != 1:
                raise ValueError("Cannot determine a unique root")
            root = roots[0]
        if root not in self.G:
            raise nx.NodeNotFound(f"Root {root!r} not found")
        reachable = nx.descendants(self.G, root)
        reachable.add(root)
        return set(self.G.nodes) - reachable

    def validate_path(self, path: list[Hashable]) -> bool:
        """
        Проверяет существование ориентированного пути.

        Проверяет:
        - наличие всех вершин;
        - наличие рёбер между последовательными вершинами;
        - отсутствие повторяющихся вершин.
        """
        if not path:
            return False
        if len(path) != len(set(path)):
            return False
        if not all(node in self.G for node in path):
            return False
        return all(self.G.has_edge(start, end) for start, end in zip(path, path[1:]))

    def validate_attributes(self) -> dict[str, Any]:
        """Проверяет обязательные поля, их типы и согласованность производных атрибутов.

        Неизвестные мутации допустимы для топологического анализа. Проверка не
        подтверждает биологическую достоверность аннотаций или последовательностей.
        """
        missing_node_attributes = {}
        missing_edge_attributes = {}
        invalid_node_attributes = {}
        invalid_edge_attributes = {}
        for node, data in self.G.nodes(data=True):
            missing = [attr for attr in self.REQUIRED_NODE_ATTRIBUTES if attr not in data]
            if missing:
                missing_node_attributes[node] = missing
            invalid = []
            if "HG" in data and data["HG"] is not None and not isinstance(data["HG"], str):
                invalid.append("HG")
            if "profiles" in data and not isinstance(data["profiles"], list):
                invalid.append("profiles")
            for attr in ("is_superhaplo", "is_phylo_superhaplo"):
                if attr in data and data[attr] is not None and not isinstance(data[attr], bool):
                    invalid.append(attr)
            if "is_leaf" in data and data["is_leaf"] is not (self.G.out_degree(node) == 0):
                invalid.append("is_leaf")
            if data.get("is_reference") and self.G.out_degree(node) != 0:
                invalid.append("is_reference")
            if invalid:
                invalid_node_attributes[node] = invalid
        for start, end, data in self.G.edges(data=True):
            missing = [attr for attr in self.REQUIRED_EDGE_ATTRIBUTES if attr not in data]
            if missing:
                missing_edge_attributes[(start, end)] = missing
            invalid = []
            mutations = data.get("mutations")
            try:
                self._copy_mutations(mutations)
            except TypeError:
                invalid.append("mutations")
            else:
                expected = None if mutations is None else len(mutations)
                if "mutation_count" in data and data["mutation_count"] != expected:
                    invalid.append("mutation_count")
            if "verified" in data and not isinstance(data["verified"], bool):
                invalid.append("verified")
            if invalid:
                invalid_edge_attributes[(start, end)] = invalid
        return {"valid": not any((missing_node_attributes, missing_edge_attributes, invalid_node_attributes, invalid_edge_attributes)),
                "missing_node_attributes": missing_node_attributes, "missing_edge_attributes": missing_edge_attributes,
                "invalid_node_attributes": invalid_node_attributes, "invalid_edge_attributes": invalid_edge_attributes}

    def validate(self, check_attributes: bool = True) -> dict[str, Any]:
        """
        Выполняет комплексную проверку филогенетического графа.
        """
        roots = self.find_roots()
        report = {
            "n_nodes": self.G.number_of_nodes(),
            "n_edges": self.G.number_of_edges(),
            "is_dag": self.is_dag(),
            "is_connected": self.is_connected(),
            "is_arborescence": self.is_arborescence(),
            "roots": roots,
            "multiple_parents": self.find_multiple_parents(),
            "cycles": [],
            "unreachable_nodes": None,
            "root_consistent": None,
            "attributes": None,
            "errors": [],
            "valid": False,
        }
        if not report["is_dag"]:
            report["cycles"] = self.find_cycles(limit=10)
            report["errors"].append("Graph contains cycles")
        if not report["is_connected"]:
            report["errors"].append("Graph is disconnected")
        if len(roots) != 1:
            report["errors"].append(f"Expected one root, found {len(roots)}")
        else:
            root = roots[0]
            report["unreachable_nodes"] = list(self.find_unreachable_nodes(root))
            stored_root = self.G.graph.get("root", root)
            report["root_consistent"] = stored_root == root == self.root
            if not report["root_consistent"]:
                report["errors"].append("Incorrect root metadata")
            if report["unreachable_nodes"]:
                report["errors"].append("Unreachable nodes detected")
        if report["multiple_parents"]:
            report["errors"].append("Nodes with multiple parents detected")

        if not report["is_arborescence"]:
            report["errors"].append("Graph is not an arborescence")

        if check_attributes:
            report["attributes"] = self.validate_attributes()

            if not report["attributes"]["valid"]:
                report["errors"].append("Required attributes are missing or invalid")

        report["valid"] = not report["errors"]
        return report
