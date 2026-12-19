"""Работа с ориентированными филогенетическими деревьями мтДНК.

Координаты позиций начинаются с 1. Реконструкция поддерживает только
однонуклеотидные замены; инделы и специальные обозначения требуют нормализации.
Референс при необходимости добавляется отдельным терминальным узлом.
"""

from __future__ import annotations

import networkx as nx
from Bio import Phylo
from Bio.Seq import Seq, MutableSeq
from Bio import SeqIO
from itertools import islice, pairwise
import re
from pathlib import Path
from copy import deepcopy
from collections.abc import Hashable, Iterable, Iterator
import json
from numbers import Real
from math import isfinite
from typing import Any
from collections import Counter
from typing import Literal

class PhylogeneticGraph:
    """Ориентированное филогенетическое дерево с аннотациями мутаций."""

    # Class attributes
    REQUIRED_NODE_ATTRIBUTES = ("HG", "profiles", "is_superhaplo", "is_phylo_superhaplo")

    REQUIRED_EDGE_ATTRIBUTES = ("mutations", "verified")

    def __init__(self, G: nx.DiGraph, reference: str = "rCRS", reference_sequence: Seq | None = None,
                 root_sequence: Seq | None = None, reference_parent: Hashable | None = None, *,
                 root_signature_is_reference_relative: bool | None = None,
                 mutations_are_branch_events: bool | None = None) -> None:
        """Инициализирует дерево; последовательности должны иметь общие координаты.

        Для графов, созданных вручную, мутации по умолчанию считаются направленными
        от родителя к потомку, а root_mutations — от референса к корню.
        Импортёры JSON явно отключают эти предположения до проверки источника.
        G используется без копирования.
        """
        if not isinstance(G, nx.DiGraph) or G.is_multigraph():
            raise TypeError("Expected a simple nx.DiGraph")
        if not len(G) or not nx.is_arborescence(G):
            raise ValueError("Expected a non-empty arborescence")
        if not isinstance(reference, str) or not reference.strip():
            raise ValueError("Invalid reference name")
        self.G = G
        self.nodes = G.nodes
        self.edges = G.edges
        self.root = self.get_root()
        self.reference = reference
        self.reference_sequence = self._normalize_sequence(reference_sequence)
        self.root_sequence = self._normalize_sequence(root_sequence)
        if self.reference_sequence is not None and self.root_sequence is not None:
            if len(self.reference_sequence) != len(self.root_sequence):
                raise ValueError("Root and reference sequences have different lengths")
        if root_signature_is_reference_relative is None:
            root_signature_is_reference_relative = G.graph.get("root_signature_is_reference_relative", True)
        if mutations_are_branch_events is None:
            mutations_are_branch_events = G.graph.get("mutations_are_branch_events", True)
        if not isinstance(root_signature_is_reference_relative, bool) or not isinstance(mutations_are_branch_events, bool):
            raise TypeError("Mutation semantics flags must be bool")
        self.root_signature_is_reference_relative = root_signature_is_reference_relative
        self.mutations_are_branch_events = mutations_are_branch_events
        self.root_signature = self._copy_mutations(G.graph.get("root_mutations"))
        if self.reference_sequence is not None and self.root_signature is not None and self.root_signature_is_reference_relative:
            inferred = self.reconstruct_root_sequence()
            if self.root_sequence is not None and self.root_sequence != inferred:
                raise ValueError("Provided root sequence disagrees with root signature")
            self.root_sequence = inferred
        if self.root_sequence is not None and self.reference_sequence is not None:
            signature = self.get_sequence_mutations(self.reference_sequence, self.root_sequence)
            if not self.root_signature_is_reference_relative:
                G.graph.setdefault("source_root_mutations", self.root_signature)
            self.root_signature = signature
            self.root_signature_is_reference_relative = True
        G.graph.update(root=self.root, reference=reference, root_mutations=self.root_signature,
                       root_signature_is_reference_relative=self.root_signature_is_reference_relative,
                       mutations_are_branch_events=self.mutations_are_branch_events)
        if reference_parent is not None:
            self.add_reference_node(reference_parent)

    @staticmethod
    def _normalize_sequence(sequence: Seq | None) -> Seq | None:
        """Проверяет тип и приводит последовательность к верхнему регистру."""
        if sequence is None:
            return None
        if not isinstance(sequence, Seq):
            raise TypeError("Expected Bio.Seq.Seq")
        if not sequence.defined or not len(sequence):
            raise ValueError("Expected a non-empty defined sequence")
        sequence = sequence.upper()
        if set(str(sequence)) - set("ACGTRYSWKMBDHVN"):
            raise ValueError("Unsupported DNA alphabet; gaps are not supported")
        return sequence

    @staticmethod
    def _copy_mutations(mutations: list[str] | None) -> list[str] | None:
        """Копирует аннотации, различая неизвестное состояние и пустой список."""
        if mutations is None:
            return None
        if not isinstance(mutations, list) or any(not isinstance(m, str) or not m.strip() for m in mutations):
            raise TypeError("Expected a list of non-empty mutation strings or None")
        return mutations.copy()

    @staticmethod
    def load_reference_sequence(filepath: str | Path) -> Seq:
        """Загружает референсную последовательность из FASTA."""
        record = SeqIO.read(str(filepath), "fasta")
        return record.seq.upper()

    @classmethod
    def from_mitoleaf(cls, filepath: str | Path, *, reference: str = "rCRS", reference_sequence: Seq | None = None,
                      root_sequence: Seq | None = None, reference_parent: Hashable | None = None,
                      root_signature_is_reference_relative: bool = False, mutations_are_branch_events: bool = False) -> PhylogeneticGraph:
        """Импортирует mitoLEAF (name, HG); флаги семантики включаются после проверки источника."""
        return cls._from_reference_json(filepath, source="mitoLEAF", name_key="name", mutations_key="HG",
                                        reference=reference, reference_sequence=reference_sequence, root_sequence=root_sequence,
                                        reference_parent=reference_parent, root_signature_is_reference_relative=root_signature_is_reference_relative,
                                        mutations_are_branch_events=mutations_are_branch_events)

    @classmethod
    def from_yfull(cls, filepath: str | Path, include_star_nodes: bool = False, *, reference: str = "rCRS",
                   reference_sequence: Seq | None = None, root_sequence: Seq | None = None, reference_parent: Hashable | None = None,
                   root_signature_is_reference_relative: bool = False, mutations_are_branch_events: bool = False) -> PhylogeneticGraph:
        """Импортирует YFull (id, snps); include_star_nodes сохраняет терминальные узлы со звёздочкой."""
        return cls._from_reference_json(filepath, source="YFull", name_key="id", mutations_key="snps", include_star_nodes=include_star_nodes,
                                        reference=reference, reference_sequence=reference_sequence, root_sequence=root_sequence,
                                        reference_parent=reference_parent, root_signature_is_reference_relative=root_signature_is_reference_relative,
                                        mutations_are_branch_events=mutations_are_branch_events)

    @classmethod
    def _from_reference_json(cls, filepath: str | Path, *, source: str, name_key: str, mutations_key: str,
                             include_star_nodes: bool = True, reference: str = "rCRS", reference_sequence: Seq | None = None,
                             root_sequence: Seq | None = None, reference_parent: Hashable | None = None,
                             root_signature_is_reference_relative: bool = False, mutations_are_branch_events: bool = False) -> PhylogeneticGraph:
        """Преобразует вложенный JSON в дерево, сохраняя исходные аннотации без биологической нормализации."""
        if source not in {"mitoLEAF", "YFull"}:
            raise ValueError(f"Unsupported source: {source!r}")
        filepath = Path(filepath)
        with filepath.open(encoding="utf-8") as f:
            root = json.load(f)
        if not isinstance(root, dict) or name_key not in root:
            raise ValueError(f"Missing or invalid JSON root identifier: {name_key!r}")
        graph = nx.DiGraph(source=str(filepath), reference_source=source, reference=reference, root=root[name_key], rooted=True)
        stack = [(None, root)]
        reserved = {name_key, mutations_key, "children", "name", "HG", "profiles", "is_superhaplo", "is_phylo_superhaplo",
                    "is_star", "is_leaf", "is_reference", "sequence", "source_attributes"}
        while stack:
            parent, node = stack.pop()
            if not isinstance(node, dict):
                raise ValueError("Node must be a dictionary")
            name = node.get(name_key)
            if not isinstance(name, str) or not name.strip():
                raise ValueError(f"Invalid node identifier: {name!r}")
            children = node.get("children", [])
            if not isinstance(children, list):
                raise ValueError(f"Invalid children of node {name!r}")
            is_star = source == "YFull" and name.endswith("*")
            if is_star and not include_star_nodes:
                if parent is None or children:
                    raise ValueError(f"Cannot exclude non-terminal node {name!r}")
                continue
            if name in graph:
                raise ValueError(f"Duplicate node: {name!r}")
            raw = node.get(mutations_key)
            if raw is None:
                mutations = None
            elif isinstance(raw, str):
                mutations = raw.split() if source == "mitoLEAF" else [m.strip() for m in raw.split(",") if m.strip()]
            else:
                raise TypeError(f"Invalid mutation annotation for node {name!r}: {raw!r}")
            profiles = node.get("profiles")
            if profiles is not None and not isinstance(profiles, list):
                raise TypeError(f"Invalid profiles for node {name!r}")
            extra = {key: value for key, value in node.items() if key not in reserved}
            original = {key: value for key, value in node.items() if key != "children"}
            graph.add_node(name, **extra, name=name, HG=raw, profiles=deepcopy(profiles) if profiles is not None else [],
                           is_superhaplo=node.get("is_superhaplo", False) if source == "mitoLEAF" else None,
                           is_phylo_superhaplo=node.get("is_phylo_superhaplo", False) if source == "mitoLEAF" else None,
                           is_star=is_star, is_reference=name == reference, is_leaf=False, source_attributes=original)
            if parent is None:
                graph.graph["root_mutations"] = mutations
                graph.graph["source_root_mutations"] = None if mutations is None else mutations.copy()
            else:
                graph.add_edge(parent, name, mutations=mutations, verified=False, branch_length=None,
                               mutation_count=None if mutations is None else len(mutations))
            stack.extend((name, child) for child in reversed(children))
        nx.set_node_attributes(graph, {node: graph.out_degree(node) == 0 for node in graph}, "is_leaf")
        if reference_parent is not None:
            if reference_sequence is None:
                raise ValueError("Reference sequence is required to add a reference node")
            if reference_parent not in graph:
                raise nx.NodeNotFound(f"Reference parent {reference_parent!r} not found")
            if reference in graph:
                raise ValueError(f"Reference node {reference!r} already exists")
        return cls(graph, reference=reference, reference_sequence=reference_sequence, root_sequence=root_sequence,
                   reference_parent=reference_parent, root_signature_is_reference_relative=root_signature_is_reference_relative,
                   mutations_are_branch_events=mutations_are_branch_events)

    @classmethod
    def from_newick(cls, filepath: str | Path, *, reference: str = "rCRS", reference_sequence: Seq | None = None,
                    root_sequence: Seq | None = None) -> PhylogeneticGraph:
        """Импортирует топологию и длины ветвей Newick; мутации остаются неизвестными.

        Узлам назначаются целочисленные идентификаторы. Биологическая укоренённость
        сохраняется как метаданные исходного файла, но не устанавливается автоматически.
        """
        tree = Phylo.read(str(filepath), "newick")
        graph = nx.DiGraph(source=str(filepath), root=0, rooted=tree.rooted, root_branch_length=tree.root.branch_length)
        stack = [(None, tree.root)]
        node_id = 0
        while stack:
            parent_id, clade = stack.pop()
            current_id = node_id
            node_id += 1
            graph.add_node(current_id, name=clade.name, HG=None, profiles=[], is_superhaplo=None, is_phylo_superhaplo=None,
                           is_leaf=clade.is_terminal(), is_star=False, is_reference=False, confidence=clade.confidence, comment=clade.comment)
            if parent_id is not None:
                graph.add_edge(parent_id, current_id, branch_length=clade.branch_length, mutations=None, verified=False, mutation_count=None)
            stack.extend((current_id, child) for child in reversed(clade.clades))
        return cls(graph, reference=reference, reference_sequence=reference_sequence, root_sequence=root_sequence)

    def add_node(self, node_name: Hashable, HG: str | None = None, profiles: list[object] | None = None,
                 is_superhaplo: bool | None = False, is_phylo_superhaplo: bool | None = False) -> None:
        """Создаёт вершину с унифицированными атрибутами; до присоединения она изолирована."""
        if node_name in self.G:
            raise ValueError(f"Node {node_name!r} already exists")
        if HG is not None and not isinstance(HG, str):
            raise TypeError("HG must be str or None")
        if profiles is not None and not isinstance(profiles, list):
            raise TypeError("profiles must be a list or None")
        if any(value is not None and not isinstance(value, bool) for value in (is_superhaplo, is_phylo_superhaplo)):
            raise TypeError("Superhaplogroup flags must be bool or None")
        self.G.add_node(node_name, name=node_name, HG=HG, profiles=deepcopy(profiles) if profiles is not None else [],
                        is_superhaplo=is_superhaplo, is_phylo_superhaplo=is_phylo_superhaplo, is_leaf=True,
                        is_star=False, is_reference=node_name == self.reference)

    def add_reference_node(self, parent: Hashable) -> None:
        """Добавляет референс как лист; ребро содержит вычисленные отличия от выбранного предка."""
        self._require_node(parent)
        if self.reference_sequence is None:
            raise ValueError("Reference sequence is not available")
        if self.reference in self.G:
            raise ValueError("Reference node already exists")
        mutations = self.get_sequence_mutations(self.reconstruct_sequence(parent), self.reference_sequence)
        self.add_node(self.reference, HG=" ".join(mutations))
        try:
            self.add_edge(parent, self.reference, mutations=mutations, verified=False)
        except Exception:
            self.G.remove_node(self.reference)
            raise
        self.G.nodes[self.reference].update(is_reference=True, sequence=self.reference_sequence)

    def add_edge(self, start: Hashable, end: Hashable, mutations: list[str] | None = None, verified: bool = False,
                 branch_length: float | None = None) -> None:
        """Добавляет ребро без циклов и второго родителя; None означает неизвестные мутации."""
        self._require_node(start)
        self._require_node(end)
        if self.G.has_edge(start, end):
            raise ValueError(f"Edge {start!r} -> {end!r} already exists")
        if end == self.root or start == end or nx.has_path(self.G, end, start):
            raise ValueError("Edge would change the root or create a cycle")
        if self.G.in_degree(end) > 0:
            raise ValueError(f"Node {end!r} already has a parent")
        if self.G.nodes[start].get("is_reference") or start == self.reference:
            raise ValueError("Reference node must remain a leaf")
        data = self._copy_mutations(mutations)
        if not isinstance(verified, bool):
            raise TypeError("verified must be bool")
        self.G.add_edge(start, end, mutations=data, verified=verified, branch_length=branch_length,
                        mutation_count=None if data is None else len(data))
        self.G.nodes[start]["is_leaf"] = False
        self.G.nodes[end]["is_leaf"] = self.G.out_degree(end) == 0

    def set_edge_mutations(self, u: Hashable, v: Hashable, mutations: list[str] | None, verified: bool = False) -> None:
        """Обновляет мутации и их количество; не подтверждает биологическую достоверность автоматически."""
        data = self._copy_mutations(mutations)
        if not isinstance(verified, bool):
            raise TypeError("verified must be bool")
        self.G.edges[u, v].update(mutations=data, mutation_count=None if data is None else len(data), verified=verified)

    def remove_node(self, node_name: Hashable) -> None:
        """Удаляет узел с потомками; удаление корня запрещено."""
        self._require_node(node_name)
        if node_name == self.root:
            raise ValueError("Cannot remove the root node")
        parent = self.get_parent(node_name)
        nodes_to_remove = nx.descendants(self.G, node_name) | {node_name}
        self.G.remove_nodes_from(nodes_to_remove)
        if parent is not None:
            self.G.nodes[parent]["is_leaf"] = self.G.out_degree(parent) == 0

    def copy(self) -> PhylogeneticGraph:
        """Возвращает независимую глубокую копию графа с сохранением последовательностей."""
        return type(self)(deepcopy(self.G), reference=self.reference, reference_sequence=self.reference_sequence,
                          root_sequence=self.root_sequence, root_signature_is_reference_relative=self.root_signature_is_reference_relative,
                          mutations_are_branch_events=self.mutations_are_branch_events)

    def reconstruct_root_sequence(self) -> Seq:
        """Восстанавливает корень по подтверждённой сигнатуре референс → корень."""
        if self.reference_sequence is None:
            raise ValueError("Reference sequence is not available")
        if self.root_signature is None:
            raise ValueError("Root signature is not available")
        if not self.root_signature_is_reference_relative:
            raise ValueError("Root signature direction has not been confirmed")
        return self.apply_mutations(self.reference_sequence, self.root_signature)

    def reconstruct_sequence(self, node: Hashable) -> Seq:
        """Восстанавливает последовательность узла по направленным событиям от корня."""
        self._require_node(node)
        if self.root_sequence is None:
            raise ValueError("Root sequence is not available")
        return self.apply_mutations(self.root_sequence, self.get_node_mutation_history(node))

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

    # Graph navigation

    def _require_node(self, node: Hashable) -> None:
        """Проверяет существование вершины."""
        if node not in self.G:
            raise nx.NodeNotFound(f"Node {node!r} not found")

    def get_root(self) -> Hashable:
        """Возвращает корневую вершину."""
        root = self.G.graph.get("root")
        if root is not None:
            self._require_node(root)
            if self.G.in_degree(root) != 0:
                raise ValueError("Stored root has parents")
            return root
        roots = self.find_roots()
        if len(roots) != 1:
            raise ValueError(f"Expected one root, found {len(roots)}")
        return roots[0]

    def get_parent(self, node: Hashable) -> Hashable | None:
        """Возвращает непосредственного предка."""
        self._require_node(node)
        parents = list(self.G.predecessors(node))
        if len(parents) > 1:
            raise ValueError(f"Node {node!r} has multiple parents")
        return parents[0] if parents else None

    def get_children(self, node: Hashable) -> list[Hashable]:
        """Возвращает непосредственных потомков."""
        self._require_node(node)
        return list(self.G.successors(node))

    def get_ancestors(self, node: Hashable) -> set[Hashable]:
        """Возвращает всех предков, исключая сам узел."""
        self._require_node(node)
        return nx.ancestors(self.G, node)

    def get_descendants(self, node: Hashable) -> set[Hashable]:
        """Возвращает всех потомков, исключая сам узел."""
        self._require_node(node)
        return nx.descendants(self.G, node)

    def get_leaves(self) -> list[Hashable]:
        """Возвращает терминальные вершины."""
        return [node for node, degree in self.G.out_degree() if degree == 0]

    def get_internal_nodes(self) -> list[Hashable]:
        """Возвращает внутренние вершины, включая корень."""
        return [node for node, degree in self.G.out_degree() if degree > 0]

    def get_siblings(self, node: Hashable) -> list[Hashable]:
        """Возвращает вершины с общим непосредственным предком."""
        parent = self.get_parent(node)
        if parent is None:
            return []
        return [sibling for sibling in self.G.successors(parent) if sibling != node]

    def is_ancestor(self, u: Hashable, v: Hashable) -> bool:
        """Проверяет, является ли u строгим предком v."""
        self._require_node(u)
        self._require_node(v)
        if u == v:
            return False
        return u in self.get_ancestors(v)

    # Paths and topology

    def get_path(self, source: Hashable, target: Hashable) -> list[Hashable]:
        """Возвращает направленный путь от предка к потомку."""
        self._require_node(source)
        self._require_node(target)
        path = []
        visited = set()
        current = target
        while current is not None:
            if current in visited:
                raise ValueError("Cycle detected")
            visited.add(current)
            path.append(current)
            if current == source:
                return path[::-1]
            current = self.get_parent(current)
        raise nx.NetworkXNoPath(f"No directed path from {source!r} to {target!r}")

    def get_root_path(self, node: Hashable) -> list[Hashable]:
        """Возвращает путь от корня до вершины."""
        return self.get_path(self.get_root(), node)

    def get_depth(self, node: Hashable) -> int:
        """Возвращает расстояние от корня в ребрах."""
        return len(self.get_root_path(node)) - 1

    def get_height(self, node: Hashable) -> int:
        """Возвращает максимальное расстояние до листа."""
        self._require_node(node)
        distances = nx.single_source_shortest_path_length(self.G, node)
        return max(distances.values())

    def get_mrca(self, nodes: Iterable[Hashable]) -> Hashable:
        """
        Возвращает ближайшего общего предка
        заданного набора вершин.
        """
        nodes = iter(nodes)
        try:
            first = next(nodes)
        except StopIteration:
            raise ValueError("Node collection is empty")
        common_path = self.get_root_path(first)
        for node in nodes:
            path = self.get_root_path(node)
            common_length = 0
            for u, v in zip(common_path, path):
                if u != v:
                    break
                common_length += 1
            common_path = common_path[:common_length]
            if not common_path:
                raise ValueError("No common ancestor found")
        return common_path[-1]

    # Subtree operations

    def get_subtree(self, node: Hashable) -> PhylogeneticGraph:
        """Возвращает независимое поддерево с последовательностью нового корня, если она известна."""
        self._require_node(node)
        nodes = self.get_descendants(node) | {node}
        subtree = deepcopy(self.G.subgraph(nodes).copy())
        subtree.graph["root"] = node
        new_root_sequence = self.reconstruct_sequence(node) if self.root_sequence is not None else None
        root_relative = self.root_signature_is_reference_relative
        if node != self.root:
            parent = self.get_parent(node)
            subtree.graph.update(root_mutations=None, root_branch_length=None, incoming_edge=deepcopy(self.G.edges[parent, node]))
            subtree.graph.pop("source_root_mutations", None)
            root_relative = False
        if new_root_sequence is not None and self.reference_sequence is not None:
            subtree.graph["root_mutations"] = self.get_sequence_mutations(self.reference_sequence, new_root_sequence)
            root_relative = True
        return type(self)(subtree, reference=self.reference, reference_sequence=self.reference_sequence, root_sequence=new_root_sequence,
                          root_signature_is_reference_relative=root_relative, mutations_are_branch_events=self.mutations_are_branch_events)

    def get_distance(self, u: Hashable, v: Hashable, weight: str | None = None) -> int | float:
        """
        Возвращает филогенетическое расстояние.

        Parameters
        ----------
        u, v : Hashable
            Идентификаторы вершин.
        weight : str | None
            Атрибут ребра, используемый в качестве веса.
            Если None, возвращается количество рёбер.
        """
        if weight == "mutation_count":
            return self.get_mutation_distance(u, v)
        path_u = self.get_root_path(u)
        path_v = self.get_root_path(v)
        common_length = 0
        for a, b in zip(path_u, path_v):
            if a != b:
                break
            common_length += 1
        if common_length == 0:
            raise ValueError("No common ancestor found")
        # Топологическое расстояние
        if weight is None:
            return (len(path_u) + len(path_v) - 2 * common_length)

        # Взвешенное расстояние
        distance = 0.0
        for path in (path_u, path_v):
            path = path[common_length - 1:]
            for start, end in zip(path, path[1:]):
                value = self.G.edges[start, end].get(weight)
                if (not isinstance(value, Real) or isinstance(value, bool) or not isfinite(value) or value < 0):
                    raise ValueError(f"Invalid weight {weight!r} on edge {start!r} -> {end!r}")
                distance += value
        return distance

    # Graph traversal

    def dfs(self, source: Hashable | None = None) -> Iterator[Hashable]:
        """Обход в глубину (DFS)."""
        if source is None:
            source = self.get_root()
        self._require_node(source)
        return nx.dfs_preorder_nodes(self.G, source=source)

    def bfs(self, source: Hashable | None = None) -> Iterator[Hashable]:
        """Обход в ширину (BFS)."""
        if source is None:
            source = self.get_root()
        self._require_node(source)
        yield source
        for _, child in nx.bfs_edges(self.G, source):
            yield child

    def topological_sort(self) -> Iterator[Hashable]:
        """
        Возвращает вершины в топологическом порядке:
        предки всегда предшествуют потомкам.
        """
        return nx.topological_sort(self.G)

    # Mutations

    @staticmethod
    def parse_mutation(mutation: str) -> tuple[int, str | None, str]:
        """Разбирает однонуклеотидную замену."""

        if not isinstance(mutation, str):
            raise TypeError("Expected a mutation string")
        match = re.fullmatch(r"([ACGT])?([1-9]\d*)([ACGT])", mutation.strip().upper())

        if match is None:
            raise ValueError(f"Unsupported mutation format: {mutation!r}")

        ref, position, alt = match.groups()
        return int(position), ref, alt

    @staticmethod
    def get_sequence_mutations(source: Seq, target: Seq) -> list[str]:
        """Возвращает различия в общих координатах; изменённые неоднозначные позиции не поддерживаются."""
        if len(source) != len(target):
            raise ValueError("Sequences have different lengths")
        mutations = []
        for position, (ref, alt) in enumerate(zip(str(source).upper(), str(target).upper()), start=1):
            if ref == alt:
                continue
            if ref not in "ACGT" or alt not in "ACGT":
                raise ValueError(f"Unsupported non-ACGT difference at position {position}: {ref}>{alt}")
            mutations.append(f"{ref}{position}{alt}")
        return mutations

    @classmethod
    def apply_mutations(cls, sequence: Seq, mutations: Iterable[str], strict: bool = True) -> Seq:
        """Последовательно применяет мутационные события."""

        result = MutableSeq(str(sequence).upper())

        for mutation in mutations:
            position, ref, alt = cls.parse_mutation(mutation)
            index = position - 1

            if not 0 <= index < len(result):
                raise ValueError(f"Invalid mutation position: {position}")

            current = result[index]

            if strict and ref is not None and current != ref:
                raise ValueError(f"Mutation {mutation}: expected {ref}, found {current}")

            result[index] = alt
        return Seq(str(result))

    def get_edge_mutations(self, u: Hashable, v: Hashable) -> list[str]:
        """Возвращает копию аннотаций ребра; неизвестные мутации вызывают исключение."""
        mutations = self._copy_mutations(self.G.edges[u, v].get("mutations"))
        if mutations is None:
            raise ValueError(f"Missing mutation annotation: {u!r} -> {v!r}")
        return mutations

    def get_path_mutations(self, source: Hashable, target: Hashable) -> list[str]:
        """Объединяет аннотации рёбер по порядку пути без удаления повторов."""
        path = self.get_path(source, target)
        return [mutation for u, v in pairwise(path) for mutation in self.get_edge_mutations(u, v)]

    def get_node_mutation_history(self, node: Hashable) -> list[str]:
        """Возвращает историю событий от корня после подтверждения их семантики."""
        self._require_node(node)
        if node != self.root and not self.mutations_are_branch_events:
            raise ValueError("Mutation direction and edge semantics have not been confirmed")
        return self.get_path_mutations(self.root, node)

    def get_node_signature(self, node: Hashable) -> list[str]:
        """Возвращает итоговые отличия узла от референса, а не историю событий."""
        if self.reference_sequence is None:
            raise ValueError("Reference sequence is not available")
        return self.get_sequence_mutations(self.reference_sequence, self.reconstruct_sequence(node))

    def get_ancestral_state(self, node: Hashable, position: int) -> str:
        """Возвращает состояние позиции (1-based), проверяя согласованность событий в этой позиции."""
        self._require_node(node)
        if self.root_sequence is None:
            raise ValueError("Root sequence is not available")
        if not isinstance(position, int) or isinstance(position, bool) or not 1 <= position <= len(self.root_sequence):
            raise ValueError("Invalid position")
        state = self.root_sequence[position - 1]
        for mutation in self.get_node_mutation_history(node):
            pos, ref, alt = self.parse_mutation(mutation)
            if not 1 <= pos <= len(self.root_sequence):
                raise ValueError(f"Invalid mutation position: {pos}")
            if pos != position:
                continue
            if ref is not None and state != ref:
                raise ValueError(f"Inconsistent mutation: {mutation}")
            state = alt
        return state

    def get_mutation_distance(self, u: Hashable, v: Hashable) -> int:
        """Считает аннотированные события на пути через MRCA, включая повторные и обратные."""
        if u == v:
            self._require_node(u)
            return 0
        if not self.mutations_are_branch_events:
            raise ValueError("Mutation direction and edge semantics have not been confirmed")
        ancestor = self.get_mrca([u, v])
        return len(self.get_path_mutations(ancestor, u)) + len(self.get_path_mutations(ancestor, v))

    def get_sequence_distance(self, u: Hashable, v: Hashable) -> int:
        """Считает различия итоговых последовательностей в общих координатах (без инделов)."""
        return len(self.get_sequence_mutations(self.reconstruct_sequence(u), self.reconstruct_sequence(v)))

    def get_reference_mutation_history(self, node: Hashable) -> list[str]:
        """Возвращает историю мутаций от референса до MRCA и от MRCA до конкретного узла"""
        if self.root_signature is None:
            raise ValueError("Root signature is not available")

        return self.root_signature + self.get_node_mutation_history(node)
    
    def get_reference_path_mutations(self, node: Hashable) -> list[str]:
        """Возвращает мутационные события вдоль филогенетического пути
        от референсного узла до заданной вершины через общего предка.
        """
        self._require_node(self.reference)
        self._require_node(node)
        if node == self.reference:
            return []
        if not self.mutations_are_branch_events:
            raise ValueError("Mutation direction and edge semantics have not been confirmed")
        if self.reference_sequence is None:
            raise ValueError("Reference sequence is not available")
        # Находим ближайшего общего предка референса и целевого узла.
        ancestor = self.get_mrca([self.reference, node])
        # Восстанавливаем исходное состояние обеих ветвей.
        ancestor_sequence = self.reconstruct_sequence(ancestor)
        
        def resolve_branch(target: Hashable) -> tuple[list[tuple[int, str, str]], Seq]:
            """
            Восстанавливает полное представление мутационных событий
            вдоль направленного пути от общего предка до target.

            Возвращает список троек (position, ref, alt)
            и итоговую последовательность целевого узла.
            """
            sequence = MutableSeq(str(ancestor_sequence))
            events: list[tuple[int, str, str]] = []
            for mutation in self.get_path_mutations(ancestor, target):
                position, ref, alt = self.parse_mutation(mutation)
                # Проверяем корректность геномной координаты.
                if not 1 <= position <= len(sequence):
                    raise ValueError(f"Invalid mutation position: {position}")
                # Определяем исходный нуклеотид непосредственно перед мутацией.
                current = sequence[position - 1]
                if current not in "ACGT":
                    raise ValueError(f"Cannot resolve ancestral nucleotide at position {position}: {current}")
                # Проверяем согласованность явно указанного нуклеотида.
                if ref is not None and ref != current:
                    raise ValueError(f"Mutation {mutation}: expected {ref}, found {current}")
                # Сохраняем полное событие, даже если исходный ref отсутствовал.
                events.append((position, current, alt))
                # Обновляем состояние для учёта последующих мутаций.
                sequence[position - 1] = alt
            return events, Seq(str(sequence))
        
        # Получаем прямые события от общего предка до референса.
        reference_events, reconstructed_reference = resolve_branch(self.reference)
        # Проверяем согласованность реконструированного референса с FASTA.
        if reconstructed_reference != self.reference_sequence:
            raise ValueError("Reconstructed reference differs from reference_sequence")
        # Получаем прямые события от общего предка до целевого узла.
        target_events, _ = resolve_branch(node)
        # Движение от референса к предку:
        # меняем порядок событий и переставляем исходный и новый нуклеотиды.
        reverse_mutations = [
            f"{alt}{position}{ref}"
            for position, ref, alt in reversed(reference_events)
        ]
        # Движение от предка к целевому узлу:
        # сохраняем направление и порядок событий.
        forward_mutations = [
            f"{ref}{position}{alt}"
            for position, ref, alt in target_events
        ]
        return reverse_mutations + forward_mutations
    
    def find_mutation(self, mutation: str) -> list[tuple[Hashable, Hashable, dict[str, Any]]]:
        """Возвращает копии рёбер, содержащих заданную мутацию."""
        result_edges = []
        for u, v, data in self.edges(data=True):
            if mutation in (data.get("mutations") or []):
                result_edges.append((u, v, deepcopy(data)))
        return result_edges
        
    def find_mutation_position(self, position: int) -> list:
        """Возвращает копии всех ребер с любой мутацией в заданной позиции"""
        result_edges = []
        for u, v, data in self.edges(data=True):
            for mutation in data.get("mutations"):
                if position == self.parse_mutation(mutation)[0]:
                    result_edges.edges.append((u, v, deepcopy(data)))
        return result_edges
    
    def find_recurrent_mutations(self) -> dict[str, list[tuple[Hashable, Hashable]]]:
        """Возвращает мутации, встречающиеся не менее двух раз, и соответствующие рёбра."""
        mutations_dict = {}
        result_dict = {}

        for u, v, data in self.edges(data=True):
            for mutation in (data.get("mutations") or []):
                if mutation in mutations_dict:
                    mutations_dict[mutation].append((u, v))
                else:
                    mutations_dict[mutation] = [(u, v)]

        for mutation in mutations_dict:
            if len(mutations_dict[mutation]) >= 2:
                result_dict[mutation] = mutations_dict[mutation]

        return result_dict
    
    def find_back_mutations(self, strict: bool = True, include_reference: bool = False) -> list[dict[str, object]]:
        """
        Ищет обратные мутации на одном филогенетическом пути.
        """
        if not self.mutations_are_branch_events:
            raise ValueError("Mutation direction has not been confirmed")
        if self.root_sequence is None:
            raise ValueError("Root sequence is not available")
        if not nx.is_arborescence(self.G) or self.root not in self.G or self.G.in_degree(self.root) != 0:
            raise ValueError("Expected a rooted arborescence")
        if not include_reference and self.reference in self.G and self.G.out_degree(self.reference) != 0:
            raise ValueError("Reference must be a leaf to exclude it")
        # История позиции: (мутация, ребро, глубина, номер события на ребре).
        history: dict[int, list[tuple[str, tuple[Hashable, Hashable], int, int]]] = {}
        # Индексы событий, в которых позиция покинула заданное состояние.
        departures: dict[tuple[int, str], list[int]] = {}
        # Позиции, изменённые на каждом ребре текущего пути.
        edge_positions: list[list[int]] = []
        result: list[dict[str, object]] = []
        for u, v, label in nx.dfs_labeled_edges(self.G, source=self.root):
            if u == v or (not include_reference and v == self.reference):
                continue
            if label == "forward":
                # Входим в новую ветвь дерева.
                positions: list[int] = []
                edge_positions.append(positions)
                depth = len(edge_positions)
                for event_index, mutation in enumerate(self.get_edge_mutations(u, v), start=1):
                    position, ref, alt = self.parse_mutation(mutation)
                    if not 1 <= position <= len(self.root_sequence):
                        raise ValueError(f"Invalid mutation position: {position}")
                    # Восстанавливаем состояние позиции перед мутацией.
                    events = history.setdefault(position, [])
                    current = events[-1][0][-1] if events else self.root_sequence[position - 1]
                    # Проверяем согласованность мутационного события.
                    if current not in "ACGT" or (ref is not None and ref != current) or current == alt:
                        raise ValueError(f"Inconsistent mutation {mutation!r} on edge {(u, v)!r}: {current}")
                    normalized = f"{current}{position}{alt}"
                    # Ищем последнее событие, покинувшее восстанавливаемое состояние.
                    candidates = departures.get((position, alt), [])
                    index = candidates[-1] if candidates else None
                    # В строгом режиме это должна быть последняя мутация в позиции.
                    if index is not None and (not strict or index == len(events) - 1):
                        forward, forward_edge, forward_depth, forward_index = events[index]
                        result.append({
                            "position": position,
                            "forward_mutation": forward,
                            "back_mutation": normalized,
                            "forward_edge": forward_edge,
                            "back_edge": (u, v),
                            "restored_state": alt,
                            "forward_event_index": forward_index,
                            "back_event_index": event_index,
                            "distance": max(0, depth - forward_depth - 1),
                            "intermediate_mutations": [event[0] for event in events[index + 1:]],
                        })
                    # Сохраняем событие для анализа последующих потомков.
                    departures.setdefault((position, current), []).append(len(events))
                    events.append((normalized, (u, v), depth, event_index))
                    positions.append(position)
            elif label == "reverse":
                # Покидаем ветвь: восстанавливаем историю родительского узла.
                for position in reversed(edge_positions.pop()):
                    events = history[position]
                    mutation = events.pop()[0]
                    key = (position, mutation[0])
                    departures[key].pop()
                    if not departures[key]:
                        del departures[key]
                    if not events:
                        del history[position]

        return result
    
    def get_mutation_frequency(
        self, mode: Literal["substitution", "position", "derived_state", "mutation_type"] = "substitution",
        normalization: Literal["events", "edges"] | None = None, *, include_reference: bool = False,
        verified_only: bool = False, sort: bool = True, min_count: int = 1
    ) -> dict[str | int, int | float]:
        """
        Вычисляет частоты мутационных событий на рёбрах дерева.

        Parameters
        ----------
        mode : str
            Способ группировки мутационных событий.
        normalization : str | None
            None — абсолютное количество событий.
            events — доля среди всех мутационных событий.
            edges — доля аннотированных рёбер с мутацией.
        include_reference : bool
            Учитывать искусственное ребро референса.
        verified_only : bool
            Учитывать только проверенные рёбра.
        sort : bool
            Сортировать результаты по убыванию частоты.
        min_count : int
            Минимальное количество событий или рёбер.

        Returns
        -------
        dict[str | int, int | float]
            Словарь соответствий между мутациями и их частотами.
        """
        if mode not in {"substitution", "position", "derived_state", "mutation_type"}:
            raise ValueError(f"Unknown grouping mode: {mode!r}")
        if normalization not in {None, "events", "edges"}:
            raise ValueError(f"Unknown normalization: {normalization!r}")
        if not isinstance(min_count, int) or isinstance(min_count, bool) or min_count < 1:
            raise ValueError("min_count must be a positive integer")
        if not self.mutations_are_branch_events:
            raise ValueError("Mutation direction and edge semantics have not been confirmed")

        counts: Counter[str | int] = Counter()
        total_events = total_edges = 0

        for u, v, data in self.edges(data=True):
            # Исключаем референсное ребро и непроверенные рёбра.
            if (not include_reference and v == self.reference) or (verified_only and not data.get("verified", False)):
                continue

            # Пропускаем рёбра с неизвестными мутационными аннотациями.
            if data.get("mutations") is None:
                continue

            total_edges += 1
            keys: list[str | int] = []
            states: dict[int, str] = {}

            for mutation in self.get_edge_mutations(u, v):
                position, ref, alt = self.parse_mutation(mutation)

                # Формируем ключ в соответствии с режимом группировки.
                if mode == "position":
                    key = position
                elif mode == "derived_state":
                    key = f"{position}{alt}"
                else:
                    # Учитываем предыдущие события в позиции на этом ребре.
                    current = states.get(position)

                    # Восстанавливаем исходный нуклеотид сокращённой записи.
                    if current is None:
                        current = ref if ref is not None else self.get_ancestral_state(u, position)

                    if current not in "ACGT" or (ref is not None and current != ref) or current == alt:
                        raise ValueError(f"Inconsistent mutation {mutation!r} on edge {(u, v)!r}")

                    states[position] = alt
                    key = f"{current}{position}{alt}" if mode == "substitution" else f"{current}>{alt}"

                keys.append(key)

            # При нормализации по рёбрам учитываем каждый ключ один раз.
            total_events += len(keys)
            counts.update(dict.fromkeys(keys, 1) if normalization == "edges" else keys)

        # Определяем знаменатель до фильтрации результатов.
        denominator = total_edges if normalization == "edges" else total_events
        items = counts.most_common() if sort else counts.items()

        return {key: count if normalization is None else count / denominator for key, count in items if count >= min_count}
    
    def validate_mutation_path(self, source: Hashable, target: Hashable, expected_sequence: Seq | None = None) -> dict[str, Any]:
        """
        Проверяет направленный путь и согласованность мутационных событий.

        Parameters
        ----------
        source : Hashable
            Исходный узел (предок).
        target : Hashable
            Целевой узел (потомок).
        expected_sequence : Seq | None
            Независимая последовательность целевого узла для сравнения.

        Returns
        -------
        dict[str, Any]
            Отчёт о валидации с указанием проблемного ребра и мутации.

        Notes
        -----
        Проверка останавливается на первой обнаруженной ошибке.
        Исходный граф и его атрибуты не изменяются.
        """
        report = {"valid": False, "path": [], "checked_mutations": 0, "error": None,
                "edge": None, "mutation": None, "event_index": None, "sequence": None}

        try:
            # Проверяем существование пути и направление мутаций.
            report["path"] = self.get_path(source, target)
            if not self.mutations_are_branch_events:
                raise ValueError("Mutation direction has not been confirmed")
            if expected_sequence is not None:
                expected_sequence = self._normalize_sequence(expected_sequence)

            # Восстанавливаем последовательность исходного узла.
            sequence = MutableSeq(str(self.reconstruct_sequence(source)))

            # Последовательно проверяем мутационные события на каждом ребре.
            for u, v in pairwise(report["path"]):
                report.update(edge=(u, v), mutation=None, event_index=None)
                for i, mutation in enumerate(self.get_edge_mutations(u, v), start=1):
                    report.update(mutation=mutation, event_index=i)
                    position, ref, alt = self.parse_mutation(mutation)

                    # Проверяем геномную координату.
                    if not 1 <= position <= len(sequence):
                        raise ValueError(f"Invalid mutation position: {position}")

                    # Проверяем согласованность нуклеотидных состояний.
                    current = sequence[position - 1]
                    if current not in "ACGT":
                        raise ValueError(f"Ambiguous ancestral state at position {position}: {current}")
                    if ref is not None and ref != current:
                        raise ValueError(f"Expected {ref}, found {current} at position {position}")
                    if current == alt:
                        raise ValueError(f"No nucleotide change at position {position}: {current}>{alt}")

                    # Применяем мутацию и обновляем счётчик.
                    sequence[position - 1] = alt
                    report["checked_mutations"] += 1

            # Сохраняем реконструированную последовательность.
            report.update(edge=None, mutation=None, event_index=None, sequence=Seq(str(sequence)))

            # Сравниваем с независимой последовательностью.
            if expected_sequence is not None:
                if len(expected_sequence) != len(sequence):
                    raise ValueError("Expected and reconstructed sequences have different lengths")
                if report["sequence"] != expected_sequence:
                    raise ValueError("Reconstructed sequence differs from expected sequence")
            report["valid"] = True

        except (nx.NetworkXException, ValueError, TypeError, KeyError) as exc:
            report["error"] = str(exc)

        return report