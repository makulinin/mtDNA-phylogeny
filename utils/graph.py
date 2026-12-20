"""Работа с ориентированными филогенетическими деревьями мтДНК.

Координаты позиций начинаются с 1. Строгие методы реконструкции работают
с однонуклеотидными заменами. Частичный аудит референсных деревьев доступен
через audit_reference в graph_reconstruction. Референс при необходимости
добавляется отдельным терминальным узлом.
"""

from __future__ import annotations

import networkx as nx
from Bio.Seq import Seq
from copy import deepcopy
from collections.abc import Hashable

from .graph_import import GraphImport
from .graph_validation import GraphValidation
from .graph_topology import GraphTopology
from .graph_mutations import GraphMutations
from .graph_samples import GraphSamples
from .graph_transformations import GraphTransformations
from .graph_statistics import GraphStatistics
from .graph_export import GraphExport


class PhylogeneticGraph(GraphImport, GraphValidation, GraphTopology, GraphMutations, GraphSamples, GraphTransformations, GraphStatistics, GraphExport):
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
        self.sample_to_node: dict[str, Hashable] = {}
        for node, data in self.nodes(data=True):
            for sample_id in data.get("assigned_samples", set()):
                if sample_id in self.sample_to_node:
                    raise ValueError(f"Duplicate sample assignment: {sample_id!r}")
                self.sample_to_node[sample_id] = node
        self.registered_samples: set[str] = self.G.graph.setdefault("registered_samples", set(self.sample_to_node))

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
        for node in nodes_to_remove:
            for sample_id in self.get_node_samples(node):
                self.remove_sample(sample_id)
        self.G.remove_nodes_from(nodes_to_remove)
        if parent is not None:
            self.G.nodes[parent]["is_leaf"] = self.G.out_degree(parent) == 0

    def copy(self) -> PhylogeneticGraph:
        """Возвращает независимую глубокую копию графа с сохранением последовательностей."""
        return type(self)(deepcopy(self.G), reference=self.reference, reference_sequence=self.reference_sequence,
                          root_sequence=self.root_sequence, root_signature_is_reference_relative=self.root_signature_is_reference_relative,
                          mutations_are_branch_events=self.mutations_are_branch_events)
