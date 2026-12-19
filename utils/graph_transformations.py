from __future__ import annotations

import networkx as nx
from Bio.Seq import Seq, MutableSeq
from itertools import pairwise
from copy import deepcopy
from collections.abc import Hashable, Iterable, Mapping
from numbers import Real
from math import isfinite
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from .graph import PhylogeneticGraph


class GraphTransformations:
    # Graph transformations

    def _refresh_topology(self) -> None:
        """Обновляет признаки листьев и сбрасывает сохранённые числа носителей."""
        for node, data in self.nodes(data=True):
            data["is_leaf"] = self.G.out_degree(node) == 0
            data.pop("direct_count", None)
            data.pop("total_count", None)

    def _delete_nodes(self, nodes: set[Hashable]) -> None:
        """Удаляет узлы и назначения, сохраняя регистрацию образцов."""
        if self.root in nodes:
            raise ValueError("Cannot remove the root")
        for node in nodes:
            for sample_id in self.get_node_samples(node):
                self.remove_sample(sample_id)
        self.G.remove_nodes_from(nodes)
        self._refresh_topology()

    def _ancestor_closure(self, nodes: Iterable[Hashable], root: Hashable) -> set[Hashable]:
        """Возвращает объединение путей от заданного корня к узлам."""
        keep = {root}
        for node in nodes:
            self._require_node(node)
            while node not in keep:
                keep.add(node)
                node = self.get_parent(node)
                if node is None:
                    raise ValueError("Node is outside the selected subtree")
        return keep

    def prune_leaves(self, nodes: Iterable[Hashable]) -> set[Hashable]:
        """Удаляет заданные листья и возвращает их идентификаторы."""
        nodes = set(nodes)
        for node in nodes:
            self._require_node(node)
            if node == self.root or self.G.out_degree(node) != 0:
                raise ValueError(f"Not a removable leaf: {node!r}")
        self._delete_nodes(nodes)
        return nodes

    def prune_to_samples(self, samples: Iterable[str]) -> set[Hashable]:
        """Оставляет пути от корня к выбранным образцам и только их назначения."""
        samples = set(samples)
        missing = samples - self.sample_to_node.keys()
        if missing:
            raise ValueError(f"Samples are not placed: {missing!r}")
        keep = self._ancestor_closure((self.sample_to_node[s] for s in samples), self.root)
        for sample_id in self.sample_to_node.keys() - samples:
            self.remove_sample(sample_id)
        removed = set(self.nodes) - keep
        self._delete_nodes(removed)
        return removed

    def remove_placeholders(self, *, reassign_samples: bool = False) -> set[Hashable]:
        """Удаляет терминальные служебные узлы; занятые сохраняет по умолчанию."""
        removed = set()
        for node, data in self.nodes(data=True):
            if node == self.root or node == self.reference or data.get("is_reference") or self.G.out_degree(node):
                continue
            is_star = data.get("is_star") or (self.G.graph.get("reference_source") == "YFull" and isinstance(node, str) and node.endswith("*"))
            if not is_star:
                continue
            samples = self.get_node_samples(node)
            if samples and not reassign_samples:
                continue
            for sample_id in samples:
                self.assign_sample(sample_id, self.get_parent(node))
            removed.add(node)
        self._delete_nodes(removed)
        return removed

    def collapse_unary_nodes(self) -> dict[Hashable, Hashable]:
        """Сжимает незанятые некорневые узлы с одним потомком."""
        if not self.is_arborescence():
            raise ValueError("Expected an arborescence")
        if not self.mutations_are_branch_events:
            raise ValueError("Mutation direction has not been confirmed")
        removed = {}
        for node in reversed(list(self.topological_sort())):
            if node == self.root or node == self.reference or self.nodes[node].get("is_reference") or self.G.out_degree(node) != 1 or self.get_direct_count(node):
                continue
            parent, child = self.get_parent(node), self.get_children(node)[0]
            if child == self.reference or self.nodes[child].get("is_reference"):
                continue
            first, second = self.edges[parent, node], self.edges[node, child]
            a, b = self._copy_mutations(first.get("mutations")), self._copy_mutations(second.get("mutations"))
            # Не смешиваем известную часть истории с неизвестной.
            if (a is None) != (b is None):
                continue
            mutations = None if a is None else a + b
            x, y = first.get("branch_length"), second.get("branch_length")
            length = x + y if all(isinstance(z, Real) and not isinstance(z, bool) and isfinite(z) and z >= 0 for z in (x, y)) else None
            self.G.remove_node(node)
            self.add_edge(parent, child, mutations=mutations, branch_length=length, verified=False)
            removed[node] = child
        self._refresh_topology()
        return removed

    def collapse_clade(self, node: Hashable, *, reassign_samples: bool = False) -> set[Hashable]:
        """Превращает корень клады в лист; перенос назначений требует разрешения."""
        self._require_node(node)
        removed = self.get_descendants(node)
        if any(n == self.reference or self.nodes[n].get("is_reference") for n in removed):
            raise ValueError("Clade contains the reference node")
        samples = {s for n in removed for s in self.get_node_samples(n)}
        if samples and not reassign_samples:
            raise ValueError("Clade contains placed samples; enable reassign_samples")
        for sample_id in samples:
            self.assign_sample(sample_id, node)
        self._delete_nodes(removed)
        return removed

    def extract_induced_tree(self, nodes: Iterable[Hashable], *, keep_root: bool = False) -> PhylogeneticGraph:
        """Создаёт независимое минимальное корневое поддерево для заданных узлов."""
        nodes = set(nodes)
        if not nodes:
            raise ValueError("Node collection is empty")
        for node in nodes:
            self._require_node(node)
        root = self.root if keep_root else self.get_mrca(nodes)
        keep = self._ancestor_closure(nodes, root)
        G = deepcopy(self.G.subgraph(keep).copy())
        root_sequence = self.root_sequence
        relative = self.root_signature_is_reference_relative
        if root != self.root:
            root_sequence = self.reconstruct_sequence(root) if self.root_sequence is not None and self.mutations_are_branch_events else None
            G.graph.update(root=root, root_mutations=None, root_branch_length=None)
            G.graph.pop("source_root_mutations", None)
            G.graph.pop("incoming_edge", None)
            relative = False
        result = type(self)(G, reference=self.reference, reference_sequence=self.reference_sequence, root_sequence=root_sequence, root_signature_is_reference_relative=relative, mutations_are_branch_events=self.mutations_are_branch_events)
        result._refresh_topology()
        return result

    def reroot(self, node: Hashable) -> None:
        """Меняет корень и инвертирует направленные события на перевёрнутых рёбрах."""
        self._require_node(node)
        if node == self.root:
            return
        if node == self.reference or self.nodes[node].get("is_reference"):
            raise ValueError("Reference must remain a leaf")
        if not self.is_arborescence() or not self.mutations_are_branch_events or self.root_sequence is None:
            raise ValueError("Expected a rooted tree with confirmed events and root sequence")
        path = self.get_root_path(node)
        sequence = MutableSeq(str(self.root_sequence))
        reversed_edges = []
        # Сначала проверяем весь путь, не меняя граф.
        for u, v in pairwise(path):
            events = []
            for mutation in self.get_edge_mutations(u, v):
                position, ref, alt = self.parse_mutation(mutation)
                if not 1 <= position <= len(sequence):
                    raise ValueError(f"Invalid mutation position: {position}")
                current = sequence[position - 1]
                if current not in "ACGT" or (ref is not None and ref != current) or current == alt:
                    raise ValueError(f"Inconsistent mutation {mutation!r} on edge {(u, v)!r}")
                events.append(f"{alt}{position}{current}")
                sequence[position - 1] = alt
            data = deepcopy(self.edges[u, v])
            data.update(mutations=events[::-1], mutation_count=len(events), verified=False)
            reversed_edges.append((v, u, data))
        new_sequence = Seq(str(sequence))
        signature = self.get_sequence_mutations(self.reference_sequence, new_sequence) if self.reference_sequence is not None else None
        self.G.remove_edges_from(pairwise(path))
        self.G.add_edges_from(reversed_edges)
        self.root, self.root_sequence, self.root_signature = node, new_sequence, signature
        self.root_signature_is_reference_relative = signature is not None
        self.G.graph.update(root=node, root_mutations=signature, root_signature_is_reference_relative=self.root_signature_is_reference_relative, root_branch_length=None, rooted=False)
        self.G.graph.pop("source_root_mutations", None)
        self.G.graph.pop("incoming_edge", None)
        self._refresh_topology()

    def relabel_nodes(self, mapping: Mapping[Hashable, Hashable]) -> None:
        """Одновременно переименовывает узлы, обновляя корень и индекс образцов."""
        mapping = dict(mapping)
        for node in mapping:
            self._require_node(node)
        targets = {mapping.get(node, node) for node in self.nodes}
        if None in targets or len(targets) != len(self.G):
            raise ValueError("Node labels must be unique and not None")
        reference = mapping.get(self.reference, self.reference)
        if not isinstance(reference, str) or not reference.strip() or (self.reference not in self.G and reference in targets):
            raise ValueError("Invalid or reserved reference label")
        root = mapping.get(self.root, self.root)
        # Двухэтапное переименование поддерживает обмен идентификаторами.
        changes = {u: v for u, v in mapping.items() if u != v}
        temporary = {u: object() for u in changes}
        nx.relabel_nodes(self.G, temporary, copy=False)
        nx.relabel_nodes(self.G, {temporary[u]: v for u, v in changes.items()}, copy=False)
        for u, v in changes.items():
            if self.nodes[v].get("name") == u:
                self.nodes[v]["name"] = v
        self.root, self.reference = root, reference
        self.G.graph.update(root=root, reference=reference)
        for sample_id, node in self.sample_to_node.items():
            self.sample_to_node[sample_id] = mapping.get(node, node)

    def to_undirected(self) -> nx.Graph:
        """Возвращает независимый неориентированный граф с исходными направлениями событий."""
        G = self.G.to_undirected()
        for u, v in self.edges:
            G.edges[u, v]["mutation_direction"] = (u, v)
        return G
