from __future__ import annotations

import networkx as nx
from copy import deepcopy
from collections.abc import Hashable, Iterable, Iterator
from numbers import Real
from math import isfinite
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from .graph import PhylogeneticGraph


class GraphTopology:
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
