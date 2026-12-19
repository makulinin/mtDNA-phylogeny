from __future__ import annotations

import networkx as nx
from collections.abc import Hashable, Iterable
from numbers import Real
from math import isfinite
from typing import Any
from collections import Counter
from typing import Literal


class GraphStatistics:
    # Graph statistics

    def get_degree_distribution(self, mode: Literal["in", "out", "total"] = "out") -> dict[int, int]:
        """Возвращает распределение входящих, исходящих или полных степеней."""
        if mode not in {"in", "out", "total"}:
            raise ValueError(f"Unknown degree mode: {mode!r}")
        degrees = {"in": self.G.in_degree, "out": self.G.out_degree, "total": self.G.degree}[mode]
        return dict(sorted(Counter(degree for _, degree in degrees).items()))

    def get_depth_distribution(self) -> dict[int, int]:
        """Возвращает распределение расстояний от корня в числе рёбер."""
        depths = nx.single_source_shortest_path_length(self.G, self.root)
        return dict(sorted(Counter(depths.values()).items()))

    def _stat_edges(self, include_reference: bool) -> Iterable[tuple[Hashable, Hashable, dict[str, Any]]]:
        """Перебирает рёбра, при необходимости исключая ребро референса."""
        for u, v, data in self.edges(data=True):
            if include_reference or (v != self.reference and not self.nodes[v].get("is_reference", False)):
                yield u, v, data

    def get_branch_length_distribution(self, include_reference: bool = False) -> dict[float, int]:
        """Возвращает распределение известных длин ветвей; None исключается."""
        counts: Counter[float] = Counter()
        for u, v, data in self._stat_edges(include_reference):
            length = data.get("branch_length")
            if length is None:
                continue
            if not isinstance(length, Real) or isinstance(length, bool) or not isfinite(length) or length < 0:
                raise ValueError(f"Invalid branch length on edge {(u, v)!r}: {length!r}")
            counts[float(length)] += 1
        return dict(sorted(counts.items()))

    def get_mutation_count_distribution(self, include_reference: bool = False) -> dict[int, int]:
        """Возвращает распределение числа аннотированных событий на рёбрах."""
        if not self.mutations_are_branch_events:
            raise ValueError("Mutation direction and edge semantics have not been confirmed")
        counts: Counter[int] = Counter()
        for _, _, data in self._stat_edges(include_reference):
            mutations = data.get("mutations")
            if mutations is None:
                continue
            if not isinstance(mutations, list) or any(not isinstance(m, str) or not m.strip() for m in mutations):
                raise ValueError("Invalid mutation annotation")
            counts[len(mutations)] += 1
        return dict(sorted(counts.items()))

    def _sum_subtree_values(self, values: dict[Hashable, int]) -> dict[Hashable, int]:
        """Суммирует значения узлов по поддеревьям в обратном топологическом порядке."""
        if not self.is_arborescence():
            raise ValueError("Expected an arborescence")
        totals = values.copy()
        for node in reversed(list(self.topological_sort())):
            parent = self.get_parent(node)
            if parent is not None:
                totals[parent] += totals[node]
        return totals

    def get_clade_size_distribution(self, mode: Literal["leaves", "nodes"] = "leaves", *, include_leaves: bool = True) -> dict[int, int]:
        """Возвращает распределение размеров поддеревьев по листьям или всем узлам."""
        if mode not in {"leaves", "nodes"}:
            raise ValueError(f"Unknown clade size mode: {mode!r}")
        sizes = self._sum_subtree_values({node: int(mode == "nodes" or degree == 0) for node, degree in self.G.out_degree})
        return dict(sorted(Counter(size for node, size in sizes.items() if include_leaves or self.G.out_degree(node) > 0).items()))

    def get_carrier_distribution(self, mode: Literal["direct", "total"] = "total") -> dict[int, int]:
        """Возвращает распределение прямого или суммарного числа носителей."""
        if mode not in {"direct", "total"}:
            raise ValueError(f"Unknown carrier mode: {mode!r}")
        counts = {node: self.get_direct_count(node) for node in self.nodes}
        if mode == "total":
            counts = self._sum_subtree_values(counts)
        return dict(sorted(Counter(counts.values()).items()))

    def get_polytomies(self, min_children: int = 3) -> dict[Hashable, list[Hashable]]:
        """Возвращает узлы с минимум min_children непосредственными потомками."""
        if not isinstance(min_children, int) or isinstance(min_children, bool) or min_children < 3:
            raise ValueError("min_children must be an integer >= 3")
        return {node: self.get_children(node) for node, degree in self.G.out_degree if degree >= min_children}

    def get_diameter(self) -> int:
        """Возвращает максимальное топологическое расстояние между двумя узлами."""
        if not self.is_arborescence():
            raise ValueError("Expected an arborescence")
        G = self.G.to_undirected(as_view=True)
        distances = nx.single_source_shortest_path_length(G, self.root)
        farthest = max(distances, key=distances.__getitem__)
        return max(nx.single_source_shortest_path_length(G, farthest).values())

    def get_statistics(self, include_reference: bool = False) -> dict[str, Any]:
        """Возвращает сводную статистику топологии, ветвей, мутаций и носителей."""
        if not self.is_arborescence():
            raise ValueError("Expected an arborescence")
        n_nodes, n_edges = self.G.number_of_nodes(), self.G.number_of_edges()
        degrees, depths = self.get_degree_distribution(), self.get_depth_distribution()
        lengths = self.get_branch_length_distribution(include_reference)
        mutations = self.get_mutation_count_distribution(include_reference) if self.mutations_are_branch_events else None
        direct, total = self.get_carrier_distribution("direct"), self.get_carrier_distribution("total")
        clades, polytomies = self.get_clade_size_distribution(), self.get_polytomies()
        n_stat_edges = sum(1 for _ in self._stat_edges(include_reference))
        n_lengths = sum(lengths.values())
        n_mutations = sum(mutations.values()) if mutations is not None else None
        total_length = sum(length * count for length, count in lengths.items())
        total_mutations = sum(size * count for size, count in mutations.items()) if mutations is not None else None
        return {
            "topology": {
                "n_nodes": n_nodes,
                "n_edges": n_edges,
                "root": self.root,
                "n_leaves": degrees.get(0, 0),
                "n_internal_nodes": n_nodes - degrees.get(0, 0),
                "n_unary_nodes": degrees.get(1, 0),
                "n_polytomies": len(polytomies),
                "max_degree": max(degrees),
                "max_depth": max(depths),
                "mean_depth": sum(depth * count for depth, count in depths.items()) / n_nodes,
                "diameter": self.get_diameter()
            },
            "branches": {
                "include_reference": include_reference,
                "n_edges": n_stat_edges,
                "n_known_lengths": n_lengths,
                "n_unknown_lengths": n_stat_edges - n_lengths,
                "total_known_length": total_length,
                "mean_length": total_length / n_lengths if n_lengths else None
            },
            "mutations": {
                "branch_events_confirmed": self.mutations_are_branch_events,
                "n_annotated_edges": n_mutations,
                "n_unknown_edges": n_stat_edges - n_mutations if n_mutations is not None else None,
                "total_events": total_mutations,
                "mean_per_annotated_edge": total_mutations / n_mutations if n_mutations else None
            },
            "samples": {
                "n_registered": len(self.registered_samples),
                "n_placed": len(self.sample_to_node),
                "n_unplaced": len(self.registered_samples - self.sample_to_node.keys()),
                "n_occupied_nodes": n_nodes - direct.get(0, 0)
            },
            "distributions": {
                "out_degree": degrees,
                "depth": depths,
                "branch_length": lengths,
                "mutation_count": mutations,
                "clade_size": clades,
                "direct_carriers": direct,
                "total_carriers": total
            },
            "polytomies": polytomies
        }
