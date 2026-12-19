from __future__ import annotations

from collections.abc import Hashable, Iterable
from typing import Any


class GraphSamples:
    # Working with samples

    def assign_sample(self, sample_id: str, node: Hashable) -> None:
        """Назначает образец узлу. При повторном назначении перемещает образец."""
        self._require_node(node)
        if self.sample_to_node.get(sample_id) == node:
            return
        self.remove_sample(sample_id)
        self.nodes[node].setdefault("assigned_samples", set()).add(sample_id)
        self.sample_to_node[sample_id] = node
        self.registered_samples.add(sample_id)

    def remove_sample(self, sample_id: str) -> bool:
        """Удаляет назначение образца. Возвращает False, если образец не назначен."""
        if sample_id not in self.sample_to_node:
            return False
        node = self.sample_to_node[sample_id]
        self.nodes[node]["assigned_samples"].remove(sample_id)
        del self.sample_to_node[sample_id]
        return True

    def get_sample_node(self, sample_id: str) -> Hashable | None:
        """Возвращает узел размещения образца или None при отсутствии назначения."""
        return self.sample_to_node.get(sample_id)

    def get_node_samples(self, node: Hashable) -> set[str]:
        """Возвращает копию множества непосредственно размещённых образцов."""
        self._require_node(node)
        return self.nodes[node].get("assigned_samples", set()).copy()

    def get_subtree_samples(self, node: Hashable) -> set[str]:
        """Возвращает множество образцов, размещённых в узле и всех его потомках."""
        self._require_node(node)
        samples = self.get_node_samples(node)
        for descendant in self.get_descendants(node):
            samples.update(self.nodes[descendant].get("assigned_samples", set()))
        return samples

    def get_direct_count(self, node: Hashable) -> int:
        """Возвращает количество непосредственно размещённых в узле образцов."""
        self._require_node(node)
        return len(self.nodes[node].get("assigned_samples", set()))

    def get_total_count(self, node: Hashable) -> int:
        """Возвращает суммарное количество образцов в поддереве."""
        return self.get_direct_count(node) + sum(self.get_direct_count(descendant) for descendant in self.get_descendants(node))

    def register_samples(self, sample_ids: Iterable[str]) -> None:
        """Регистрирует образцы без назначения филогенетическим узлам."""
        self.registered_samples.update(sample_ids)

    def calculate_carrier_counts(self) -> dict[Hashable, dict[str, int]]:
        """Рассчитывает и сохраняет прямое и суммарное число носителей для всех узлов."""
        if not self.is_arborescence():
            raise ValueError("Expected an arborescence")
        counts = {}
        for node in reversed(list(self.topological_sort())):
            direct_count = self.get_direct_count(node)
            total_count = direct_count + sum(counts[child]["total_count"] for child in self.get_children(node))
            counts[node] = {"direct_count": direct_count, "total_count": total_count}
            self.nodes[node].update(counts[node])
        return counts

    def get_unplaced_samples(self) -> set[str]:
        """Возвращает зарегистрированные образцы, не назначенные ни одному узлу."""
        return self.registered_samples.difference(self.sample_to_node)\

    def validate_assignments(self) -> dict[str, Any]:
        """Проверяет уникальность, корректность и согласованность назначений образцов."""
        sample_nodes: dict[str, list[Hashable]] = {}
        invalid_attributes = []
        for node, data in self.nodes(data=True):
            samples = data.get("assigned_samples", set())
            if not isinstance(samples, set) or any(not isinstance(s, str) or not s.strip() for s in samples):
                invalid_attributes.append(node)
                continue
            for sample_id in samples:
                sample_nodes.setdefault(sample_id, []).append(node)

        duplicates = {s: nodes for s, nodes in sample_nodes.items() if len(nodes) > 1}
        missing_nodes = {s: node for s, node in self.sample_to_node.items() if node not in self.G}
        missing_assignments = set(sample_nodes) - self.sample_to_node.keys()
        orphan_assignments = set(self.sample_to_node) - sample_nodes.keys()
        inconsistent_assignments = {s: {"indexed_node": node, "actual_nodes": sample_nodes[s]}
                                    for s, node in self.sample_to_node.items()
                                    if s in sample_nodes and sample_nodes[s] != [node]}
        unregistered_samples = (set(sample_nodes) | self.sample_to_node.keys()) - self.registered_samples

        report = {"duplicates": duplicates, "missing_nodes": missing_nodes,
                "missing_assignments": missing_assignments, "orphan_assignments": orphan_assignments,
                "inconsistent_assignments": inconsistent_assignments, "unregistered_samples": unregistered_samples,
                "invalid_attributes": invalid_attributes}
        report["valid"] = not any(report.values())
        report["n_registered"] = len(self.registered_samples)
        report["n_placed"] = len(self.sample_to_node)
        report["n_unplaced"] = len(self.get_unplaced_samples())
        return report
