from __future__ import annotations

import networkx as nx
from Bio.Seq import Seq, MutableSeq
from itertools import pairwise
import re
from copy import deepcopy
from collections.abc import Hashable, Iterable
from typing import Any
from collections import Counter
from typing import Literal


class GraphMutations:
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

    def find_mutation_position(self, position: int) -> list[tuple[Hashable, Hashable, dict[str, Any]]]:
        """Возвращает копии рёбер с заменами в указанной позиции."""
        if not isinstance(position, int) or isinstance(position, bool) or position < 1:
            raise ValueError("Invalid position")
        return [(u, v, deepcopy(data)) for u, v, data in self.edges(data=True)
                if any(self.parse_mutation(m)[0] == position for m in (data.get("mutations") or []))]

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
