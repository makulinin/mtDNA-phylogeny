"""Методы экспорта для PhylogeneticGraph."""
from __future__ import annotations
from collections.abc import Hashable, Iterable, Mapping
from copy import deepcopy
from math import isfinite
from numbers import Integral, Real
from pathlib import Path
from typing import Any
import json
import networkx as nx
import pandas as pd
from Bio.Seq import Seq, MutableSeq


class GraphExport:
    @classmethod
    def _export_value(cls, value: Any) -> Any:
        """Преобразует поддерживаемые типы в значения JSON без неявного str()."""
        if value is None or isinstance(value, (str, bool)):
            return value
        if isinstance(value, Integral):
            return int(value)
        if isinstance(value, Real):
            if not isfinite(value):
                raise ValueError(f"Non-finite export value: {value!r}")
            return float(value)
        if isinstance(value, (Seq, MutableSeq, Path)):
            return str(value)
        if isinstance(value, Mapping):
            if any(not isinstance(key, str) for key in value):
                raise TypeError("Exported attribute mappings must have string keys")
            return {key: cls._export_value(item) for key, item in value.items()}
        if isinstance(value, (list, tuple)):
            return [cls._export_value(item) for item in value]
        if isinstance(value, (set, frozenset)):
            return sorted((cls._export_value(item) for item in value), key=lambda item: json.dumps(item, sort_keys=True, ensure_ascii=False))
        raise TypeError(f"Unsupported export type: {type(value).__name__}")

    @staticmethod
    def _export_node_id(node: Hashable) -> str | int:
        """Проверяет переносимость идентификатора узла."""
        if isinstance(node, str):
            return node
        if isinstance(node, Integral) and not isinstance(node, bool):
            return int(node)
        raise TypeError(f"Portable export requires string or integer node IDs: {node!r}")

    def _export_metadata(self) -> dict[str, Any]:
        """Собирает метаданные графа и состояние объекта."""
        metadata = dict(self.G.graph)
        metadata.update(root=self.root, reference=self.reference, root_mutations=self.root_signature,
                        root_sequence=self.root_sequence, reference_sequence=self.reference_sequence,
                        root_signature_is_reference_relative=self.root_signature_is_reference_relative,
                        mutations_are_branch_events=self.mutations_are_branch_events,
                        registered_samples=self.registered_samples)
        return self._export_value(metadata)

    def to_newick(self, filepath: str | Path | None = None, *, use_names: bool = False) -> str:
        """Возвращает Newick и при необходимости сохраняет его в файл."""
        if not self.is_arborescence():
            raise ValueError("Expected an arborescence")
        labels = {}
        for node, data in self.nodes(data=True):
            label = data.get("name") if use_names else node
            label = str(node if label is None or label == "" else label)
            if not label or any(char in label for char in "\r\n\x00"):
                raise ValueError(f"Invalid Newick label: {label!r}")
            labels[node] = "'" + label.replace("'", "''") + "'"
        if len(set(labels.values())) != len(labels):
            raise ValueError("Newick labels must be unique; use unique node IDs")
        tokens: list[str] = []
        stack: list[tuple[Hashable | str, bool]] = [(self.root, False)]
        while stack:
            item, literal = stack.pop()
            if literal:
                tokens.append(item)
                continue
            parent = self.get_parent(item)
            length = self.G.graph.get("root_branch_length") if parent is None else self.edges[parent, item].get("branch_length")
            if length is not None and (not isinstance(length, Real) or isinstance(length, bool) or not isfinite(length) or length < 0):
                raise ValueError(f"Invalid branch length at node {item!r}: {length!r}")
            suffix = labels[item] + (f":{float(length)!r}" if length is not None else "")
            children = self.get_children(item)
            if not children:
                tokens.append(suffix)
                continue
            tokens.append("(")
            stack.append((")" + suffix, True))
            for i in range(len(children) - 1, -1, -1):
                stack.append((children[i], False))
                if i > 0:
                    stack.append((",", True))
        newick = "".join(tokens) + ";"
        if filepath is not None:
            path = Path(filepath)
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(newick + "\n", encoding="utf-8")
        return newick

    def to_json(self, filepath: str | Path | None = None, *, indent: int | None = 2) -> dict[str, Any]:
        """Экспортирует граф в версионированный унифицированный формат JSON."""
        result = {"schema_version": 1, "directed": True, "graph": self._export_metadata(),
                  "nodes": [{"id": self._export_node_id(node), "attributes": self._export_value(data)} for node, data in self.nodes(data=True)],
                  "edges": [{"source": self._export_node_id(u), "target": self._export_node_id(v), "attributes": self._export_value(data)} for u, v, data in self.edges(data=True)],
                  "samples": [{"sample_id": sample_id, "node_id": self._export_node_id(node)} for sample_id, node in self.sample_to_node.items()]}
        if filepath is not None:
            path = Path(filepath)
            path.parent.mkdir(parents=True, exist_ok=True)
            with path.open("w", encoding="utf-8") as f:
                json.dump(result, f, ensure_ascii=False, allow_nan=False, indent=indent)
                f.write("\n")
        return result

    def to_graphml(self, filepath: str | Path) -> Path:
        """Сохраняет GraphML; исходные ID и значения атрибутов кодируются JSON."""
        def encode(value: Any) -> str:
            return json.dumps(value, ensure_ascii=True, allow_nan=False, separators=(",", ":"))
        G = nx.DiGraph(export_schema_version=1, export_metadata=encode(self._export_metadata()),
                       export_samples=encode([{"sample_id": s, "node_id": self._export_node_id(n)} for s, n in self.sample_to_node.items()]))
        ids = {node: f"n{i}" for i, node in enumerate(self.nodes)}
        for node, data in self.nodes(data=True):
            G.add_node(ids[node], node_id=encode(self._export_node_id(node)), **{f"attr_{key}": encode(value) for key, value in self._export_value(data).items()})
        for u, v, data in self.edges(data=True):
            G.add_edge(ids[u], ids[v], **{f"attr_{key}": encode(value) for key, value in self._export_value(data).items()})
        path = Path(filepath)
        path.parent.mkdir(parents=True, exist_ok=True)
        nx.write_graphml(G, path)
        return path

    @staticmethod
    def _export_table(rows: Iterable[tuple[dict[str, Any], dict[str, Any]]], columns: list[str]) -> pd.DataFrame:
        """Формирует независимую таблицу, не допуская коллизий имён столбцов."""
        records = []
        reserved = set(columns)
        extra = set()
        for identifiers, data in rows:
            if any(not isinstance(key, str) for key in data):
                raise TypeError("Table attributes must have string keys")
            if reserved.intersection(data):
                raise ValueError(f"Reserved table columns: {reserved.intersection(data)!r}")
            extra.update(data)
            records.append({**identifiers, **deepcopy(data)})
        return pd.DataFrame(records, columns=columns + sorted(extra), dtype=object)

    def to_nodes_dataframe(self) -> pd.DataFrame:
        """Возвращает по одной строке на узел с его атрибутами."""
        return self._export_table((({"node_id": node}, data) for node, data in self.nodes(data=True)), ["node_id"])

    def to_edges_dataframe(self) -> pd.DataFrame:
        """Возвращает по одной строке на ориентированное ребро с атрибутами."""
        return self._export_table((({"source": u, "target": v}, data) for u, v, data in self.edges(data=True)), ["source", "target"])

    def to_samples_dataframe(self) -> pd.DataFrame:
        """Возвращает по одной строке на размещённый образец."""
        return pd.DataFrame(self.sample_to_node.items(), columns=["sample_id", "node_id"], dtype=object)

    def to_tsv(self, output_dir: str | Path) -> dict[str, Path]:
        """Сохраняет три таблицы TSV; сложные значения кодируются JSON."""
        def encode(value: Any) -> Any:
            if value is None:
                return "null"
            if isinstance(value, Real) and not isinstance(value, bool) and value != value:
                return ""  # Пропущенная ячейка DataFrame.
            value = self._export_value(value)
            return json.dumps(value, ensure_ascii=False, allow_nan=False) if isinstance(value, (list, dict, bool)) else value
        tables = {"nodes": self.to_nodes_dataframe(), "edges": self.to_edges_dataframe(), "samples": self.to_samples_dataframe()}
        directory = Path(output_dir)
        directory.mkdir(parents=True, exist_ok=True)
        paths = {name: directory / f"{name}.tsv" for name in tables}
        for name, table in tables.items():
            table.map(encode).to_csv(paths[name], sep="\t", index=False, encoding="utf-8")
        return paths

    def to_networkx(self, *, copy: bool = True) -> nx.DiGraph:
        """Возвращает глубокую копию графа или исходный изменяемый объект."""
        return deepcopy(self.G) if copy else self.G
