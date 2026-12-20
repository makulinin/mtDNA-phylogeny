from __future__ import annotations

import networkx as nx
from Bio import Phylo
from Bio.Seq import Seq
from Bio import SeqIO
from pathlib import Path
from copy import deepcopy
from collections.abc import Hashable
import json
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from .graph import PhylogeneticGraph


def _tokenize(raw: str | None, source: str) -> list[str] | None:
    if raw is None:
        return None
    if source == "mitoLEAF":
        return raw.split()
    return [token.strip() for token in raw.split(",") if token.strip()]


def validate_reference_import(graph: PhylogeneticGraph, filepath: Path, source: str) -> dict:
    """Compare the full import against source IDs, directed edges and original annotations."""
    name_key, mutation_key = {"YFull": ("id", "snps"), "mitoLEAF": ("name", "HG")}[source]
    with filepath.open(encoding="utf-8") as stream:
        original = json.load(stream)
    nodes, edges, errors = set(), set(), []
    stack = [(None, original)]
    while stack:
        parent, record = stack.pop()
        node = record[name_key]
        if node in nodes:
            errors.append(f"Duplicate source node: {node}")
        nodes.add(node)
        if parent is not None:
            edges.add((parent, node))
        raw = record.get(mutation_key)
        if node not in graph.G:
            errors.append(f"Missing imported node: {node}")
        else:
            attrs = graph.nodes[node]
            source_attrs = attrs.get("source_attributes", {})
            if (attrs.get("HG") != raw or source_attrs.get(mutation_key) != raw
                    or (mutation_key in source_attrs) != (mutation_key in record)):
                errors.append(f"Raw annotation changed: {node}")
        imported = (graph.root_signature if parent is None else
                    graph.edges[parent, node].get("mutations") if graph.G.has_edge(parent, node) else None)
        if imported != _tokenize(raw, source):
            errors.append(f"Ordered mutation tokens changed: {parent} -> {node}")
        stack.extend((node, child) for child in record.get("children", ()))
    if original[name_key] != graph.root:
        errors.append("Root identifier changed")
    if nodes != set(graph.G.nodes):
        errors.append("Source/imported node sets differ")
    if edges != set(graph.G.edges):
        errors.append("Source/imported edge sets differ")
    return {"valid": not errors, "source_nodes": len(nodes), "source_edges": len(edges), "errors": errors}


class GraphImport:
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
            if raw is not None and not isinstance(raw, str):
                raise TypeError(f"Invalid mutation annotation for node {name!r}: {raw!r}")
            mutations = _tokenize(raw, source)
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
