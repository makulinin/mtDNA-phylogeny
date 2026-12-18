""" Utilities for working with graphs.
TODO: 
1) проверка адекватности атрибутов
2) унификация атрибутов mitoLEAF и YFull
3) Добавить вычисление расстояний в мутациях
"""

from __future__ import annotations

import networkx as nx
from Bio import Phylo
from pathlib import Path
from copy import deepcopy
from collections.abc import Hashable, Iterable, Iterator
import json
from numbers import Real
from math import isfinite

class PhylogeneticGraph:
    # Class attributes
    REQUIRED_NODE_ATTRIBUTES = (
        "HG",
        "profiles",
        "is_superhaplo",
        "is_phylo_superhaplo",
    )

    REQUIRED_EDGE_ATTRIBUTES = (
        "mutations",
        "verified",
    ) 
    
    def __init__(self, G: nx.DiGraph, reference: str = "rCRS"):
        self.G = G
        self.nodes = self.G.nodes
        self.edges = self.G.edges
        self.root = self.get_root()
        self.reference = reference
        self.root_signature = None #TODO
        
    @classmethod
    def from_mitoleaf(
        cls,
        filepath: str | Path,
    ) -> "PhylogeneticGraph":
        """
        Импортирует филогенетическое дерево mitoLEAF.
        """
        return cls._from_reference_json(
            filepath,
            source="mitoLEAF",
            name_key="name",
            mutations_key="HG",
        )


    @classmethod
    def from_yfull(
        cls,
        filepath: str | Path,
        include_star_nodes: bool = False,
    ) -> "PhylogeneticGraph":
        """
        Импортирует филогенетическое дерево YFull.

        Parameters
        ----------
        filepath : str | Path
            Путь к current_mtree.json.
        include_star_nodes : bool
            Сохранять терминальные узлы со звёздочкой.
        """
        return cls._from_reference_json(
            filepath,
            source="YFull",
            name_key="id",
            mutations_key="snps",
            include_star_nodes=include_star_nodes,
        )
        
    @classmethod
    def _from_reference_json(
        cls,
        filepath: str | Path,
        *,
        source: str,
        name_key: str,
        mutations_key: str,
        include_star_nodes: bool = True,
    ) -> "PhylogeneticGraph":
        """
        Преобразует вложенную структуру JSON
        в ориентированный филогенетический граф.
        """
        with open(filepath, encoding="utf-8") as f:
            root = json.load(f)
        graph = nx.DiGraph()
        graph.graph.update(
            source=str(filepath),
            reference_source=source,
            root=root[name_key],
            rooted=True,
        )
        stack = [(None, root)]
        while stack:
            parent, node = stack.pop()
            name = node[name_key]
            is_star = source == "YFull" and name.endswith("*")
            if is_star and not include_star_nodes:
                continue
            if name in graph:
                raise ValueError(f"Duplicate node: {name!r}")
            # Извлечение мутаций
            raw = node.get(mutations_key)
            if raw is None:
                mutations = []
            elif source == "mitoLEAF":
                mutations = raw.split()
            else:
                mutations = [
                    m.strip()
                    for m in raw.split(",")
                    if m.strip()
                ]
            # Сохранение дополнительных атрибутов
            extra = {
                k: v
                for k, v in node.items()
                if k not in {
                    name_key,
                    mutations_key,
                    "children",
                    "profiles",
                    "is_superhaplo",
                    "is_phylo_superhaplo",
                }
            }
            # Создание вершины
            graph.add_node(
                name,
                name=name,
                HG=raw,
                profiles=node.get("profiles") or [],
                is_superhaplo=(
                    node.get("is_superhaplo", False)
                    if source == "mitoLEAF" else None
                ),
                is_phylo_superhaplo=(
                    node.get("is_phylo_superhaplo", False)
                    if source == "mitoLEAF" else None
                ),
                is_star=is_star,
                **extra,
            )
            # Создание ребра
            if parent is not None:
                graph.add_edge(
                    parent,
                    name,
                    mutations=mutations,
                    verified=False,
                    branch_length=None,
                )
            else:
                graph.graph["root_mutations"] = mutations
            # Добавление потомков в стек
            for child in reversed(node.get("children", [])):
                stack.append((name, child))
        # Аннотирование терминальных вершин
        nx.set_node_attributes(
            graph,
            {
                n: graph.out_degree(n) == 0
                for n in graph
            },
            "is_leaf",
        )
        # Проверка структуры дерева
        if not nx.is_arborescence(graph):
            raise ValueError(
                "Imported graph is not an arborescence"
            )
        return cls(graph)
    
    @classmethod
    def from_newick(cls, filepath: str | Path) -> PhylogeneticGraph:
        tree = Phylo.read(str(filepath), "newick")
        graph = nx.DiGraph()

        graph.graph["source"] = str(filepath)
        graph.graph["root"] = 0
        graph.graph["rooted"] = tree.rooted
        graph.graph["root_branch_length"] = tree.root.branch_length

        stack = [(None, tree.root)]
        node_id = 0

        while stack:
            parent_id, clade = stack.pop()

            current_id = node_id
            node_id += 1

            graph.add_node(
                current_id,
                name=clade.name,
                is_leaf=clade.is_terminal(),
                confidence=clade.confidence,
                comment=clade.comment,
            )

            if parent_id is not None:
                graph.add_edge(
                    parent_id,
                    current_id,
                    branch_length=clade.branch_length,
                )

            for child in reversed(clade.clades):
                stack.append((current_id, child))

        return PhylogeneticGraph(graph)
    
    def add_node(
        self,
        node_name: Hashable,
        HG: str | None = None,
        profiles: list | None = None,
        is_superhaplo: bool = False,
        is_phylo_superhaplo: bool = False,
    ) -> None:
        if node_name in self.G:
            raise ValueError(f"Node {node_name!r} already exists")
        self.G.add_node(
            node_name,
            HG=HG,
            profiles=deepcopy(profiles) if profiles is not None else [],
            is_superhaplo=is_superhaplo,
            is_phylo_superhaplo=is_phylo_superhaplo,
        )
        
    def add_edge(
        self,
        start,
        end,
        mutations: list[str] | None = None,
        verified: bool = False,
    ) -> None:
        if self.G.has_edge(start, end):
            raise ValueError(f"Edge {start!r} -> {end!r} already exists")

        self.G.add_edge(
            start,
            end,
            mutations=list(mutations) if mutations is not None else [],
            verified=verified,
        )
        
    def remove_node(self, node_name) -> None:
        """
        Удаляет узел и всех его потомков.
        """
        if node_name not in self.G:
            raise nx.NodeNotFound(f"Node {node_name!r} not found")

        nodes_to_remove = nx.descendants(self.G, node_name)
        nodes_to_remove.add(node_name)

        self.G.remove_nodes_from(nodes_to_remove)

        if self.G.graph.get("root") in nodes_to_remove:
            self.G.graph["root"] = None
    
    def copy(self) -> "PhylogeneticGraph":
        """
        Создаёт независимую глубокую копию графа
        со всеми атрибутами вершин и рёбер.
        """
        return PhylogeneticGraph(deepcopy(self.G))
    
    # ============================================================
    # Graph validation
    # ============================================================

    def is_dag(self) -> bool:
        """Проверяет отсутствие ориентированных циклов."""
        return nx.is_directed_acyclic_graph(self.G)

    def is_connected(self) -> bool:
        """Проверяет слабую связность ориентированного графа."""
        return (
            len(self.G) > 0
            and nx.is_weakly_connected(self.G)
        )

    def is_arborescence(self) -> bool:
        """Проверяет, является ли граф ориентированным деревом."""
        return (
            len(self.G) > 0
            and nx.is_arborescence(self.G)
        )

    def find_roots(self) -> list:
        """Возвращает все вершины без родителей."""
        return [
            node
            for node, degree in self.G.in_degree()
            if degree == 0
        ]

    def find_cycles(self, limit: int = 100) -> list[list]:
        """Возвращает до limit простых ориентированных циклов."""
        from itertools import islice

        return list(
            islice(nx.simple_cycles(self.G), limit)
        )
        
    def find_multiple_parents(self) -> dict:
        """Возвращает вершины с несколькими родителями."""
        return {
            node: list(self.G.predecessors(node))
            for node, degree in self.G.in_degree()
            if degree > 1
        }
        
    def find_unreachable_nodes(self, root=None) -> set:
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

    def validate_path(self, path: list) -> bool:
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
        return all(
            self.G.has_edge(start, end)
            for start, end in zip(path, path[1:])
        )
        
    def validate_attributes(self) -> dict:
        """
        Проверяет наличие обязательных атрибутов
        вершин и рёбер.
        """
        missing_node_attributes = {}
        missing_edge_attributes = {}
        for node, data in self.G.nodes(data=True):
            missing = [
                attr
                for attr in self.REQUIRED_NODE_ATTRIBUTES
                if attr not in data
            ]
            if missing:
                missing_node_attributes[node] = missing
        for start, end, data in self.G.edges(data=True):
            missing = [
                attr
                for attr in self.REQUIRED_EDGE_ATTRIBUTES
                if attr not in data
            ]
            if missing:
                missing_edge_attributes[(start, end)] = missing
        return {
            "valid": (
                not missing_node_attributes
                and not missing_edge_attributes
            ),
            "missing_node_attributes": missing_node_attributes,
            "missing_edge_attributes": missing_edge_attributes,
        }
        
    def validate(self, check_attributes: bool = True) -> dict:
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
            report["errors"].append(
                f"Expected one root, found {len(roots)}"
            )
        else:
            root = roots[0]
            report["unreachable_nodes"] = list(
                self.find_unreachable_nodes(root)
            )
            stored_root = self.G.graph.get("root", root)
            report["root_consistent"] = stored_root == root
            if not report["root_consistent"]:
                report["errors"].append("Incorrect root metadata")
            if report["unreachable_nodes"]:
                report["errors"].append("Unreachable nodes detected")
        if report["multiple_parents"]:
            report["errors"].append(
                "Nodes with multiple parents detected"
            )
        if not report["is_arborescence"]:
            report["errors"].append(
                "Graph is not an arborescence"
            )
        if check_attributes:
            report["attributes"] = self.validate_attributes()

            if not report["attributes"]["valid"]:
                report["errors"].append(
                    "Required attributes are missing"
                )
        report["valid"] = not report["errors"]
        return report
    
    # ============================================================
    # Graph navigation
    # ============================================================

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
            raise ValueError(
                f"Expected one root, found {len(roots)}"
            )
        return roots[0]

    def get_parent(self, node: Hashable) -> Hashable | None:
        """Возвращает непосредственного предка."""
        self._require_node(node)
        parents = list(self.G.predecessors(node))
        if len(parents) > 1:
            raise ValueError(f"Node {node!r} has multiple parents")
        return parents[0] if parents else None

    def get_children(self, node: Hashable) -> list:
        """Возвращает непосредственных потомков."""
        self._require_node(node)
        return list(self.G.successors(node))

    def get_ancestors(self, node: Hashable) -> set:
        """Возвращает всех предков, исключая сам узел."""
        self._require_node(node)
        return nx.ancestors(self.G, node)

    def get_descendants(self, node: Hashable) -> set:
        """Возвращает всех потомков, исключая сам узел."""
        self._require_node(node)
        return nx.descendants(self.G, node)

    def get_leaves(self) -> list:
        """Возвращает терминальные вершины."""
        return [
            node
            for node, degree in self.G.out_degree()
            if degree == 0
        ]

    def get_internal_nodes(self) -> list:
        """Возвращает внутренние вершины, включая корень."""
        return [
            node
            for node, degree in self.G.out_degree()
            if degree > 0
        ]

    def get_siblings(self, node: Hashable) -> list:
        """Возвращает вершины с общим непосредственным предком."""
        parent = self.get_parent(node)
        if parent is None:
            return []
        return [
            sibling
            for sibling in self.G.successors(parent)
            if sibling != node
        ]

    def is_ancestor(self, u: Hashable, v: Hashable) -> bool:
        """Проверяет, является ли u строгим предком v."""
        self._require_node(u)
        self._require_node(v)
        if u == v:
            return False
        return u in self.get_ancestors(v)
    
    # ============================================================
    # Paths and topology
    # ============================================================

    def get_path(
        self,
        source: Hashable,
        target: Hashable,
    ) -> list:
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
        raise nx.NetworkXNoPath(
            f"No directed path from {source!r} to {target!r}"
        )


    def get_root_path(self, node: Hashable) -> list:
        """Возвращает путь от корня до вершины."""
        return self.get_path(self.get_root(), node)

    def get_depth(self, node: Hashable) -> int:
        """Возвращает расстояние от корня в ребрах."""
        return len(self.get_root_path(node)) - 1

    def get_height(self, node: Hashable) -> int:
        """Возвращает максимальное расстояние до листа."""
        self._require_node(node)
        distances = nx.single_source_shortest_path_length(
            self.G,
            node,
        )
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
    
    # ============================================================
    # Subtree operations
    # ============================================================

    def get_subtree(self, node: Hashable) -> "PhylogeneticGraph":
        """
        Возвращает независимое поддерево,
        корнем которого является заданная вершина.
        """
        self._require_node(node)
        nodes = self.get_descendants(node)
        nodes.add(node)
        subtree = deepcopy(
            self.G.subgraph(nodes).copy()
        )
        original_root = self.get_root()
        subtree.graph["root"] = node
        if node != original_root:
            parent = self.get_parent(node)
            subtree.graph["root_mutations"] = None
            subtree.graph["root_branch_length"] = None
            subtree.graph["incoming_edge"] = deepcopy(
                self.G.edges[parent, node]
            )
        return type(self)(subtree)
    
    def get_distance(
        self,
        u: Hashable,
        v: Hashable,
        weight: str | None = None,
    ) -> int | float:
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
            return (
                len(path_u)
                + len(path_v)
                - 2 * common_length
            )
        # Взвешенное расстояние
        distance = 0.0
        for path in (path_u, path_v):
            path = path[common_length - 1:]
            for start, end in zip(path, path[1:]):
                value = self.G.edges[start, end].get(weight)
                if (
                    not isinstance(value, Real)
                    or isinstance(value, bool)
                    or not isfinite(value)
                    or value < 0
                ):
                    raise ValueError(
                        f"Invalid weight {weight!r} "
                        f"on edge {start!r} -> {end!r}"
                    )
                distance += value
        return distance
    
    # ============================================================
    # Graph traversal
    # ============================================================

    def dfs(
        self,
        source: Hashable | None = None,
    ) -> Iterator[Hashable]:
        """Обход в глубину (DFS)."""
        if source is None:
            source = self.get_root()
        self._require_node(source)
        return nx.dfs_preorder_nodes(
            self.G,
            source=source,
        )

    def bfs(
        self,
        source: Hashable | None = None,
    ) -> Iterator[Hashable]:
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
    
