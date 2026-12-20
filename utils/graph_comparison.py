"""Compare partially reconstructed states and topology across reference trees."""

from __future__ import annotations

from collections import Counter, defaultdict
from itertools import chain, islice
from typing import TYPE_CHECKING, Hashable

from .graph_reconstruction import SparseState, Site, _site_value
from .mutation_parser import IUPAC

if TYPE_CHECKING:
    from .graph import PhylogeneticGraph


def _position_status(left: Site, right: Site) -> str:
    if {left.status, right.status} - {"resolved", "ambiguous"}:
        return "unavailable"
    if not left.alleles & right.alleles:
        return "different"
    if left == right and left.status == "resolved":
        return "equal"
    return "compatible"


def compare_states(y: SparseState, m: SparseState, reference: str, *, details: bool = False,
                   baseline_counts: Counter | None = None) -> dict:
    """Compare snapshot evidence without expanding both genomes position by position."""
    if y.inherited_reference and m.inherited_reference:
        if baseline_counts is None:
            baseline_counts = _reference_comparison_counts(reference)
        counts = baseline_counts.copy()
    else:
        counts = Counter(unavailable=len(reference))
    differences, positions = [], []
    informative = 0
    for pos in sorted(y.sites.keys() | m.sites.keys(), key=_coordinate_key):
        baseline = _position_status(y.baseline(pos, reference), m.baseline(pos, reference))
        if isinstance(pos, int):
            counts[baseline] -= 1
        left, right = y.at(pos, reference), m.at(pos, reference)
        status = _position_status(left, right)
        counts[status] += 1
        informative += status != "unavailable" and (
            left != y.baseline(pos, reference) or right != m.baseline(pos, reference)
        )
        if details or status == "different":
            row = {"coordinate": pos, "status": status, "YFull": _site_value(left), "mitoLEAF": _site_value(right)}
            if details:
                positions.append(row)
            if status == "different":
                differences.append(row)
    if counts["different"]:
        status = "different"
    elif not counts["unavailable"] and not counts["compatible"]:
        status = "equal"
    elif informative:
        status = "compatible"
    else:
        status = "insufficient"
    result = {"sequence_status": status, "n_equal": counts["equal"], "n_compatible": counts["compatible"],
              "n_comparable": counts["equal"] + counts["compatible"] + counts["different"],
              "n_unknown": counts["unavailable"], "n_differences": counts["different"],
              "n_informative": informative, "differences": differences}
    if details:
        result["positions"] = positions
    return result


def _reference_comparison_counts(reference: str) -> Counter:
    return Counter("unavailable" if base == "N" else "equal" if len(IUPAC[base]) == 1
                   else "compatible" for base in reference)


def _coordinate_key(coordinate: int | tuple[int, int]) -> tuple[int, int]:
    return coordinate if isinstance(coordinate, tuple) else (coordinate, 0)


def _name_index(graph: PhylogeneticGraph, states: dict) -> dict[str, list[str]]:
    index = defaultdict(list)
    for node, data in graph.nodes(data=True):
        if node in states and not data.get("is_reference") and not data.get("is_service"):
            index[str(data.get("name") or node).strip().casefold()].append(node)
    return index


def _nearest_shared(graph: PhylogeneticGraph, shared: dict) -> dict:
    ancestors = {}
    for node in graph.topological_sort():
        parent = graph.get_parent(node)
        ancestors[node] = None if parent is None else shared.get(parent, ancestors[parent])
    return ancestors


def _signature(state: SparseState, reference: str) -> tuple:
    """Index observed singleton SNV differences for candidate retrieval."""
    return tuple(sorted((pos, next(iter(site.alleles))) for pos, site in state.sites.items()
                        if isinstance(pos, int) and site.status == "resolved" and site.alleles <= frozenset("ACGT")
                        and reference[pos - 1] not in site.alleles))


def compare_graphs(y: PhylogeneticGraph, m: PhylogeneticGraph,
                   y_states: dict[Hashable, SparseState], m_states: dict[Hashable, SparseState],
                   reference: str) -> list[dict]:
    """Map unique names, compare coverage, and retrieve signature candidates."""
    yi, mi = _name_index(y, y_states), _name_index(m, m_states)
    shared = {key for key in yi.keys() & mi.keys() if len(yi[key]) == len(mi[key]) == 1}
    ya = _nearest_shared(y, {yi[key][0]: key for key in shared})
    ma = _nearest_shared(m, {mi[key][0]: key for key in shared})
    baseline = _reference_comparison_counts(reference)
    indices = []
    for index, states, nearest in ((yi, y_states, ya), (mi, m_states, ma)):
        signatures, buckets = {}, defaultdict(list)
        nearby = defaultdict(list)
        for nodes in index.values():
            for node in nodes:
                signature = _signature(states[node], reference)
                if signature:
                    signatures[node] = signature
                    buckets[signature].append(node)
                    nearby[signature, nearest[node]].append(node)
        for nodes in chain(buckets.values(), nearby.values()):
            nodes.sort()
        indices.append((signatures, buckets, nearby))
    rows = []
    for key in sorted(yi.keys() | mi.keys()):
        yn, mn = yi.get(key, []), mi.get(key, [])
        row = {"name_key": key, "YFull_nodes": yn, "mitoLEAF_nodes": mn}
        if key in shared:
            y_node, m_node = yn[0], mn[0]
            sequence = compare_states(y_states[y_node], m_states[m_node], reference, baseline_counts=baseline)
            y_ancestor, m_ancestor = ya[y_node], ma[m_node]
            topology = "different" if y_ancestor != m_ancestor else "equal" if y_ancestor else "no_shared_ancestor"
            exact = y.nodes[y_node].get("name", y_node) == m.nodes[m_node].get("name", m_node)
            row.update(sequence, match_type="unique_name", match_basis="exact" if exact else "normalized",
                       YFull_shared_ancestor=yi[y_ancestor][0] if y_ancestor else None,
                       mitoLEAF_shared_ancestor=mi[m_ancestor][0] if m_ancestor else None,
                       topology_status=topology)
            row["resolution"] = ("review_conflict" if "different" in (topology, sequence["sequence_status"])
                                 else "candidate_agreement" if sequence["sequence_status"] == "equal"
                                 else "review_incomplete")
        elif len(yn) > 1 or len(mn) > 1:
            row.update(match_type="ambiguous_name", resolution="manual_review")
        else:
            left_side = 0 if yn else 1
            node = (yn or mn)[0]
            signature = indices[left_side][0].get(node)
            candidates = indices[1 - left_side][1].get(signature, ())
            nearest, opposite = (ya, ma) if yn else (ma, ya)
            preferred = indices[1 - left_side][2].get((signature, nearest[node]), ())
            ordered = islice(chain(preferred, (x for x in candidates if nearest[node] != opposite[x])), 20)
            row.update(match_type="YFull_only" if yn else "mitoLEAF_only",
                       signature_candidate_count=len(candidates), signature_candidates=list(ordered),
                       resolution="review_signature_candidates" if candidates else "no_indexed_candidate")
        rows.append(row)
    return rows
