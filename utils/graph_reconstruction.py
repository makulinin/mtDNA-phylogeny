"""Reconstruct and audit source trees in fixed rCRS coordinates."""

from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import asdict, dataclass, field
from itertools import pairwise
from typing import TYPE_CHECKING, Hashable

import networkx as nx

from .mutation_parser import IUPAC, Mutation, MutationKind as Kind, parse_mitoleaf, parse_yfull

if TYPE_CHECKING:
    from .graph import PhylogeneticGraph

Coordinate = int | tuple[int, int]
_SOURCE_PARSERS = {"YFull": parse_yfull, "mitoLEAF": parse_mitoleaf}
_YFULL_EXCLUSIONS = frozenset({(309, 1), (315, 1), *range(515, 523), 16182, 16183, (16193, 1), 16519})


@dataclass(frozen=True, slots=True)
class Site:
    """A state and the evidence available for that state."""

    status: str
    alleles: frozenset[str] = frozenset()


UNKNOWN = Site("unknown")
UNSUPPORTED = Site("unsupported")
ABSENT_INSERTION = Site("resolved", frozenset({"absent"}))
_SITES = {symbol: Site("resolved" if len(bases) == 1 else "ambiguous", bases)
          for symbol, bases in IUPAC.items()}
_SITES["-"] = Site("resolved", frozenset({"-"}))


@dataclass(slots=True)
class SparseState:
    """Overrides on rCRS, or on an unknown baseline after a coverage gap."""

    sites: dict[Coordinate, Site] = field(default_factory=dict)
    inherited_reference: bool = True
    insertion_absence_known: bool = True

    def at(self, coordinate: Coordinate, reference: str) -> Site:
        if coordinate in self.sites:
            return self.sites[coordinate]
        return self.baseline(coordinate, reference)

    def baseline(self, coordinate: Coordinate, reference: str) -> Site:
        if not self.inherited_reference:
            return UNKNOWN
        if isinstance(coordinate, tuple):
            return ABSENT_INSERTION if self.insertion_absence_known else UNKNOWN
        base = reference[coordinate - 1]
        return UNKNOWN if base == "N" else _SITES[base]

    def write(self, coordinate: Coordinate, site: Site, reference: str) -> None:
        if site == self.baseline(coordinate, reference):
            self.sites.pop(coordinate, None)
        else:
            self.sites[coordinate] = site

    def lose_coverage(self) -> None:
        self.inherited_reference = False
        self.sites.clear()

    def copy(self) -> SparseState:
        return SparseState(self.sites.copy(), self.inherited_reference, self.insertion_absence_known)


@dataclass(slots=True)
class RootResult:
    """Reconstructed root plus evidence and diagnostics in source order."""

    state: SparseState
    report: dict
    events: list[dict] | None
    issues: list[dict]


@dataclass(slots=True)
class ReferenceAudit:
    """Snapshots and reports for a single audit of the graph."""

    root: RootResult
    states: dict[Hashable, SparseState]
    metrics: dict
    issues: list[dict]
    recurrent: list[dict]
    back: list[dict]


def _issue(event: Mutation | None, reason: str, **detail: object) -> dict:
    return {"mutation": event.raw if event else None, "reason": reason, "detail": detail}


def _coordinate(event: Mutation) -> Coordinate | None:
    if event.insertion_index is not None:
        return event.position, event.insertion_index
    return event.position


def _footprint(event: Mutation, length: int) -> range | tuple[Coordinate, ...]:
    if event.position is None or not 1 <= event.position <= length:
        return ()
    if event.kind in (Kind.COMPLEX, Kind.DELETION) and event.ref:
        return range(event.position, min(length + 1, event.position + len(event.ref)))
    return (_coordinate(event),)


def _site_value(site: Site) -> dict:
    return {"status": site.status, "alleles": sorted(site.alleles)}


def _event_value(event: Mutation) -> dict:
    return {**asdict(event), "kind": event.kind.value}


def _apply(state: SparseState, event: Mutation, reference: str, source: str) -> tuple[dict, str | None]:
    """Apply one target state and report how much of its transition was established."""
    coord = _coordinate(event)
    footprint = _footprint(event, len(reference))
    result = _event_value(event)
    if event.position is not None and not footprint:
        return dict(result, status="invalid_coordinate"), "invalid_coordinate"
    if (event.kind in (Kind.UNKNOWN, Kind.COMPLEX, Kind.PREFIXED)
            or (source == "YFull" and event.kind == Kind.DELETION)):
        if footprint:
            for site in footprint:
                state.write(site, UNSUPPORTED, reference)
        else:
            state.lose_coverage()
        return dict(result, status="unsupported"), "unsupported"

    before = state.at(coord, reference)
    after = _SITES[event.alt.upper()]
    reason = None
    if event.kind == Kind.RCRS_RETURN and reference[event.position - 1] != event.alt:
        reason = "rcrs_target_mismatch"
    elif event.ref is not None and before.alleles and event.ref not in before.alleles:
        reason = "ancestral_state_mismatch"
    result.update(before=_site_value(before), after=_site_value(after))
    if reason is not None:
        state.write(coord, Site("conflict", before.alleles | after.alleles), reference)
        return dict(result, status="conflict"), reason

    if before.status == after.status == "resolved":
        if before == after:
            status, reason = "no_change", "no_change"
        else:
            status = "resolved"
    elif before.status == "ambiguous" or after.status == "ambiguous":
        status = "ambiguous_transition"
    else:
        status = "target_only"
    state.write(coord, after, reference)
    return dict(result, status=status), reason


def _state_value(state: SparseState) -> dict:
    return {
        "baseline": "rCRS" if state.inherited_reference else "unknown",
        "insertion_absence_known": state.inherited_reference and state.insertion_absence_known,
        "overrides": [{"coordinate": coordinate, **_site_value(site)} for coordinate, site in state.sites.items()],
    }


def reconstruct_root(graph: PhylogeneticGraph, reference: str, *, anchor: str = "H2a2a1") -> RootResult:
    """Build the root independently from each source's available evidence."""
    source = graph.G.graph["reference_source"]
    parser = _SOURCE_PARSERS[source]
    raw = graph.root_signature
    events = None if raw is None else [parser(token) for token in raw]
    state = SparseState(insertion_absence_known=source == "mitoLEAF")
    issues = []
    records = None if events is None else []
    if source == "mitoLEAF":
        report = {"method": "mitoLEAF_root_signature"}
        if events is None:
            state.lose_coverage()
            issues.append(_issue(None, "missing_root_annotation", event_index=None))
        for index, event in enumerate(events or (), 1):
            record, reason = _apply(state, event, reference, source)
            records.append(dict(record, event_index=index))
            if reason:
                issues.append(_issue(event, reason, event_index=index))
    else:
        report = {"method": "YFull_inverse_anchor_path", "anchor": anchor, "roundtrip": None}
        touched: set[int] = set()
        if anchor not in graph.G:
            state.lose_coverage()
            issues.append(_issue(None, "missing_anchor", event_index=None, anchor=anchor))
        else:
            path = graph.get_root_path(anchor)
            path_events = []
            blocked: set[int] = set()
            for parent, child in pairwise(path):
                tokens = graph.edges[parent, child].get("mutations")
                if tokens is None:
                    state.lose_coverage()
                    issues.append(_issue(None, "missing_anchor_edge", event_index=None, edge=[parent, child]))
                    continue
                for index, token in enumerate(tokens, 1):
                    event = parser(token)
                    path_events.append((parent, child, index, event))
                    if not (event.kind == Kind.SUBSTITUTION and 1 <= event.position <= len(reference)):
                        footprint = _footprint(event, len(reference))
                        blocked.update(coord for coord in footprint if isinstance(coord, int))
                        if event.position is None:
                            state.lose_coverage()
                        issues.append(_issue(event, "noninvertible_anchor_event", event_index=index, edge=[parent, child]))

            forward = [(u, v, i, e) for u, v, i, e in path_events
                       if e.kind == Kind.SUBSTITUTION and 1 <= e.position <= len(reference)]
            report.update(path=path, path_edges=len(path) - 1, path_events=len(path_events))
            if state.inherited_reference:
                # Unknown edges invalidate the anchor as a baseline for the entire path.
                for parent, child, index, event in reversed(forward):
                    pos = event.position
                    if pos in blocked:
                        continue
                    if state.at(pos, reference) != _SITES[event.alt]:
                        blocked.add(pos)
                        issues.append(_issue(event, "anchor_allele_mismatch", event_index=index, edge=[parent, child]))
                        state.write(pos, Site("conflict"), reference)
                    else:
                        touched.add(pos)
                        state.write(pos, _SITES[event.ref], reference)
                for pos in blocked:
                    if state.at(pos, reference).status != "conflict":
                        state.write(pos, UNSUPPORTED, reference)
                touched.difference_update(blocked)

                replay = state.copy()
                for _, _, _, event in forward:
                    if event.position in touched:
                        _apply(replay, event, reference, source)
                failed = sorted(pos for pos in touched if replay.at(pos, reference) != _SITES[reference[pos - 1]])
                report["checked_anchor_positions"] = len(touched)
                report["roundtrip"] = False if failed or any(
                    row["reason"] == "anchor_allele_mismatch" for row in issues
                ) else None if issues else True
                report["forward_mismatches"] = failed
                for pos in failed:
                    state.write(pos, Site("conflict"), reference)
                    issues.append(_issue(None, "anchor_forward_mismatch", event_index=None, position=pos))

        for coord in sorted(_YFULL_EXCLUSIONS, key=str):
            position = coord[0] if isinstance(coord, tuple) else coord
            if position <= len(reference) and coord not in touched and coord not in state.sites:
                state.write(coord, UNKNOWN, reference)
        for index, event in enumerate(events or (), 1):
            records.append(dict(_event_value(event), event_index=index, status="unresolved_root_annotation"))
            issues.append(_issue(event, "unresolved_yfull_root_annotation", event_index=index))
            footprint = _footprint(event, len(reference))
            if not footprint and event.position is None:
                # Preserve positions constrained by the independent anchor path.
                state.sites = {pos: state.at(pos, reference) for pos in sorted(touched)}
                state.inherited_reference = False
            for coord in footprint:
                if coord not in touched and state.at(coord, reference).status != "conflict":
                    state.write(coord, UNSUPPORTED, reference)

    report.update(state=_state_value(state), n_issues=len(issues),
                  n_snv_differences=sum(isinstance(pos, int) and site.status == "resolved"
                                        and site.alleles <= frozenset("ACGT")
                                        and reference[pos - 1] not in site.alleles
                                        for pos, site in state.sites.items()))
    return RootResult(state, report, records, issues)


def _site_counts(state: SparseState, reference: str, baseline_counts: Counter) -> Counter:
    counts = baseline_counts.copy() if state.inherited_reference else Counter(unknown=len(reference))
    for coord, site in state.sites.items():
        if isinstance(coord, int):
            counts[state.baseline(coord, reference).status] -= 1
            counts[site.status] += 1
    return counts


def _recurrent_rows(occurrences: dict, exits: dict) -> list[dict]:
    rows = []
    for mutation, edges in sorted(occurrences.items()):
        n_events = sum(edges.values())
        if n_events < 2:
            continue
        same_edge = n_events - len(edges)
        earliest_end = float("inf")
        latest_end = -1
        nested, independent = bool(same_edge), False
        for (u, v, start), count in edges.items():
            end = exits[v]
            nested |= start <= latest_end
            independent |= earliest_end < start
            earliest_end = min(earliest_end, end)
            latest_end = max(latest_end, end)
        rows.append({"mutation": mutation, "n_events": n_events, "n_edges": len(edges),
                     "n_same_edge_repeats": same_edge, "repeated_on_path": nested,
                     "independent_branches": independent,
                     "edges": [{"source": u, "target": v, "count": n} for (u, v, _), n in edges.items()]})
    return rows


def _record_snv(record: dict, parent: Hashable, node: Hashable, index: int, state: SparseState,
                reference: str, root: SparseState, history: dict, occurrences: dict,
                back: list, visit: int) -> None:
    pos = record["position"]
    origin, = record["before"]["alleles"]
    target, = record["after"]["alleles"]
    if origin not in "ACGT" or target not in "ACGT":
        history.pop(pos, None)
        return
    mutation = f"{origin}{pos}{target}"
    occurrences[mutation][parent, node, visit] += 1
    older = history.get(pos, ())
    restored = next((i for i in reversed(range(len(older))) if older[i][3] == target), None)
    rcrs = reference[pos - 1] == target
    mrca = root.at(pos, reference) == state.at(pos, reference)
    if restored is not None or rcrs or mrca:
        earlier = older[restored] if restored is not None else (None,) * 6
        back.append({"position": pos, "forward_source": earlier[0], "forward_target": earlier[1],
                     "forward_event_index": earlier[2], "forward_mutation": earlier[5],
                     "back_source": parent, "back_target": node, "back_event_index": index,
                     "back_mutation": mutation, "exact_inverse": restored == len(older) - 1,
                     "return_to_ancestor": restored is not None, "return_to_rcrs": rcrs, "return_to_mrca": mrca,
                     "intermediate_mutations": [event[5] for event in older[restored + 1:]] if restored is not None else []})
    history[pos] = older + ((parent, node, index, origin, target, mutation),)


def audit_reference(graph: PhylogeneticGraph, reference: str) -> ReferenceAudit:
    """Audit the original tree and attach portable coverage and event reports."""
    source = graph.G.graph["reference_source"]
    parser = _SOURCE_PARSERS[source]
    root = reconstruct_root(graph, reference)
    graph.G.graph["root_reconstruction"] = root.report
    graph.G.graph["normalized_root_events"] = root.events
    states = {graph.root: root.state}
    issues = [dict(row, source_node=None, target_node=graph.root) for row in root.issues]
    formats = Counter(r["kind"] for r in root.events or ())
    suffixes = Counter()
    event_statuses = Counter(r["status"] for r in root.events or ())
    span_counts = Counter()
    paths = Counter()
    annotations = Counter()
    baseline = Counter("unknown" if b == "N" else _SITES[b].status for b in reference)
    histories, partial = {}, {}
    occurrences = defaultdict(Counter)
    exits, back = {}, []
    visit = 0
    for parent, node, label in nx.dfs_labeled_edges(graph.G, source=graph.root):
        if label == "reverse":
            exits[node] = visit
            histories.pop(node, None)
            partial.pop(node, None)
            continue
        if label != "forward":
            continue
        visit += 1
        node_attrs = graph.nodes[node]
        is_service = bool(node_attrs.get("is_star") and graph.G.out_degree(node) == 0
                          and parent != node and graph.edges[parent, node].get("mutations") is None)
        if is_service:
            node_attrs.update(is_service=True, path_status="service")
            paths["service"] += 1
            continue
        is_root = parent == node
        state = root.state if is_root else states[parent].copy()
        history = {} if is_root else histories[parent].copy()
        inherited_issue = bool(root.issues) if is_root else partial[parent]
        inherited_issue |= any(site.status != "resolved" for site in state.sites.values())
        if not is_root:
            edge = graph.edges[parent, node]
            tokens = edge.get("mutations")
            normalized = None if tokens is None else []
            annotations["missing" if tokens is None else "present" if tokens else "empty"] += 1
            if tokens is None:
                state.lose_coverage()
                history.clear()
                inherited_issue = True
                issues.append(dict(_issue(None, "missing_annotation"), source_node=parent,
                                   target_node=node, event_index=None))
            for index, token in enumerate(tokens or (), 1):
                event = parser(token)
                record, reason = _apply(state, event, reference, source)
                normalized.append(dict(record, event_index=index))
                formats[event.kind.value] += 1
                if event.annotation and event.kind == Kind.SUBSTITUTION:
                    suffixes[event.annotation] += 1
                event_statuses[record["status"]] += 1
                inherited_issue |= record["status"] != "resolved"
                if reason:
                    issues.append(dict(_issue(event, reason, before=record.get("before"), after=record.get("after")),
                                       source_node=parent, target_node=node, event_index=index))
                if record["status"] == "resolved" and event.kind in (Kind.SUBSTITUTION, Kind.RCRS_RETURN) and not node_attrs.get("is_reference"):
                    _record_snv(record, parent, node, index, state, reference, root.state,
                                history, occurrences, back, visit)
                elif record["status"] == "unsupported" and event.position is None:
                    history.clear()
                else:
                    for coord in _footprint(event, len(reference)):
                        history.pop(coord, None)
            edge["normalized_events"] = normalized
        states[node], histories[node], partial[node] = state, history, inherited_issue
        counts = _site_counts(state, reference, baseline)
        span_counts.update(counts)
        status = "partial" if inherited_issue or counts["resolved"] != len(reference) else "complete"
        if not counts["resolved"] and not counts["ambiguous"]:
            status = "unresolved"
        paths[status] += 1
        node_attrs.update(is_service=False, path_status=status, base_state_counts=dict(+counts))
    recurrent = _recurrent_rows(occurrences, exits)
    metrics = {"paths": dict(paths), "base_states": dict(+span_counts), "annotations": dict(annotations),
               "mutation_formats": dict(formats), "substitution_suffixes": dict(suffixes),
               "event_statuses": dict(event_statuses), "n_issues": len(issues),
               "issue_reasons": dict(Counter(row["reason"] for row in issues)),
               "n_recurrent_substitutions": len(recurrent), "n_back_mutations": len(back)}
    return ReferenceAudit(root, states, metrics, issues, recurrent, back)
