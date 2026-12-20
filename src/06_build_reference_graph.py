#!/usr/bin/env python3
"""Build, audit and compare YFull MTree and mitoLEAF reference graphs."""

from __future__ import annotations

import argparse
import csv
import json
import logging
import sys
import tempfile
import time
from collections import Counter
from pathlib import Path
from typing import Any, TYPE_CHECKING

if TYPE_CHECKING:
    from Bio.Seq import Seq

import yaml

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from utils.graph import PhylogeneticGraph
from utils.graph_comparison import compare_graphs, compare_states
from utils.graph_import import validate_reference_import
from utils.graph_reconstruction import audit_reference
from utils.mutation_parser import IUPAC
from utils.provenance import ExperimentRun

def load_config(path: Path) -> dict[str, Any]:
    """Resolve paths relative to the project root, not working directory."""
    with path.open(encoding='utf-8-sig') as stream:
        config = yaml.safe_load(stream)
    if not isinstance(config, dict) or not isinstance(config.get('build_reference_graph'), dict):
        raise ValueError('Missing build_reference_graph mapping in configuration')
    settings = dict(config['build_reference_graph'])
    root = path.resolve().parent.parent
    for name in ('yfull_dir', 'mitoleaf_dir', 'rcrs_fasta', 'output_dir', 'log_file'):
        value = settings.get(name)
        if not isinstance(value, str) or not value.strip():
            raise ValueError(f'Missing or invalid configured path: {name}')
        settings[name] = (root / value).resolve()
    provenance_dir = settings.get('provenance_dir', 'results/provenance')
    if not isinstance(provenance_dir, str) or not provenance_dir.strip():
        raise ValueError('Invalid configured path: provenance_dir')
    settings['provenance_dir'] = (root / provenance_dir).resolve()
    checksums = settings.get('provenance_checksums', False)
    if not isinstance(checksums, bool):
        raise ValueError('provenance_checksums must be a YAML boolean')
    settings['provenance_checksums'] = checksums
    return settings


def setup_logger(log_path: Path, verbose: bool) -> logging.Logger:
    logger = logging.getLogger('build_reference_graph')
    logger.setLevel(logging.DEBUG)
    logger.propagate = False
    for handler in logger.handlers[:]:
        handler.close()
        logger.removeHandler(handler)
    formatter = logging.Formatter('%(asctime)s | %(levelname)s | %(message)s')
    for handler, level in ((logging.FileHandler(log_path, encoding='utf-8'), logging.DEBUG),
                           (logging.StreamHandler(sys.stderr), logging.DEBUG if verbose else logging.INFO)):
        handler.setLevel(level)
        handler.setFormatter(formatter)
        logger.addHandler(handler)
    return logger


def json_safe(value: Any) -> Any:
    """Convert validation reports (including tuple edge keys) to JSON."""
    if isinstance(value, dict):
        return {str(k) if not isinstance(k, tuple) else json.dumps(k): json_safe(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [json_safe(v) for v in value]
    if isinstance(value, set):
        return [json_safe(v) for v in sorted(value, key=str)]
    if isinstance(value, Path):
        return str(value)
    return value


def write_json(path: Path, value: Any) -> None:
    with path.open('w', encoding='utf-8') as stream:
        json.dump(json_safe(value), stream, ensure_ascii=False, indent=2, allow_nan=False)
        stream.write('\n')


def write_tsv(path: Path, rows: list[dict[str, Any]], fields: list[str]) -> None:
    """Write an explicit header even when there are no records."""
    with path.open('w', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, delimiter='\t')
        writer.writeheader()
        for row in rows:
            writer.writerow({k: json.dumps(v, ensure_ascii=False) if isinstance(v, (list, dict, tuple)) else v
                             for k, v in row.items()})


def import_graph(filepath: Path, source: str, reference: Seq) -> PhylogeneticGraph:
    """Import without asserting unverified source mutation semantics."""
    kwargs = dict(reference='rCRS', reference_sequence=reference,
                  root_signature_is_reference_relative=False, mutations_are_branch_events=False)
    if source == 'YFull':
        return PhylogeneticGraph.from_yfull(filepath, include_star_nodes=True, **kwargs)
    if source == 'mitoLEAF':
        return PhylogeneticGraph.from_mitoleaf(filepath, **kwargs)
    raise ValueError(f'Unsupported source: {source}')


ISSUE_FIELDS = ['source_node', 'target_node', 'event_index', 'mutation', 'reason', 'detail']
RECURRENCE_FIELDS = ['mutation', 'n_events', 'n_edges', 'n_same_edge_repeats',
                     'repeated_on_path', 'independent_branches', 'edges']
BACK_FIELDS = ['position', 'forward_source', 'forward_target', 'forward_event_index', 'forward_mutation',
               'back_source', 'back_target', 'back_event_index', 'back_mutation', 'exact_inverse',
               'return_to_ancestor', 'return_to_rcrs', 'return_to_mrca', 'intermediate_mutations']
MAPPING_FIELDS = ['name_key', 'YFull_nodes', 'mitoLEAF_nodes', 'match_type', 'match_basis',
                  'sequence_status', 'n_comparable', 'n_equal', 'n_compatible', 'n_unknown',
                  'n_informative', 'n_differences', 'differences', 'YFull_shared_ancestor',
                  'mitoLEAF_shared_ancestor', 'topology_status', 'signature_candidate_count',
                  'signature_candidates', 'resolution']


def run(settings: dict[str, Any], logger: logging.Logger, experiment: ExperimentRun) -> int:
    """Build the reference graphs and write one isolated set of reports."""
    start = time.monotonic()
    checksums = settings['provenance_checksums']
    files = {'YFull': settings['yfull_dir'] / 'current_mtree.json',
             'mitoLEAF': settings['mitoleaf_dir'] / 'tree.json'}
    reference_path = settings['rcrs_fasta']
    experiment.add_input(reference_path, checksum=checksums)
    reference_seq = PhylogeneticGraph.load_reference_sequence(reference_path)
    reference = str(reference_seq)
    if len(reference) != 16569 or set(reference) - set(IUPAC):
        raise ValueError('Expected an rCRS FASTA with 16569 positions and an IUPAC DNA alphabet')
    with reference_path.open(encoding='utf-8-sig') as stream:
        fasta_header = stream.readline().strip()
    if 'NC_012920.1' not in fasta_header:
        logger.warning('FASTA header does not explicitly identify NC_012920.1; verify the reference')
    output_dir = Path(tempfile.mkdtemp(prefix='run_', dir=settings['output_dir']))
    logger.info('Run output: %s', output_dir)
    reports, graphs, audits = {}, {}, {}
    for source, filepath in files.items():
        directory = output_dir / source
        directory.mkdir()
        report = {'source': source, 'input': str(filepath)}
        reports[source] = report
        logger.info('Importing and checking %s: %s', source, filepath)
        try:
            experiment.add_input(filepath, checksum=checksums)
            graph = import_graph(filepath, source, reference_seq)
            report['import'] = validate_reference_import(graph, filepath, source)
            report['topology'] = graph.validate()
            if report['import']['valid'] and report['topology']['valid']:
                audit = audit_reference(graph, reference)
                report['mutation_paths'] = audit.metrics
                graph.to_json(directory / 'graph.json')
                graph.to_newick(directory / 'tree.nwk')
                write_tsv(directory / 'mutation_issues.tsv', audit.issues, ISSUE_FIELDS)
                write_tsv(directory / 'recurrent_mutations.tsv', audit.recurrent, RECURRENCE_FIELDS)
                write_tsv(directory / 'back_mutations.tsv', audit.back, BACK_FIELDS)
                graphs[source], audits[source] = graph, audit
        except Exception as exc:
            logger.exception('%s processing failed', source)
            report['error'] = {'type': type(exc).__name__, 'message': str(exc)}
        write_json(directory / 'validation.json', report)
        for path in sorted(directory.iterdir()):
            if path.is_file():
                experiment.add_output(path, checksum=checksums)
        logger.info('%s | import=%s | topology=%s | paths=%s', source,
                    report.get('import', {}).get('valid'), report.get('topology', {}).get('valid'),
                    report.get('mutation_paths', {}).get('paths'))
    comparison = {'status': 'not_checked'}
    root_report = {source: audit.root.report for source, audit in audits.items()}
    unknown_reference = [pos for pos, base in enumerate(reference, 1) if base == 'N']
    if len(audits) == 2:
        y_audit, m_audit = audits['YFull'], audits['mitoLEAF']
        root_comparison = compare_states(y_audit.root.state, m_audit.root.state, reference, details=True)
        root_report['comparison'] = root_comparison
        rows = compare_graphs(graphs['YFull'], graphs['mitoLEAF'], y_audit.states, m_audit.states, reference)
        mapping_path = output_dir / 'haplogroup_mapping.tsv'
        write_tsv(mapping_path, rows, MAPPING_FIELDS)
        experiment.add_output(mapping_path, checksum=checksums)
        comparison = {'status': 'completed', 'n_rows': len(rows),
                      'match_types': dict(Counter(row['match_type'] for row in rows)),
                      'sequence_statuses': dict(Counter(row['sequence_status'] for row in rows if 'sequence_status' in row)),
                      'topology_conflicts': sum(row.get('topology_status') == 'different' for row in rows),
                      'resolutions': dict(Counter(row['resolution'] for row in rows))}
    root_path = output_dir / 'root_reconstruction.json'
    write_json(root_path, root_report)
    experiment.add_output(root_path, checksum=checksums)
    complete = len(audits) == 2 and all(
        not audit.issues and set(audit.metrics['paths']) <= {'complete', 'service'} for audit in audits.values()
    )
    outcome = 'complete' if complete else 'partial' if audits else 'failed'
    reference_info = {'path': str(reference_path), 'header': fasta_header, 'length': len(reference),
                      'unknown_positions': unknown_reference}
    summary = {'outcome': outcome, 'reference': reference_info,
               'graphs': {source: {'import': report.get('import', {}).get('valid'),
                                   'topology': report.get('topology', {}).get('valid'),
                                   'mutation_paths': report.get('mutation_paths'), 'error': report.get('error')}
                          for source, report in reports.items()},
               'comparison': comparison, 'elapsed_seconds': time.monotonic() - start}
    summary_path = output_dir / 'summary.json'
    write_json(summary_path, summary)
    experiment.add_output(summary_path, checksum=checksums)
    experiment.add_metrics({'outcome': outcome, 'reference_length': len(reference),
                            'reference_unknown_positions': unknown_reference,
                            'comparison': comparison, 'elapsed_seconds': summary['elapsed_seconds'],
                            'graphs': {source: {'import': report.get('import'), 'topology': report.get('topology'),
                                                'mutation_paths': report.get('mutation_paths')}
                                       for source, report in summary['graphs'].items()}})
    logger.info('Finished | outcome=%s | summary=%s', outcome, summary_path)
    return {'complete': 0, 'partial': 1, 'failed': 2}[outcome]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', type=Path, default=ROOT / 'config/config.yaml')
    parser.add_argument('--verbose', action='store_true')
    args = parser.parse_args()
    try:
        settings = load_config(args.config)
        settings['output_dir'].mkdir(parents=True, exist_ok=True)
        settings['log_file'].parent.mkdir(parents=True, exist_ok=True)
        logger = setup_logger(settings['log_file'], args.verbose)
    except (OSError, ValueError, TypeError, yaml.YAMLError) as exc:
        parser.exit(2, f'Configuration/output error: {exc}\n')
    try:
        with ExperimentRun(name='build_reference_graph', project_root=ROOT, provenance_dir=settings['provenance_dir'],
                           parameters={**vars(args), **settings, 'normalization_rules': 'source-specific ordered tokens',
                                       'yfull_root_anchor': 'H2a2a1',
                                       'mitoleaf_root': 'rCRS-relative signature',
                                       'edge_order': 'as provided, parent to child',
                                       'unknown_scope': 'coordinate mask or unknown baseline',
                                       'yfull_indels': 'preserved as unresolved'},
                           description=__doc__, script_path=Path(__file__).resolve()) as experiment:
            logger.info('Provenance manifest: %s', experiment.manifest_path)
            for path in (args.config.resolve(), Path(__file__).resolve(), ROOT / 'utils/provenance.py',
                         ROOT / 'utils/mutation_parser.py', *sorted((ROOT / 'utils').glob('graph*.py'))):
                experiment.add_input(path, checksum=True)
            experiment.save()
            try:
                result = run(settings, logger, experiment)
            except Exception:
                experiment.add_metrics({'outcome': 'failed', 'exit_code': 2})
                raise
            experiment.add_metric('exit_code', result)
            if result == 2:
                raise RuntimeError('No reference graph completed processing; diagnostic files retained')
            return result
    except KeyboardInterrupt:
        logger.warning('Interrupted by user; output may be incomplete')
        return 130
    except Exception:
        logger.exception('Fatal processing error')
        return 2


if __name__ == '__main__':
    sys.exit(main())
