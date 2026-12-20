#!/usr/bin/env python3
"""Merge per-sample mitochondrial variants, heteroplasmy and annotations."""
import argparse
import csv
import json
import logging
import sys
import time
from pathlib import Path
from typing import Any

import pandas as pd
import yaml

SamplePaths = dict[str, Path]
Statistics = dict[str, Any]
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from utils.provenance import ExperimentRun

KEY = ['sample_id', 'chrom', 'pos', 'ref', 'alt']
SITE = KEY[:-1]
SPECS = {
    'variant': (
        'variants',
        '.pysamstats.variants.txt',
        {
            'CHROM': 'chrom',
            'POS': 'pos',
            'REF': 'ref',
            'ALT': 'alt',
            'PERCENTREF': 'ref_percent',
            'PERCENTALT': 'alt_percent',
            'DEPTH': 'depth'
        }
    ),
    'het': (
        'variants',
        '.pysamstats.heteroplasmy.txt',
        {
            'CHROM': 'chrom',
            'POS': 'pos',
            'REF': 'ref',
            'PERCENTREF': 'het_ref_percent',
            'MAJORALLELE': 'major_allele',
            'MAJORALLELEPERCENT': 'major_percent',
            'MINORALLELE': 'minor_allele',
            'MINORALLELEPERCENT': 'minor_percent'
        }
    ),
    'annotation': (
        'haplogroups',
        '.haplogroup.txt',
        {'query': 'chrom', 'tpos': 'pos', 'tnt': 'ref', 'qnt': 'alt'}
    )
}
NUM = [
    'ref_percent',
    'alt_percent',
    'depth',
    'het_ref_percent',
    'major_percent',
    'minor_percent',
    'gb_cnt',
    'gb_perc',
    'hap_cnt',
    'hap_perc'
]


class IncompleteMergeError(Exception):
    """Signal sample-level errors after writing available results."""


def read_table(path: Path | None, kind: str, sample: str) -> pd.DataFrame:
    """Read a source table and reject ambiguous keys or malformed values.

    Missing files produce an empty schema so outer joins preserve other sources.
    """
    mapping = SPECS[kind][2]
    if path is None or path.stat().st_size == 0:
        table = pd.DataFrame(columns=list(mapping.values()))
    else:
        table = pd.read_csv(path, sep='\t', dtype=str, keep_default_na=False, encoding='utf-8-sig')
        table.columns = table.columns.str.strip()
        missing = set(mapping) - set(table.columns)
        if missing:
            raise ValueError(f'{path}: missing columns {sorted(missing)}')
        table = table.rename(columns=mapping).replace('^\\s*$', pd.NA, regex=True)
    table['sample_id'] = sample
    table['pos'] = pd.to_numeric(table['pos'], errors='raise').astype('Int64')
    table['chrom'] = table['chrom'].str.strip().replace({
        'MT': 'chrM',
        'M': 'chrM',
        'chrMT': 'chrM'
    }) if len(table) else table['chrom']
    for column in ['ref', 'alt', 'major_allele', 'minor_allele']:
        if column in table:
            table[column] = table[column].astype('string').str.strip().str.upper()
            table[column] = table[column].replace({
                'INSERTIONS': '<INS_UNRESOLVED>',
                'DELETIONS': '<DEL_UNRESOLVED>'
            })
    for column in NUM:
        if column in table:
            table[column] = pd.to_numeric(table[column], errors='raise')
    key_columns = SITE if kind == 'het' else KEY
    if table[key_columns].isna().any().any():
        raise ValueError(f'{path}: missing key values')
    table = table.drop_duplicates()
    if table.duplicated(key_columns).any():
        raise ValueError(f'{path}: conflicting duplicate keys')
    return table


def label(table: pd.DataFrame, column: str) -> Any:
    """Extract a unique sample label rather than silently choosing a conflict."""
    if column not in table:
        return pd.NA
    values = table[column].dropna().unique()
    if len(values) > 1:
        raise ValueError(f'Conflicting sample labels: {column}: {values}')
    return values[0] if len(values) else pd.NA


def extract_mutations(annotations: pd.DataFrame) -> list[str]:
    """Extract unique annotated mutations sorted by genomic position."""
    annotations = annotations.sort_values(['pos', 'ref', 'alt'])
    return (annotations['ref'] + annotations['pos'].astype(str) + annotations['alt']).drop_duplicates().tolist()


def merge_sample(
    sample: str,
    paths: SamplePaths,
    tolerance: float
) -> tuple[pd.DataFrame, Statistics]:
    """Merge one sample using allele-level keys and retain QC discrepancies."""
    variants = read_table(paths.get('variant'), 'variant', sample)
    heteroplasmy = read_table(paths.get('het'), 'het', sample)
    annotations = read_table(paths.get('annotation'), 'annotation', sample)
    labels = {column: label(annotations, column) for column in [
        'haplogroup',
        'verbose_haplogroup'
    ]}
    # Only explicit non-reference alleles can be counted as observations.
    parts = []
    for allele, frequency in [
        ('major_allele', 'major_percent'),
        ('minor_allele', 'minor_percent')
    ]:
        allele_records = heteroplasmy.loc[
            heteroplasmy[allele].notna() & heteroplasmy[allele].ne(heteroplasmy['ref']),
            SITE + [allele, frequency]
        ].copy()
        parts.append(allele_records.rename(columns={allele: 'alt', frequency: 'het_alt_percent'}))
    heteroplasmy_alleles = pd.concat(parts, ignore_index=True).drop_duplicates()
    if heteroplasmy_alleles.duplicated(KEY).any():
        raise ValueError('Conflicting heteroplasmy allele frequencies')
    variants['is_variant'] = True
    heteroplasmy_alleles['in_heteroplasmy_alleles'] = True
    annotations['is_annotated'] = True
    # Outer joins keep source-specific records; validation prevents row inflation.
    merged = variants.merge(heteroplasmy_alleles, on=KEY, how='outer', validate='one_to_one')
    merged = merged.merge(
        annotations.drop(columns=list(labels), errors='ignore'),
        on=KEY,
        how='outer',
        validate='one_to_one'
    )
    heteroplasmy['is_heteroplasmic'] = True
    merged = merged.merge(heteroplasmy, on=SITE, how='left', validate='many_to_one')
    for column in ['is_variant', 'in_heteroplasmy_alleles', 'is_annotated', 'is_heteroplasmic']:
        merged[column] = merged[column].eq(True)
    for column, value in labels.items():
        merged[column] = value
    merged['is_observed'] = merged['is_variant'] | merged['in_heteroplasmy_alleles']
    for column, heteroplasmy_column in [
        ('ref_percent', 'het_ref_percent'),
        ('alt_percent', 'het_alt_percent')
    ]:
        merged[column + '_mismatch'] = (merged[column] - merged[heteroplasmy_column]).abs().gt(tolerance).fillna(False)
        merged[column] = merged[column].combine_first(merged[heteroplasmy_column])
    merged['other_percent'] = (100 - merged['major_percent'] - merged['minor_percent']).where(merged['is_heteroplasmic'])
    merged['ref_mismatch'] = merged.groupby(['chrom', 'pos'])['ref'].transform('nunique').gt(1)
    merged['frequency_mismatch'] = merged['ref_percent_mismatch'] | merged['alt_percent_mismatch']
    merged['invalid_frequency'] = False
    for column in [
        'ref_percent',
        'alt_percent',
        'major_percent',
        'minor_percent',
        'het_ref_percent',
        'het_alt_percent'
    ]:
        merged['invalid_frequency'] |= (merged[column].lt(0) | merged[column].gt(100)).fillna(False)
    merged['invalid_frequency'] |= (merged['ref_percent'] + merged['alt_percent']).gt(100 + tolerance).fillna(False) | merged['other_percent'].lt(-tolerance).fillna(False)
    flags = {
        'MISSING_DEPTH': merged['depth'].isna(),
        'MISSING_ANNOTATION': ~merged['is_annotated'],
        'REF_MISMATCH': merged['ref_mismatch'],
        'FREQUENCY_MISMATCH': merged['frequency_mismatch'],
        'INVALID_FREQUENCY': merged['invalid_frequency'],
        'UNRESOLVED_INDEL': merged['alt'].isin(['<INS_UNRESOLVED>', '<DEL_UNRESOLVED>']),
        'ANNOTATION_ONLY': ~merged['is_observed']
    }
    # Vectorized assignment avoids repeated scalar DataFrame indexing.
    merged['qc_flags'] = ''
    for flag, mask in flags.items():
        merged.loc[mask, 'qc_flags'] += flag + ';'
    merged['qc_flags'] = merged['qc_flags'].str.rstrip(';')
    merged['mutation'] = merged['ref'] + merged['pos'].astype(str) + merged['alt']
    summary = {
        'sample_id': sample,
        **labels,
        'mutations': extract_mutations(annotations) if paths.get('annotation') and paths['annotation'].stat().st_size else None,
        'n_variants': len(variants) if paths.get('variant') else pd.NA,
        'n_heteroplasmies': len(heteroplasmy) if paths.get('het') else pd.NA,
        'n_annotated': len(annotations) if paths.get('annotation') else pd.NA,
        'n_merged': len(merged),
        'n_het_sites_without_alt': len(heteroplasmy) - len(heteroplasmy_alleles[SITE].drop_duplicates()),
        'n_frequency_mismatches': int(merged['frequency_mismatch'].sum()),
        'n_ref_mismatches': int(merged['ref_mismatch'].sum()),
        **{f'has_{k}_file': k in paths for k in SPECS}
    }
    summary.update(table_stats(merged))
    return (merged, summary)


def table_stats(table: pd.DataFrame) -> Statistics:
    """Count allele records and distinct sites separately; missing is not zero."""
    observed = table.loc[table['is_observed']]
    heteroplasmic = table.loc[table['is_heteroplasmic']]
    # A multi-allelic site must not contribute several times to depth statistics.
    depth_values = table.loc[
        table['is_variant'],
        SITE + ['depth']
    ].drop_duplicates(SITE)['depth'].dropna()
    minor_frequencies = heteroplasmic[SITE + ['minor_percent']].drop_duplicates(SITE)['minor_percent'].dropna()
    alt_frequencies = observed['alt_percent'].dropna()
    stats = {
        'n_rows': len(table),
        'n_observed_alleles': len(observed),
        'n_observed_sites': len(observed[SITE].drop_duplicates()),
        'n_het_sites_in_master': len(heteroplasmic[SITE].drop_duplicates()),
        'n_het_alleles': int(table['in_heteroplasmy_alleles'].sum()),
        'n_annotation_only': int((~table['is_observed']).sum()),
        'n_observed_annotated': int(observed['is_annotated'].sum()),
        'n_missing_annotation': int((~observed['is_annotated']).sum()),
        'n_missing_depth': int(observed['depth'].isna().sum()),
        'n_invalid_frequency': int(table['invalid_frequency'].sum()),
        'n_frequency_mismatches': int(table['frequency_mismatch'].sum()),
        'n_ref_mismatches': int(table['ref_mismatch'].sum()),
        'n_unresolved_indels': int(table['alt'].isin([
            '<INS_UNRESOLVED>',
            '<DEL_UNRESOLVED>'
        ]).sum()),
        'n_snv': int((observed['ref'].isin(list('ACGT')) & observed['alt'].isin(list('ACGT')) & observed['ref'].ne(observed['alt'])).sum()),
        'n_alt_ge_95': int(alt_frequencies.ge(95).sum()),
        'n_depth_sites': len(depth_values),
        'n_minor_frequency_sites': len(minor_frequencies),
        'n_alt_frequency_records': len(alt_frequencies)
    }
    for name, values in [
        ('depth', depth_values),
        ('minor_percent', minor_frequencies),
        ('alt_percent', alt_frequencies)
    ]:
        for metric in ('mean', 'median', 'min', 'max', 'std'):
            stats[f'{name}_{metric}'] = getattr(values, metric)() if len(values) else pd.NA
    stats['annotation_percent'] = 100 * stats['n_observed_annotated'] / len(observed) if len(observed) else pd.NA
    return stats


def setup_logger(log_path: Path, verbose: bool) -> logging.Logger:
    """Keep detailed diagnostics on disk without flooding the terminal."""
    logger = logging.getLogger('merge_tables')
    logger.setLevel(logging.DEBUG)
    for handler in logger.handlers[:]:
        handler.close()
        logger.removeHandler(handler)
    logger.propagate = False
    fmt = logging.Formatter('%(asctime)s | %(levelname)s | %(message)s')
    file_handler = logging.FileHandler(log_path, mode='a', encoding='utf-8')
    file_handler.setLevel(logging.DEBUG)
    file_handler.setFormatter(fmt)
    console = logging.StreamHandler(sys.stderr)
    console.setLevel(logging.DEBUG if verbose else logging.INFO)
    console.setFormatter(fmt)
    logger.addHandler(file_handler)
    logger.addHandler(console)
    return logger


def write_atomic(frame: pd.DataFrame, path: Path, *, quoting: int = csv.QUOTE_MINIMAL) -> None:
    """Avoid replacing a valid output with a partially serialized file."""
    # Writing beside the destination allows atomic replacement on one filesystem.
    temporary_path = path.with_name(path.name + '.tmp')
    try:
        if path.suffix == '.parquet':
            frame.to_parquet(temporary_path, index=False)
        else:
            frame.to_csv(temporary_path, sep='\t', index=False, na_rep='NA', quoting=quoting,
                         quotechar=None if quoting == csv.QUOTE_NONE else '"')
        temporary_path.replace(path)
    finally:
        if temporary_path.exists():
            temporary_path.unlink()


def print_stats(stats: Statistics, logger: logging.Logger) -> None:
    """Present the same metrics in the terminal and persistent log."""
    lines = ['=' * 60, 'MERGE SUMMARY', '=' * 60]
    for key, value in stats.items():
        if pd.isna(value):
            value = 'NA'
        elif isinstance(value, float):
            value = f'{value:.3f}'
        lines.append(f'{key:<36} {value}')
    lines.append('=' * 60)
    print('\n'.join(lines), flush=True)
    logger.debug('Summary:\n%s', '\n'.join(lines))


def load_config(path: Path) -> dict[str, Any]:
    """Resolve configured paths relative to project root, not working directory."""
    with path.open(encoding='utf-8-sig') as stream:
        config = yaml.safe_load(stream)
    if not isinstance(config, dict) or not isinstance(config.get('merge_tables'), dict):
        raise ValueError('Missing merge_tables mapping in configuration')
    settings = config['merge_tables']
    root = path.resolve().parent.parent
    for name in ('variants_dir', 'heteroplasmy_dir', 'haplogroups_dir', 'output_dir', 'log_file'):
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


def main() -> int:
    """Validate settings before starting a reproducible processing run."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', type=Path, default=ROOT / 'config/config.yaml')
    parser.add_argument('--limit', type=int)
    parser.add_argument('--sample', action='append')
    parser.add_argument(
        '--tolerance',
        type=float,
        default=None,
        help='Frequency tolerance in percentage points'
    )
    parser.add_argument('--tsv-only', action='store_true')
    parser.add_argument('--verbose', action='store_true')
    parser.add_argument(
        '--fail-fast',
        action='store_true',
        help='Stop after first sample error; save completed results'
    )
    parser.add_argument('--progress-every', type=int, default=None)
    args = parser.parse_args()
    try:
        settings = load_config(args.config)
        if args.tolerance is None:
            args.tolerance = float(settings.get('frequency_tolerance', 0.05))
        if args.progress_every is None:
            args.progress_every = int(settings.get('progress_every', 100))
        for name in ('tsv_only', 'fail_fast', 'verbose'):
            value = settings.get(name, False)
            if not isinstance(value, bool):
                raise ValueError(f'{name} must be a YAML boolean')
            setattr(args, name, getattr(args, name) or value)
    except (OSError, ValueError, TypeError, yaml.YAMLError) as exc:
        parser.exit(2, f'Configuration error: {exc}\n')
    if args.limit is not None and args.limit < 1:
        parser.error('--limit must be positive')
    if args.progress_every < 1:
        parser.error('--progress-every must be positive')
    if not 0 <= args.tolerance <= 100:
        parser.error('--tolerance must be in [0, 100]')
    output_dir = settings['output_dir']
    try:
        output_dir.mkdir(parents=True, exist_ok=True)
        settings['log_file'].parent.mkdir(parents=True, exist_ok=True)
        logger = setup_logger(settings['log_file'], args.verbose)
    except OSError as exc:
        parser.exit(2, f'Cannot initialize output/log: {exc}\n')
    start = time.monotonic()
    logger.info(
        'Run started | config=%s | output=%s | args=%s',
        args.config,
        output_dir,
        vars(args)
    )
    try:
        parameters = {
            **vars(args),
            **{name: settings[name] for name in (
                'variants_dir', 'heteroplasmy_dir', 'haplogroups_dir',
                'output_dir', 'log_file', 'provenance_dir', 'provenance_checksums'
            )}
        }
        with ExperimentRun(
            name='merge_tables',
            project_root=ROOT,
            provenance_dir=settings['provenance_dir'],
            parameters=parameters,
            description=__doc__,
            script_path=Path(__file__).resolve()
        ) as experiment:
            logger.info('Provenance manifest: %s', experiment.manifest_path)
            experiment.add_input(args.config.resolve(), checksum=True)
            experiment.add_input(Path(__file__).resolve(), checksum=True)
            experiment.add_input(ROOT / 'utils/provenance.py', checksum=True)
            experiment.save()
            result = run(args, settings, output_dir, logger, start, experiment)
            experiment.add_metric('exit_code', result)
            if result:
                raise IncompleteMergeError('One or more samples failed or no samples were processed')
            return result
    except IncompleteMergeError:
        return 1
    except KeyboardInterrupt:
        logger.warning('Interrupted by user; previously written outputs may remain')
        return 130
    except Exception:
        logger.exception('Fatal processing/export error; output files may be incomplete or from a previous run')
        return 2


def run(
    args: argparse.Namespace,
    settings: dict[str, Any],
    output_dir: Path,
    logger: logging.Logger,
    start: float,
    experiment: ExperimentRun | None = None
) -> int:
    """Process samples independently; export summaries even after sample errors."""
    checksums = settings.get('provenance_checksums', False)

    def write_result(frame: pd.DataFrame, path: Path, *, quoting: int = csv.QUOTE_MINIMAL) -> None:
        write_atomic(frame, path, quoting=quoting)
        if experiment is not None:
            experiment.add_output(path, checksum=checksums)

    index = {}
    directories = {
        'variant': settings['variants_dir'],
        'het': settings['heteroplasmy_dir'],
        'annotation': settings['haplogroups_dir']
    }
    for kind, (_, suffix, _) in SPECS.items():
        directory = directories[kind]
        if not directory.is_dir():
            logger.warning('Missing input directory: %s', directory)
        files = sorted(directory.glob('*' + suffix))
        logger.info('Discovered %d %s files', len(files), kind)
        for path in files:
            sample = path.name[:-len(suffix)]
            index.setdefault(sample, {})[kind] = path
    ids = sorted(index) if not args.sample else sorted(set(args.sample))
    if args.limit is not None:
        ids = ids[:args.limit]
    if not ids:
        raise ValueError('No input samples found; check configuration paths')
    logger.info('Selected %d samples', len(ids))
    # Concatenate once to avoid quadratic copying of the growing dataset.
    tables, summaries, report = ([], [], [])
    haplogroup_records = []
    error_count = 0
    for sample_number, sample in enumerate(ids, 1):
        sample_start = time.monotonic()
        paths = index.get(sample, {})
        missing = sorted(set(SPECS) - set(paths))
        empty = []
        record = {
            'sample_id': sample,
            'missing_files': ','.join(missing),
            'empty_files': '',
            'error': '',
            'error_type': ''
        }
        try:
            if not paths:
                raise FileNotFoundError(f'No files found for {sample}')
            if experiment is not None:
                for path in paths.values():
                    experiment.add_input(path, checksum=checksums)
            empty = sorted((
                kind_key for kind_key,
                file_path in paths.items() if file_path.stat().st_size == 0
            ))
            record['empty_files'] = ','.join(empty)
            table, summary = merge_sample(sample, paths, args.tolerance)
            mutations = summary.pop('mutations')
            haplogroup_records.append({
                'sample_id': sample,
                'haplogroup': summary['verbose_haplogroup'],
                'mutations': json.dumps(mutations) if mutations is not None else pd.NA
            })
            record['status'] = 'warning' if missing or empty or table.empty or summary['n_invalid_frequency'] or summary['n_frequency_mismatches'] or summary['n_ref_mismatches'] else 'ok'
            tables.append(table)
            summaries.append({
                **summary,
                'status': record['status'],
                'elapsed_seconds': time.monotonic() - sample_start
            })
            if record['status'] == 'warning':
                logger.warning(
                    '%s: missing=%s empty=%s rows=%d invalid_freq=%d freq_mismatch=%d ref_mismatch=%d',
                    sample,
                    missing,
                    empty,
                    len(table),
                    summary['n_invalid_frequency'],
                    summary['n_frequency_mismatches'],
                    summary['n_ref_mismatches']
                )
            logger.debug('%s: %d merged rows', sample, len(table))
        except Exception as exc:
            error_count += 1
            record.update(status='error', error=str(exc), error_type=type(exc).__name__)
            summaries.append({
                'sample_id': sample,
                'status': 'error',
                'error': str(exc),
                **{f'has_{kind_key}_file': kind_key in paths for kind_key in SPECS}
            })
            logger.exception('Sample %s failed; inputs=%s', sample, paths)
        record['elapsed_seconds'] = time.monotonic() - sample_start
        report.append(record)
        if sample_number % args.progress_every == 0 or sample_number == len(ids):
            logger.info(
                'Progress %d/%d | successful=%d | errors=%d',
                sample_number,
                len(ids),
                len(tables),
                error_count
            )
        if record['status'] == 'error' and args.fail_fast:
            logger.warning('Stopping after first error (--fail-fast)')
            break
    write_result(pd.DataFrame(report), output_dir / 'merge_report.tsv')
    write_result(pd.DataFrame(summaries), output_dir / 'samples.tsv')
    write_result(pd.DataFrame(summaries), output_dir / 'sample_statistics.tsv')
    write_result(pd.DataFrame(haplogroup_records, columns=['sample_id', 'haplogroup', 'mutations']),
                 output_dir / 'sample_haplogroups.tsv', quoting=csv.QUOTE_NONE)
    errors = sum((report_row['status'] == 'error' for report_row in report))
    stats = {
        'n_selected_samples': len(ids),
        'n_attempted_samples': len(report),
        'n_processed_samples': len(tables),
        'n_warning_samples': sum((report_row['status'] == 'warning' for report_row in report)),
        'n_error_samples': errors,
        'n_unattempted_samples': len(ids) - len(report)
    }
    if tables:
        master = pd.concat(tables, ignore_index=True).sort_values(KEY)
        master = master[KEY + [c for c in master if c not in KEY]]
        stats.update(table_stats(master))
        stats['n_distinct_observed_variants'] = len(master.loc[
            master['is_observed'],
            KEY[1:]
        ].drop_duplicates())
        stats['n_samples_with_rows'] = master['sample_id'].nunique()
        stats['n_distinct_haplogroups'] = master['verbose_haplogroup'].nunique()
        write_result(master, output_dir / 'master_variants.tsv')
        if not args.tsv_only:
            write_result(master, output_dir / 'master_variants.parquet')
        elif (output_dir / 'master_variants.parquet').exists():
            logger.warning('Existing Parquet was not updated (--tsv-only)')
    else:
        logger.error('No successfully processed samples; master files were not updated')
    stats['elapsed_seconds'] = time.monotonic() - start
    write_result(
        pd.DataFrame([
            {'metric': kind_key, 'value': file_path} for kind_key, file_path in stats.items()
        ]),
        output_dir / 'dataset_statistics.tsv'
    )
    if experiment is not None:
        experiment.add_metrics({
            key: None if pd.isna(value) or value in (float('inf'), float('-inf')) else value
            for key, value in stats.items()
        })
    print_stats(stats, logger)
    logger.info('Run finished | output=%s | elapsed=%.2fs', output_dir, stats['elapsed_seconds'])
    return 1 if errors or not tables else 0
if __name__ == '__main__':
    sys.exit(main())
