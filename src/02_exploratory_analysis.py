#!/usr/bin/env python3
"""Explore the mitochondrial variant dataset produced by 01_merge_tables.py."""
from __future__ import annotations

import argparse
import logging
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parents[1]
KEY = ['sample_id', 'chrom', 'pos', 'ref', 'alt']
SITE = ['sample_id', 'chrom', 'pos']
POSITION = ['chrom', 'pos']
MUTATION = ['chrom', 'pos', 'ref', 'alt']
BASES = set('ACGT')
FLAGS = [
    'is_observed', 'is_variant', 'is_heteroplasmic',
    'in_heteroplasmy_alleles', 'is_annotated', 'invalid_frequency',
    'frequency_mismatch', 'ref_mismatch',
]
NUMERIC = ['ref_percent', 'alt_percent', 'minor_percent', 'depth']
METRICS = [
    'n_variants', 'n_observed_alleles', 'n_heteroplasmies',
    'n_unresolved_indels', 'n_missing_annotation', 'n_missing_depth',
    'n_alt_ge_95', 'depth_mean', 'depth_min', 'minor_percent_mean',
    'annotation_percent',
]
SOURCE_FLAGS = ['has_variant_file', 'has_het_file', 'has_annotation_file']
LOGGER = logging.getLogger('mtDNA.eda')


@dataclass(frozen=True)
class Settings:
    """Keep I/O and analytical thresholds explicit and reproducible."""

    master_file: Path
    sample_statistics_file: Path
    output_dir: Path
    log_file: Path
    genome_length: int
    min_group_size: int
    outlier_threshold: float
    cluster_window: int
    cluster_min_sites: int
    top_n: int
    make_figures: bool
    fail_fast: bool
    verbose: bool


def load_settings(path: Path) -> Settings:
    """Reject incorrect settings before creating any analytical results."""
    with path.open(encoding='utf-8-sig') as handle:
        config = yaml.safe_load(handle)
    if not isinstance(config, dict):
        raise ValueError('Configuration must be a YAML mapping')
    options = config.get('exploratory_analysis')
    if not isinstance(options, dict):
        raise ValueError('Missing exploratory_analysis configuration section')
    paths = {}
    for key in ('master_file', 'sample_statistics_file', 'output_dir', 'log_file'):
        value = options.get(key)
        if not isinstance(value, str) or not value.strip():
            raise ValueError(f'Invalid or missing path: {key}')
        paths[key] = (ROOT / value).resolve()
    defaults = {
        'genome_length': 16569, 'min_group_size': 20,
        'cluster_window': 50, 'cluster_min_sites': 3, 'top_n': 20,
    }
    integers = {key: options.get(key, val) for key, val in defaults.items()}
    for key, value in integers.items():
        if type(value) is not int or value < 1:
            raise ValueError(f'{key} must be a positive integer')
    if integers['cluster_min_sites'] < 2 or integers['min_group_size'] < 3:
        raise ValueError('cluster_min_sites >= 2 and min_group_size >= 3 required')
    if integers['cluster_window'] >= integers['genome_length']:
        raise ValueError('cluster_window must be smaller than genome_length')
    threshold = float(options.get('outlier_threshold', 3.5))
    if not np.isfinite(threshold) or threshold <= 0:
        raise ValueError('outlier_threshold must be positive and finite')
    switches = {key: options.get(key, default) for key, default in {
        'make_figures': True, 'fail_fast': False, 'verbose': False,
    }.items()}
    if any(type(value) is not bool for value in switches.values()):
        raise ValueError('Boolean settings must be true or false')
    return Settings(**paths, **integers, **switches, outlier_threshold=threshold)


def configure_logging(path: Path, verbose: bool) -> None:
    """Retain diagnostic details in a file without flooding the terminal."""
    path.parent.mkdir(parents=True, exist_ok=True)
    LOGGER.setLevel(logging.DEBUG)
    LOGGER.propagate = False
    for handler in LOGGER.handlers[:]:
        handler.close()
        LOGGER.removeHandler(handler)
    formatter = logging.Formatter('%(asctime)s | %(levelname)s | %(message)s')
    for handler, level in [
        (logging.FileHandler(path, encoding='utf-8'), logging.DEBUG),
        (logging.StreamHandler(), logging.DEBUG if verbose else logging.INFO),
    ]:
        handler.setLevel(level)
        handler.setFormatter(formatter)
        LOGGER.addHandler(handler)


def read_table(path: Path) -> pd.DataFrame:
    """Read explicit input paths; never silently select a potentially stale file."""
    if path.suffix.lower() == '.parquet':
        return pd.read_parquet(path)
    if path.suffix.lower() in {'.tsv', '.txt'}:
        return pd.read_csv(path, sep='\t', low_memory=False, dtype={
            'sample_id': 'string', 'chrom': 'string', 'ref': 'string',
            'alt': 'string', 'haplogroup': 'string',
            'verbose_haplogroup': 'string',
        }, keep_default_na=False, na_values=['', 'NA'])
    raise ValueError(f'Unsupported input format: {path}')


def require_columns(frame: pd.DataFrame, columns: list[str], name: str) -> None:
    """Fail with a useful schema error rather than a downstream KeyError."""
    missing = sorted(set(columns) - set(frame.columns))
    if missing:
        raise ValueError(f'{name}: missing columns {missing}')


def parse_boolean(series: pd.Series) -> pd.Series:
    """Avoid bool('False') == True when parsing TSV data."""
    parsed = series.astype('string').str.lower().str.strip().map({
        'true': True, 'false': False, '1': True, '0': False,
    })
    if parsed.isna().any():
        raise ValueError(f'{series.name}: missing or invalid boolean values')
    return parsed.astype(bool)


def validate_inputs(master: pd.DataFrame, samples: pd.DataFrame,
                    settings: Settings) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Check schema and cross-file consistency to detect mixed runs of step 02."""
    require_columns(master, KEY + FLAGS + NUMERIC + ['verbose_haplogroup'],
                    'master')
    require_columns(samples, ['sample_id', 'status', 'haplogroup',
                              'verbose_haplogroup', 'n_rows'] + SOURCE_FLAGS
                    + METRICS, 'samples')
    if master.empty or samples.empty:
        raise ValueError('Empty analytical input')
    if master[KEY].isna().any().any() or master.duplicated(KEY).any():
        raise ValueError('Master contains missing or duplicate allele keys')
    if samples['sample_id'].isna().any() or samples['sample_id'].duplicated().any():
        raise ValueError('Missing or duplicate sample identifiers')
    master['pos'] = pd.to_numeric(master['pos'], errors='raise')
    if (~master['pos'].between(1, settings.genome_length)
            | master['pos'].mod(1).ne(0)).any():
        raise ValueError('Unexpected reference coordinate; check genome_length')
    master['pos'] = master['pos'].astype('int32')
    for column in FLAGS:
        master[column] = parse_boolean(master[column])
    for column in NUMERIC:
        master[column] = pd.to_numeric(master[column], errors='raise')
        if np.isinf(master[column].dropna().astype(float)).any():
            raise ValueError(f'{column}: infinite value')
    if (master['is_observed'] != (master['is_variant'] |
                                  master['in_heteroplasmy_alleles'])).any():
        raise ValueError('Inconsistent observation flags')
    if not samples['status'].isin(['ok', 'warning', 'error']).all():
        raise ValueError('Unknown sample status')
    failed = samples['status'].eq('error').sum()
    if failed:
        LOGGER.warning('%d failed samples excluded from denominators', failed)
    samples = samples.loc[samples['status'].isin(['ok', 'warning'])].copy()
    for column in SOURCE_FLAGS:
        samples[column] = parse_boolean(samples[column])
    for column in set(METRICS + ['n_rows']):
        samples[column] = pd.to_numeric(samples[column], errors='raise')
    actual = master.groupby('sample_id').size().reindex(samples['sample_id'], fill_value=0)
    if (not master['sample_id'].isin(samples['sample_id']).all()
            or not np.array_equal(actual.to_numpy(), samples['n_rows'].to_numpy())):
        raise ValueError('Master and sample statistics disagree on row counts')
    # Row counts alone cannot detect two runs with equal dimensions.
    for flag, metric in [('is_observed', 'n_observed_alleles'),
                         ('is_variant', 'n_variants')]:
        actual = master.groupby('sample_id')[flag].sum().reindex(
            samples['sample_id'], fill_value=0)
        expected = samples.set_index('sample_id')[metric]
        known = expected.notna()
        if not actual[known].eq(expected[known]).all():
            raise ValueError(f'Master and sample statistics disagree on {metric}')
    labels = samples.set_index('sample_id')['verbose_haplogroup']
    expected_label = master['sample_id'].map(labels).fillna('')
    if not master['verbose_haplogroup'].fillna('').eq(expected_label).all():
        raise ValueError('Master and sample statistics disagree on haplogroups')
    # First-letter groups are label bins, not monophyletic macrohaplogroups.
    samples['label_group'] = (samples['verbose_haplogroup'].astype('string')
                              .str.extract(r'^([A-Z])', expand=False)
                              .fillna('UNCLASSIFIED'))
    if (master['ref'].eq(master['alt']) & master['is_observed']).any():
        LOGGER.warning('Observed REF=ALT records are retained for audit')
    return master, samples


def usable_frequency(frame: pd.DataFrame, column: str) -> pd.Series:
    """Retain QC records but prevent invalid percentages biasing summaries."""
    return frame[column].where(frame[column].between(0, 100)
                               & ~frame['invalid_frequency'])


def classify_variants(frame: pd.DataFrame) -> pd.Series:
    """Separate literal sequence alleles from unresolved pysamstats tokens."""
    ref, alt = frame['ref'].astype('string'), frame['alt'].astype('string')
    concrete = ref.str.fullmatch('[ACGT]+') & alt.str.fullmatch('[ACGT]+')
    classes = pd.Series('OTHER', index=frame.index, dtype='string')
    classes.loc[concrete & ref.str.len().eq(alt.str.len()) & ref.ne(alt)] = 'MNV'
    classes.loc[ref.isin(BASES) & alt.isin(BASES) & ref.ne(alt)] = 'SNV'
    classes.loc[concrete & alt.str.len().gt(ref.str.len())] = 'LENGTH_GAIN'
    classes.loc[concrete & alt.str.len().lt(ref.str.len())] = 'LENGTH_LOSS'
    classes.loc[alt.eq('<INS_UNRESOLVED>')] = 'UNRESOLVED_INS'
    classes.loc[alt.eq('<DEL_UNRESOLVED>')] = 'UNRESOLVED_DEL'
    return classes


def observation_tables(master: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Build allele and site views so multiallelic sites count only once."""
    observed = master.loc[master['is_observed']].copy()
    if observed.empty:
        raise ValueError('No observed alternative alleles')
    observed['variant_type'] = classify_variants(observed)
    observed['usable_alt_percent'] = usable_frequency(observed, 'alt_percent')
    observed['alt_ge_95'] = observed['usable_alt_percent'].ge(95)
    observed['is_unresolved'] = observed['variant_type'].str.startswith('UNRESOLVED')
    # Position-level attributes must not be averaged over repeated alleles.
    observed['usable_depth'] = observed['depth'].where(observed['depth'].ge(0))
    observed['usable_minor_percent'] = usable_frequency(observed, 'minor_percent')
    sites = observed.groupby(SITE, sort=False).agg(
        n_alleles=('alt', 'size'), heteroplasmic=('is_heteroplasmic', 'any'),
        unresolved=('is_unresolved', 'any'), depth=('usable_depth', 'max'),
        minor_percent=('usable_minor_percent', 'max'),
        n_depth_values=('usable_depth', 'nunique'),
        n_minor_values=('usable_minor_percent', 'nunique'),
        annotated=('is_annotated', 'any'),
        alt_ge_95=('alt_ge_95', 'any'),
    ).reset_index()
    # Conflicting site-level measurements have no uniquely justified value.
    for value, count in [('depth', 'n_depth_values'),
                         ('minor_percent', 'n_minor_values')]:
        conflict = sites[count].gt(1)
        if conflict.any():
            LOGGER.warning('%d sites have conflicting %s values',
                           conflict.sum(), value)
            sites.loc[conflict, value] = np.nan
    return observed, sites


def position_statistics(observed: pd.DataFrame, sites: pd.DataFrame,
                        n_samples: int) -> pd.DataFrame:
    """Describe recorded positions, not callable-site population frequencies."""
    result = sites.groupby(POSITION).agg(
        n_samples_observed=('sample_id', 'size'),
        n_observed_alleles=('n_alleles', 'sum'),
        n_het_samples=('heteroplasmic', 'sum'),
        n_unresolved_samples=('unresolved', 'sum'),
        n_samples_alt_ge_95=('alt_ge_95', 'sum'),
        n_samples_annotated=('annotated', 'sum'),
        n_depth_samples=('depth', 'count'), depth_mean=('depth', 'mean'),
        n_depth_conflicts=('n_depth_values', lambda x: x.gt(1).sum()),
        n_minor_conflicts=('n_minor_values', lambda x: x.gt(1).sum()),
        depth_median=('depth', 'median'),
    ).reset_index()
    alleles = observed.groupby(POSITION).agg(
        n_distinct_alt_tokens=('alt', 'nunique'),
        n_invalid_frequency=('invalid_frequency', 'sum'),
        n_frequency_mismatch=('frequency_mismatch', 'sum'),
        n_ref_mismatch=('ref_mismatch', 'sum'),
    ).reset_index()
    result = result.merge(alleles, on=POSITION, validate='one_to_one')
    result['n_processed_samples'] = n_samples
    result['observed_sample_percent'] = 100 * result['n_samples_observed'] / n_samples
    result['het_sample_percent'] = 100 * result['n_het_samples'] / n_samples
    return result


def mutation_statistics(observed: pd.DataFrame, n_samples: int) -> pd.DataFrame:
    """Aggregate identical allele tokens without inferring indel breakpoints."""
    result = observed.groupby(MUTATION + ['variant_type']).agg(
        n_samples=('sample_id', 'nunique'),
        n_variant_calls=('is_variant', 'sum'),
        n_het_allele_calls=('in_heteroplasmy_alleles', 'sum'),
        n_annotated=('is_annotated', 'sum'),
        n_alt_ge_95=('alt_ge_95', 'sum'),
        n_valid_alt_freq=('usable_alt_percent', 'count'),
        alt_percent_mean=('usable_alt_percent', 'mean'),
        alt_percent_median=('usable_alt_percent', 'median'),
        depth_mean=('usable_depth', 'mean'),
    ).reset_index()
    result['n_processed_samples'] = n_samples
    result['observed_sample_percent'] = 100 * result['n_samples'] / n_samples
    return result.sort_values(['n_samples', 'chrom', 'pos'], ascending=[False, True, True])


def heteroplasmy_hotspots(sites: pd.DataFrame, samples: pd.DataFrame) -> pd.DataFrame:
    """Count distinct sample-position observations, with source-file denominator."""
    het = sites.loc[sites['heteroplasmic']]
    result = het.groupby(POSITION).agg(
        n_het_samples=('sample_id', 'size'),
        n_unresolved_samples=('unresolved', 'sum'),
        n_minor_frequency=('minor_percent', 'count'),
        minor_percent_mean=('minor_percent', 'mean'),
        minor_percent_median=('minor_percent', 'median'),
        minor_percent_min=('minor_percent', 'min'),
        minor_percent_max=('minor_percent', 'max'),
    ).reset_index()
    eligible = int(samples['has_het_file'].sum())
    result['n_samples_with_het_file'] = eligible
    result['reported_het_sample_percent'] = (
        100 * result['n_het_samples'] / eligible if eligible else np.nan)
    return result.sort_values(['n_het_samples', 'chrom', 'pos'], ascending=[False, True, True])


def cluster_windows(sites: pd.DataFrame, settings: Settings) -> pd.DataFrame:
    """Find dense heteroplasmy windows in O(k) per sorted circular genome.

    Overlapping windows are candidates, not independent biological events.
    """
    records = []
    het = sites.loc[sites['heteroplasmic']]
    for (sample, chrom), group in het.groupby(['sample_id', 'chrom'], sort=False):
        positions = np.sort(group['pos'].unique())
        count = len(positions)
        if count < settings.cluster_min_sites:
            continue
        extended = np.concatenate([positions, positions + settings.genome_length])
        end = 0
        for start in range(count):
            end = max(start, end)
            while (end + 1 < start + count and
                   extended[end + 1] - extended[start] < settings.cluster_window):
                end += 1
            if end - start + 1 >= settings.cluster_min_sites:
                coords = (extended[start:end + 1] - 1) % settings.genome_length + 1
                records.append({
                    'sample_id': sample, 'chrom': chrom, 'start': int(coords[0]),
                    'end': int(coords[-1]), 'wraps_origin': end >= count,
                    'span_bp': int(extended[end] - extended[start] + 1),
                    'n_het_sites': len(coords),
                    'positions': ','.join(map(str, coords)),
                })
    return pd.DataFrame(records, columns=['sample_id', 'chrom', 'start', 'end',
                         'wraps_origin', 'span_bp', 'n_het_sites', 'positions'])


def indel_statistics(observed: pd.DataFrame) -> pd.DataFrame:
    """Count positional indel signals rather than claiming independent events."""
    indels = observed.loc[observed['variant_type'].isin([
        'UNRESOLVED_INS', 'UNRESOLVED_DEL', 'LENGTH_GAIN', 'LENGTH_LOSS',
    ])]
    return indels.groupby(POSITION + ['variant_type']).agg(
        n_samples=('sample_id', 'nunique'), n_allele_records=('alt', 'size'),
        n_het_alleles=('in_heteroplasmy_alleles', 'sum'),
        alt_percent_median=('usable_alt_percent', 'median'),
    ).reset_index().sort_values('n_samples', ascending=False)


def haplogroup_statistics(samples: pd.DataFrame, group: str) -> pd.DataFrame:
    """Report sample-level distributions and denominators for each label."""
    grouped = samples.groupby(group, dropna=False)
    summary = grouped.size().rename('n_samples').to_frame()
    for metric in METRICS:
        summary = summary.join(grouped[metric].agg(['count', 'mean', 'median', 'std'])
                               .add_prefix(metric + '_'))
    return summary.reset_index().sort_values('n_samples', ascending=False)


def sample_outliers(samples: pd.DataFrame, settings: Settings) -> pd.DataFrame:
    """Use robust within-label comparisons; avoid treating distant clades as noise."""
    records = []
    metrics = ['n_observed_alleles', 'n_heteroplasmies', 'n_unresolved_indels',
               'depth_mean', 'depth_min', 'annotation_percent']
    for label, group in samples.groupby('label_group'):
        if label == 'UNCLASSIFIED':
            continue
        for metric in metrics:
            values = group[metric].dropna()
            if len(values) < settings.min_group_size:
                continue
            median = values.median()
            mad = (values - median).abs().median()
            scale = 1.4826 * mad
            method = 'MAD'
            if scale == 0:
                # Discrete counts often have zero MAD; do not divide by zero.
                scale = (values.quantile(.75) - values.quantile(.25)) / 1.349
                method = 'IQR'
            if scale == 0:
                LOGGER.debug('Skipping %s/%s: zero robust dispersion', label, metric)
                continue
            scores = (values - median) / scale
            mask = scores.abs().ge(settings.outlier_threshold)
            if metric in {'depth_mean', 'depth_min', 'annotation_percent'}:
                mask &= scores.lt(0)
            for index, score in scores.loc[mask].items():
                records.append({
                    'sample_id': samples.at[index, 'sample_id'], 'label_group': label,
                    'metric': metric, 'value': values.loc[index], 'group_n': len(values),
                    'group_median': median, 'robust_scale': scale,
                    'robust_score': score, 'method': method,
                })
    columns = ['sample_id', 'label_group', 'metric', 'value', 'group_n',
               'group_median', 'robust_scale', 'robust_score', 'method']
    return pd.DataFrame(records, columns=columns).sort_values(
        'robust_score', key=lambda values: values.abs(), ascending=False)


def correlation_tables(samples: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Return exploratory Spearman correlations and pairwise sample counts."""
    values = samples[METRICS].astype(float)
    available = values.notna().astype('int64')
    rho = values.corr(method='spearman', min_periods=3)
    counts = available.T @ available
    return rho.rename_axis('metric').reset_index(), counts.rename_axis('metric').reset_index()


def annotation_discrepancies(master: pd.DataFrame) -> pd.DataFrame:
    """Preserve asymmetric source records without asserting missing annotation is error."""
    result = master.loc[master['is_observed'].ne(master['is_annotated'])].copy()
    result['discrepancy_type'] = np.where(result['is_observed'],
                                         'OBSERVED_NOT_ANNOTATED', 'ANNOTATION_ONLY')
    return result


def write_table(frame: pd.DataFrame, path: Path) -> None:
    """Replace each output only after a complete write to the same filesystem."""
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name('.' + path.name + '.tmp')
    try:
        frame.to_csv(temporary, sep='\t', index=False, na_rep='NA')
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)
    LOGGER.info('Saved %s (%d rows)', path.name, len(frame))


def make_figures(observed: pd.DataFrame, sites: pd.DataFrame,
                 samples: pd.DataFrame, settings: Settings) -> None:
    """Use a non-interactive backend for reproducible server-side plotting."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    directory = settings.output_dir / 'figures'
    directory.mkdir(parents=True, exist_ok=True)

    def save(figure: Any, filename: str) -> None:
        path = directory / filename
        temporary = path.with_name('.' + path.name + '.tmp')
        try:
            figure.tight_layout()
            figure.savefig(temporary, format='png', dpi=180)
            temporary.replace(path)
        finally:
            plt.close(figure)
            temporary.unlink(missing_ok=True)

    for column, title, filename in [
        ('n_observed_alleles', 'Observed alternative alleles per sample', 'alleles.png'),
        ('n_heteroplasmies', 'Reported heteroplasmic sites per sample', 'heteroplasmy_counts.png'),
        ('depth_mean', 'Mean depth at recorded variant sites', 'sample_depth.png'),
    ]:
        fig, ax = plt.subplots(figsize=(8, 4))
        ax.hist(samples[column].dropna(), bins=30)
        ax.set(xlabel=title, ylabel='Samples')
        save(fig, filename)
    fig, ax = plt.subplots(figsize=(8, 4))
    ax.hist(sites.loc[sites['heteroplasmic'], 'minor_percent'].dropna(), bins=25)
    ax.set(xlabel='Minor allele read percentage', ylabel='Sample-site observations')
    save(fig, 'minor_allele_frequency.png')
    fig, ax = plt.subplots(figsize=(11, 4))
    counts = sites.loc[sites['heteroplasmic']].groupby('pos').size()
    ax.vlines(counts.index, 0, counts.values, linewidth=.7)
    ax.set(xlim=(1, settings.genome_length), xlabel='Reference coordinate',
           ylabel='Samples with reported heteroplasmy')
    save(fig, 'heteroplasmy_positions.png')
    fig, ax = plt.subplots(figsize=(10, 5))
    groups = samples.groupby('label_group')['n_unresolved_indels']
    selected = [(name, values.dropna()) for name, values in groups
                if values.count() >= settings.min_group_size]
    if selected:
        ax.boxplot([values for _, values in selected])
        ax.set_xticks(range(1, len(selected) + 1), [name for name, _ in selected])
    ax.set(xlabel='First-letter label bin', ylabel='Unresolved indel records')
    save(fig, 'indels_by_label.png')
    fig, ax = plt.subplots(figsize=(10, 8))
    rho = samples[METRICS].astype(float).corr(method='spearman', min_periods=3)
    plotted = ax.imshow(rho, vmin=-1, vmax=1, cmap='coolwarm')
    ax.set_xticks(range(len(METRICS)), METRICS, rotation=60, ha='right', fontsize=8)
    ax.set_yticks(range(len(METRICS)), METRICS, fontsize=8)
    fig.colorbar(plotted, ax=ax, label='Spearman rho')
    save(fig, 'correlations.png')
    fig, ax = plt.subplots(figsize=(8, 4))
    ax.hist(observed['usable_alt_percent'].dropna(), bins=40)
    ax.set(xlabel='Alternative allele read percentage', ylabel='Allele observations')
    save(fig, 'alternative_allele_frequency.png')


def run(settings: Settings, no_plots: bool) -> int:
    """Isolate independent analytical stages and record failures explicitly."""
    started = time.monotonic()
    master, samples = validate_inputs(read_table(settings.master_file),
                                      read_table(settings.sample_statistics_file), settings)
    observed, sites = observation_tables(master)
    n_samples = len(samples)
    LOGGER.info('Input: %d samples | %d rows | %d observed alleles | %d sites',
                n_samples, len(master), len(observed), len(sites))
    # Analysis stages share precomputed views instead of repeating expensive joins.
    stages = {
        'position_statistics': lambda: position_statistics(observed, sites, n_samples),
        'mutation_statistics': lambda: mutation_statistics(observed, n_samples),
        'heteroplasmy_hotspots': lambda: heteroplasmy_hotspots(sites, samples),
        'heteroplasmy_clusters': lambda: cluster_windows(sites, settings),
        'indel_statistics': lambda: indel_statistics(observed),
        'haplogroup_statistics': lambda: haplogroup_statistics(samples, 'verbose_haplogroup'),
        'label_group_statistics': lambda: haplogroup_statistics(samples, 'label_group'),
        'sample_outliers': lambda: sample_outliers(samples, settings),
        'annotation_discrepancies': lambda: annotation_discrepancies(master),
        'sample_qc': lambda: samples,
    }
    report = []
    summary = {
        'n_processed_samples': n_samples, 'n_master_rows': len(master),
        'n_observed_alleles': len(observed), 'n_observed_sites': len(sites),
        'n_distinct_positions': len(sites[POSITION].drop_duplicates()),
        'n_het_sites': int(sites['heteroplasmic'].sum()),
        'n_samples_with_het': sites.loc[sites['heteroplasmic'], 'sample_id'].nunique(),
        'n_unresolved_indel_records': int(observed['is_unresolved'].sum()),
        'n_annotation_only': int((~master['is_observed']).sum()),
        'n_observed_not_annotated': int((~observed['is_annotated']).sum()),
        'n_unclassified_samples': int(samples['verbose_haplogroup'].isna().sum()),
        'n_samples_with_het_file': int(samples['has_het_file'].sum()),
        'n_samples_with_variant_file': int(samples['has_variant_file'].sum()),
        'n_samples_with_annotation_file': int(samples['has_annotation_file'].sum()),
        'n_warning_samples': int(samples['status'].eq('warning').sum()),
        'n_invalid_frequency_records': int(master['invalid_frequency'].sum()),
        'n_ref_mismatch_records': int(master['ref_mismatch'].sum()),
        'n_frequency_mismatch_records': int(master['frequency_mismatch'].sum()),
        'n_sites_with_conflicting_depth': int(sites['n_depth_values'].gt(1).sum()),
        'n_sites_with_conflicting_minor_freq': int(sites['n_minor_values'].gt(1).sum()),
    }
    for name, calculate in stages.items():
        try:
            frame = calculate()
            write_table(frame, settings.output_dir / f'{name}.tsv')
            report.append({'stage': name, 'status': 'ok', 'n_rows': len(frame), 'error': ''})
            if name in {'heteroplasmy_clusters', 'sample_outliers'}:
                summary[f'n_{name}_records'] = len(frame)
                summary[f'n_{name}_samples'] = frame['sample_id'].nunique()
            if name == 'heteroplasmy_hotspots':
                LOGGER.info('Top heteroplasmy positions:\n%s', frame.head(settings.top_n)[
                    ['chrom', 'pos', 'n_het_samples']].to_string(index=False))
        except Exception as exc:
            LOGGER.exception('Stage failed: %s', name)
            report.append({'stage': name, 'status': 'error', 'error': str(exc)})
            if settings.fail_fast:
                break
    stopped = settings.fail_fast and any(row['status'] == 'error' for row in report)
    if not stopped:
        try:
            rho, counts = correlation_tables(samples)
            write_table(rho, settings.output_dir / 'correlation_matrix.tsv')
            write_table(counts, settings.output_dir / 'correlation_pair_counts.tsv')
            report.append({'stage': 'correlations', 'status': 'ok', 'error': ''})
        except Exception as exc:
            LOGGER.exception('Correlation stage failed')
            report.append({'stage': 'correlations', 'status': 'error', 'error': str(exc)})
            stopped = settings.fail_fast
    if not stopped and settings.make_figures and not no_plots:
        try:
            make_figures(observed, sites, samples, settings)
            report.append({'stage': 'figures', 'status': 'ok', 'error': ''})
        except Exception as exc:
            LOGGER.exception('Figure stage failed')
            report.append({'stage': 'figures', 'status': 'error', 'error': str(exc)})
    errors = sum(row['status'] == 'error' for row in report)
    summary['n_failed_stages'] = errors
    summary['elapsed_seconds'] = round(time.monotonic() - started, 3)
    write_table(pd.DataFrame(report), settings.output_dir / 'analysis_report.tsv')
    write_table(pd.DataFrame(summary.items(), columns=['metric', 'value']),
                settings.output_dir / 'eda_summary.tsv')
    LOGGER.info('EDA SUMMARY\n%s', '\n'.join(f'{key}: {value}' for key, value in summary.items()))
    if errors:
        LOGGER.warning('Partial results: consult analysis_report.tsv; older files may remain')
    return 1 if errors else 0


def main() -> int:
    """Return nonzero exit codes on incomplete or failed processing."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', type=Path, default=ROOT / 'config/config.yaml')
    parser.add_argument('--verbose', action='store_true')
    parser.add_argument('--no-plots', action='store_true')
    args = parser.parse_args()
    try:
        settings = load_settings(args.config)
        configure_logging(settings.log_file, args.verbose or settings.verbose)
        LOGGER.info('Starting EDA with config %s', args.config)
        return run(settings, args.no_plots)
    except KeyboardInterrupt:
        LOGGER.warning('Interrupted by user; outputs may be partial')
        return 130
    except Exception:
        if not LOGGER.handlers:
            logging.basicConfig(level=logging.INFO)
            LOGGER.propagate = True
        LOGGER.exception('Fatal EDA error; check input paths, schema and dependencies')
        return 2


if __name__ == '__main__':
    raise SystemExit(main())
