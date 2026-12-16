#!/usr/bin/env python3
"""Merging FASTA-files, QC and normalization regarding to rCRS.
TODO: normalization stats
"""
from __future__ import annotations

import argparse
import logging
from collections import Counter
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Any
import yaml
import pandas as pd
from hashlib import sha256
import json
from tqdm import tqdm

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqUtils import gc_fraction
from Bio.Align import PairwiseAligner

ROOT = Path(__file__).resolve().parents[1]

LOGGER = logging.getLogger('mtDNA.sequences')

@dataclass(frozen=True)
class Settings:
    """Keep I/O and analytical thresholds explicit and reproducible."""
    sequences_dir: Path
    output_dir: Path
    rcrs_fasta: Path
    log_file: Path
    genome_length_min: int
    genome_length_max: int
    max_N: int
    max_amb: int
    
def load_settings(path: Path) -> Settings:
    """Reject incorrect settings before creating any analytical results."""
    with path.open(encoding='utf-8-sig') as handle:
        config = yaml.safe_load(handle)
    if not isinstance(config, dict):
        raise ValueError('Configuration must be a YAML mapping')
    options = config.get('prepare_sequences')
    if not isinstance(options, dict):
        raise ValueError('Missing prepare_sequences configuration section')
    paths = {}
    for key in ('sequences_dir', 'output_dir', 'rcrs_fasta', 'log_file'):
        value = options.get(key)
        if not isinstance(value, str) or not value.strip():
            raise ValueError(f'Invalid or missing path: {key}')
        paths[key] = (ROOT / value).resolve()
    defaults = {
        'genome_length_min': 16500, 'genome_length_max': 16619,
        'max_N': 30, 'max_amb': 30,
    }
    integers = {key: options.get(key, val) for key, val in defaults.items()}
    for key, value in integers.items():
        if type(value) is not int or value < 1:
            raise ValueError(f'{key} must be a positive integer')
    if integers['genome_length_min'] >= integers['genome_length_max']:
        raise ValueError('genome_length_min must be smaller than genome_length_max')
    if integers['max_N'] < 0:
        raise ValueError('max_N must be larger than zero')
    if integers['max_amb'] < 0:
            raise ValueError('max_amb must be larger than zero')
    return Settings(**paths, **integers)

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

def normalize_seq(
    seq: SeqRecord, ref: SeqRecord, anchor_length: int = 500, 
    min_identity: float = 0.95
) -> tuple[SeqRecord, dict]:
    """Normalizing sequence: orientation, circularization, complement regarding to rCRS"""
    
    sequence = str(seq.seq).upper()
    reference = str(ref.seq).upper()
    
    if not seq:
        raise ValueError(f"Empty sequence")
    if not 0 < anchor_length <= len(reference):
        raise ValueError("Invalid anchor length")
    
    anchor = reference[:anchor_length]
    
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 2
    aligner.mismatch_score = -3
    aligner.open_gap_score = -5
    aligner.extend_gap_score = -1
    # Not penalting flangs of doubled sequence
    aligner.query_left_gap_score = 0
    aligner.query_right_gap_score = 0
    
    orientations = {
    "+": sequence,
    "-": str(Seq(sequence).reverse_complement())
    }
    
    best = None
    for strand, oriented in orientations.items():
        doubled = oriented + oriented
        alignment = aligner.align(doubled, anchor)[0]
        start = int(alignment.aligned[0][0][0])
        start %= len(oriented)
        counts = alignment.counts()
        identity = counts.identities / max(
            anchor_length,
            counts.identities + counts.mismatches
        )
        candidate = {
            "strand": strand,
            "shift": start,
            "score": alignment.score,
            "identity": identity,
            "sequence": oriented[start:] + oriented[:start]
        }
        if best is None or candidate["score"] > best["score"]:
            best = candidate
            
    if best is None or best["identity"] < min_identity:
        raise ValueError(
            f"Normalization failed"
        )
        
    normalized = SeqRecord(
        Seq(best["sequence"]),
        id=seq.id,
        name=seq.name,
        description=seq.description
    )

    stats = {
        "sequence_id": seq.id,
        "strand": best["strand"],
        "shift": best["shift"],
        "score": best["score"],
        "identity": best["identity"],
        "length": len(normalized.seq)
    }
    return normalized, stats

def merge_fasta(
    input_dir: str | Path,
    ref: SeqRecord,
    output_file: str | Path = "mtDNA_seqs.fasta",
    genome_length_min: int = 16000,
    genome_length_max: int = 17000,
    max_N: int = 100,
    max_amb: int = 100
) -> list[SeqRecord]:
    """Filtering by length and N and ambiguous nucleotide content and merging into one FASTA"""
    
    input_dir = Path(input_dir)
    output_file = Path(output_file)
    extensions = {".fasta", ".fa", ".fna", ".fas", ".fasta.for.mega"}
    fasta_files = sorted(
        path for path in input_dir.iterdir()
        if path.is_file()
        and path.name.lower().endswith(tuple(extensions))
        and path.resolve() != output_file.resolve()
    )
    if not fasta_files:
        raise FileNotFoundError(
            f"No FASTA files found in {input_dir}"
        )
        
    records = []
    rejected = 0

    with tqdm(
        total=len(fasta_files),
        desc="Processing FASTA files",
        unit="file"
    ) as progress:

        for fasta_file in fasta_files:
            for record in SeqIO.parse(fasta_file, "fasta"):
                seq = str(record.seq).upper()
                length = len(seq)
                counts = Counter(seq)
                n_count = counts["N"]
                amb_count = sum(
                    counts[base] for base in "RYSWKMBDHV"
                )
                if (
                    not genome_length_min <= length <= genome_length_max
                    or n_count > max_N
                    or amb_count > max_amb
                    or set(counts) - set("ACGTRYSWKMBDHVN")
                ):
                    rejected += 1
                    continue
                try:
                    normalized_record, _ = normalize_seq(
                        record, ref
                    )
                except ValueError as error:
                    LOGGER.warning("%s: %s", record.id, error)
                    rejected += 1
                    continue
                records.append(normalized_record)
            progress.set_postfix(
                accepted=len(records),
                rejected=rejected
            )
            progress.update(1)
            
    output_file.parent.mkdir(parents=True, exist_ok=True)
    SeqIO.write(records, output_file, "fasta")
    print(f"Total sequences: {len(records) + rejected}")
    print(f"Accepted sequences: {len(records)}")
    print(f"Rejected sequences: {rejected}")
    return records

def calculate_sequence_statistics(sequence: SeqRecord) -> dict:
    seq = str(sequence.seq).upper()
    length = len(seq)
    counts = Counter(seq)
    a = counts["A"]
    t = counts["T"]
    g = counts["G"]
    c = counts["C"]
    n = counts["N"]
    canonical = a + t + g + c
    ambiguous = sum(
        counts[x] for x in "RYSWKMBDHVN"
    )
    gaps = counts["-"]
    invalid = length - canonical - ambiguous - gaps
    gc = gc_fraction(seq, ambiguous="ignore")
    sequence_hash = sha256(seq.encode()).hexdigest()
    
    return {
        "sequence_id": sequence.id,
        "length": length,
        "A": a,
        "T": t,
        "G": g,
        "C": c,
        "N": n,
        "gc_content": gc,
        "ambiguous_count": ambiguous,
        "gap_count": gaps,
        "invalid_count": invalid,
        "sequence_hash": sequence_hash
    }
    
def collect_sequence_statistics(
    records: list[SeqRecord]
) -> pd.DataFrame:
    stats = pd.DataFrame(
        [calculate_sequence_statistics(record) for record in records]
    )
    return stats

def make_overall_statistics(stats: pd.DataFrame) -> dict:
    dataset_summary = {
        "n_sequences": len(stats),
        "n_unique_ids":
            stats["sequence_id"].nunique(),
        "n_unique_sequences":
            stats["sequence_hash"].nunique(),
        "mean_length":
            stats["length"].mean(),
        "median_length":
            stats["length"].median(),
        "std_length":
            stats["length"].std(),
        "min_length":
            stats["length"].min(),
        "max_length":
            stats["length"].max(),
        "mean_gc":
            stats["gc_content"].mean(),
        "total_ambiguous":
            stats["ambiguous_count"].sum(),
        "n_sequences_with_N":
            (stats["N"] > 0).sum(),
        "n_sequences_with_invalid":
            (stats["invalid_count"] > 0).sum(),
        }
    return dataset_summary


def run(settings: Settings) -> int:
    """Execute the sequence preparation pipeline."""
    start_time = time.perf_counter()
    settings.output_dir.mkdir(
        parents=True, exist_ok=True
    )
    # 1. Load reference
    LOGGER.info("Loading rCRS reference")
    reference = SeqIO.read(
        settings.rcrs_fasta, "fasta"
    )
    LOGGER.info("Reference length: %d", len(reference))

    # 2. Merge, filter and normalize sequences
    LOGGER.info("Preparing sequences")
    records = merge_fasta(
        input_dir=settings.sequences_dir,
        output_file=settings.output_dir / "mtDNA_seqs.fasta",
        ref=reference,
        genome_length_min=settings.genome_length_min,
        genome_length_max=settings.genome_length_max,
        max_N=settings.max_N,
        max_amb=settings.max_amb
    )
    LOGGER.info("Accepted sequences: %d", len(records))
    if not records:
        LOGGER.error("No sequences passed quality control")
        return 1

    # 3. Calculate sequence statistics
    LOGGER.info("Calculating sequence statistics")
    stats = collect_sequence_statistics(records)
    stats.to_csv(
        settings.output_dir / "sequence_statistics.tsv",
        sep="\t",
        index=False
    )

    # 4. Calculate dataset statistics
    LOGGER.info("Calculating overall statistics")
    summary = make_overall_statistics(stats)
    # Convert NumPy values to Python types
    summary = {
        key: None if pd.isna(value)
        else value.item() if hasattr(value, "item")
        else value
        for key, value in summary.items()
    }
    with (settings.output_dir / "summary.json").open(
        "w", encoding="utf-8"
    ) as handle:
        json.dump(
            summary,
            handle,
            indent=4,
            ensure_ascii=False
        )
    for key, value in summary.items():
        LOGGER.info("%s: %s", key, value)
    elapsed = time.perf_counter() - start_time
    LOGGER.info(
        "Pipeline completed in %.2f seconds",
        elapsed
    )
    return 0



def main() -> int:
    """Return nonzero exit codes on incomplete or failed processing."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', type=Path, default=ROOT / 'config/config.yaml')
    parser.add_argument('--verbose', action='store_true')
    args = parser.parse_args()
    try:
        settings = load_settings(args.config)
        configure_logging(settings.log_file, args.verbose or settings.verbose)
        LOGGER.info('Starting with config %s', args.config)
        return run(settings)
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