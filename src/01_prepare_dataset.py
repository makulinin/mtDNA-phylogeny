# Скрипт приводит исходные файлы к единому формату
# Входные данные:
# 1. FASTA-файлы митогеномов
# 2. Таблицы гаплогрупп MITOMASTER
# 3. Таблицы вариантов
# 4. Метаданные 1000 Genomes

# Скрипт формирует единую таблицу samples.tsv, содержащую информацию об образцах


import BioPython
from pathlib import Path
import pandas as pd

RESULTS_DIR=Path("results")

def load_fasta_files(seqs_dir, output_path):
    with output_path.open('w', encoding="utf-8") as seqs_file:
        for file in sorted(seqs_dir.glob(".fasta.for.mega")):
            seqs_file.write(file.read_text(encoding="utf-8"))
            seqs_file.write("\n")
        
def load_haplogroups(haplogroups_dir, output_path):
    files = list(haplogroups_dir.glob("*.haplogroup.txt"))
    tables = []
    for file in files:
        sample_id = file.name.removesuffix(".haplogroup.txt")
        df = pd.read_csv(file, sep="\t")
        df.insert(0, "sample_id", sample_id)
        tables.append(df)
    result = pd.concat(tables, ignore_index=True)
    result.to_csv(
        output_path,
        sep="\t",
        index=False
    )

def load_variants():
    pass

def load_metadata(path):
    pass

def validate_sample_ids(sequences, metadata):
    pass

def merge_sample_information(sequences, haplogroups, metadata):
    pass

def export_dataset(samples, output_dir):
    pass