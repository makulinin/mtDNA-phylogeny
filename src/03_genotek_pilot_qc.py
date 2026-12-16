import csv
import matplotlib.pyplot as plt
import json
import yaml
from pathlib import Path
from collections import Counter

# Корневая папка проекта
PROJECT_DIR = Path(__file__).resolve().parents[1]

# Загружаем настройки
CONFIG_PATH = PROJECT_DIR / "config" / "config.yaml"

with open(CONFIG_PATH, "r", encoding="utf-8") as file:
    config = yaml.safe_load(file)

# Настройки Genotek
genotek_config = config["genotek_pilot"]

GENOTEK_DIR = Path(genotek_config["data_dir"])
MT_JSONL = GENOTEK_DIR / "mt.jsonl"
FASTA_DIR = GENOTEK_DIR / "fasta"

RESULTS_DIR = PROJECT_DIR / genotek_config["output_dir"]
RESULTS_DIR.mkdir(parents=True, exist_ok=True)

results_dir = RESULTS_DIR

records = []

with open(MT_JSONL, "r", encoding="utf-8") as file:
    for line in file:
        records.append(json.loads(line))

print(len(records))
print(records[0])

# Проверяем, какие поля есть в записях
all_keys = set()
for record in records:
    all_keys.update(record.keys())

print("Поля в JSONL:")
print(all_keys)

# Проверяем типы значений
for key in sorted(all_keys):
    types = set()

    for record in records:
        if key in record:
            types.add(type(record[key]).__name__)

    print(key, types)

# Проверяем, сколько записей заполнено в каждом поле

for key in sorted(all_keys):
    filled = 0
    empty = 0

    for record in records:
        value = record.get(key)

        if value is None or value == "":
            empty += 1
        else:
            filled += 1

    print(f"{key}: заполнено {filled}, пусто {empty}")

# Проверяем количество мутаций в каждой записи
mutation_counts = []

for record in records:
    mutations = record["list_of_mut_all"]
    mutation_counts.append(len(mutations))

print("Минимальное количество мутаций:", min(mutation_counts))
print("Максимальное количество мутаций:", max(mutation_counts))
print("Среднее количество мутаций:", sum(mutation_counts) / len(mutation_counts))

# Считаем записи с пустым списком мутаций

empty_mutations = 0

for record in records:
    if len(record["list_of_mut_all"]) == 0:
        empty_mutations += 1

print("Записей без мутаций:", empty_mutations)

# Считаем среднее количество мутаций в записях,где список мутаций не пустой

valid_counts = []

for record in records:
    mutations = record["list_of_mut_all"]

    if len(mutations) > 0:
        valid_counts.append(len(mutations))

print("Количество записей с мутациями:", len(valid_counts))
print("Среднее количество мутаций:", sum(valid_counts) / len(valid_counts))

# структура элементов списка мутаций

mutation_keys = set()

for record in records:
    for mutation in record["list_of_mut_all"]:
        mutation_keys.update(mutation.keys())

print("Поля внутри мутаций:", mutation_keys)

# несколько примеров

for record in records:
    if len(record["list_of_mut_all"]) > 0:
        print(record["sample_id"])
        print(record["list_of_mut_all"][:3])
        break

# все уникальные обозначения SNP

all_snps = set()

for record in records:
    for mutation in record["list_of_mut_all"]:
        all_snps.add(mutation["SNP"])

print("Количество уникальных SNP:", len(all_snps))

print("Примеры SNP:")
for snp in sorted(all_snps)[:30]:
    print(snp)

# в скольких образцах встречается каждый SNP

snp_counts = {}

for record in records:
    for mutation in record["list_of_mut_all"]:
        snp = mutation["SNP"]

        if snp not in snp_counts:
            snp_counts[snp] = 0

        snp_counts[snp] += 1

# Выводим 20 самых частых SNP

sorted_snps = sorted(
    snp_counts.items(),
    key=lambda x: x[1],
    reverse=True
)

for snp, count in sorted_snps[:20]:
    print(snp, count)

# повторяются ли SNP внутри одного образца

duplicate_samples = 0
duplicate_total = 0

for record in records:
    snps = []

    for mutation in record["list_of_mut_all"]:
        snps.append(mutation["SNP"])

    unique_snps = set(snps)

    if len(snps) != len(unique_snps):
        duplicate_samples += 1
        duplicate_total += len(snps) - len(unique_snps)

print("Образцов с повторяющимися SNP:", duplicate_samples)
print("Всего повторных записей SNP:", duplicate_total)

# Рассчитываем частоты SNP среди образцов с мутациями

total_samples = len(valid_counts)

print("Всего образцов с результатами:", total_samples)
print()

for snp, count in sorted_snps[:20]:
    frequency = count / total_samples * 100
    print(f"{snp}: {count} образцов ({frequency:.2f}%)")

import csv

# таблица частот всех SNP

with open(results_dir / "snp_frequencies.csv", "w", newline="", encoding="utf-8-sig") as file:
    writer = csv.writer(file, delimiter=";")

    writer.writerow([
        "SNP",
        "Sample_count",
        "Frequency_percent"
    ])

    for snp, count in sorted_snps:
        frequency = count / total_samples * 100

        writer.writerow([
            snp,
            count,
            round(frequency, 2)
        ])

print("Таблица SNP сохранена!")

from collections import Counter

# частоты гаплогрупп

haplogroup_counts = Counter()

for record in records:
    haplogroup = record["hap_short"]
    haplogroup_counts[haplogroup] += 1

# 20 самых частых гаплогрупп

for haplogroup, count in haplogroup_counts.most_common(20):
    frequency = count / len(records) * 100
    print(f"{haplogroup}: {count} ({frequency:.2f}%)")

from collections import Counter

# два счетчика
haplogroups_haplogrep = Counter()
haplogroups_deep = Counter()

for record in records:
    haplogroup = record["hap_short"]

    if record["version"] is not None:
        haplogroups_haplogrep[haplogroup] += 1
    else:
        haplogroups_deep[haplogroup] += 1

# результаты для каждой группы

print("=== HaploGrep (696 образцов) ===")

for haplogroup, count in haplogroups_haplogrep.most_common(15):
    frequency = count / 696 * 100
    print(f"{haplogroup}: {count} ({frequency:.2f}%)")

print("\n=== Deep classification (304 образца) ===")

for haplogroup, count in haplogroups_deep.most_common(15):
    frequency = count / 304 * 100
    print(f"{haplogroup}: {count} ({frequency:.2f}%)")

import csv

groups = [
    ("All", haplogroup_counts),
    ("HaploGrep", haplogroups_haplogrep),
    ("Deep", haplogroups_deep)
]

with open(results_dir / "haplogroup_frequencies.csv", "w", newline="", encoding="utf-8-sig") as file:
    writer = csv.writer(file, delimiter=";")

    writer.writerow([
        "Group",
        "Haplogroup",
        "Sample_count",
        "Frequency_percent"
    ])

    for group_name, counts in groups:
        total = sum(counts.values())

        for haplogroup, count in sorted(
            counts.items(),
            key=lambda item: item[1],
            reverse=True
        ):
            frequency = count / total * 100

            writer.writerow([
                group_name,
                haplogroup,
                count,
                round(frequency, 2)
            ])

print("Таблица сохранена: haplogroup_frequencies.csv")

# Получаем список всех файлов
fasta_dir = FASTA_DIR

files = [file for file in fasta_dir.iterdir() if file.is_file()]

print("Всего файлов:", len(files))

# Считаем расширения файлов
extensions = Counter(file.suffix.lower() for file in files)

print("\nРасширения файлов:")
for extension, count in extensions.items():
    print(extension, count)

# первые 10 названий
print("\nПримеры файлов:")
for file in files[:10]:
    print(file.name)

from collections import Counter

fasta_stats = []

for file_path in fasta_dir.glob("*.fa"):
    sequences = []
    current_sequence = ""

    with open(file_path, "r", encoding="utf-8") as file:
        for line in file:
            line = line.strip()

            if line.startswith(">"):
                if current_sequence:
                    sequences.append(current_sequence)
                current_sequence = ""

            elif line:
                current_sequence += line.upper()

        if current_sequence:
            sequences.append(current_sequence)

    for sequence in sequences:
        fasta_stats.append({
            "file": file_path.name,
            "length": len(sequence),
            "N_count": sequence.count("N"),
            "other_chars": len(set(sequence) - set("ACGTN")),
            "sequence_count": len(sequences)
        })

# Общая статистика

lengths = [item["length"] for item in fasta_stats]

print("Всего последовательностей:", len(fasta_stats))
print("Минимальная длина:", min(lengths))
print("Максимальная длина:", max(lengths))
print("Средняя длина:", sum(lengths) / len(lengths))

# Распределение длин

print("\nРаспределение длин:")
for length, count in sorted(Counter(lengths).items()):
    print(f"{length}: {count}")

# Неопределённые нуклеотиды

sequences_with_N = sum(
    1 for item in fasta_stats if item["N_count"] > 0
)

total_N = sum(item["N_count"] for item in fasta_stats)

print("\nПоследовательностей с N:", sequences_with_N)
print("Всего символов N:", total_N)

# Другие символы, кроме A, C, G, T, N

sequences_with_other = sum(
    1 for item in fasta_stats if item["other_chars"] > 0
)

print("Последовательностей с другими символами:", sequences_with_other)

# Проверка количества последовательностей в файле

files_with_multiple = [
    item for item in fasta_stats if item["sequence_count"] != 1
]

print("Файлов с количеством записей, отличным от 1:", len(files_with_multiple))

from collections import Counter

n_counts = Counter()
n_positions = Counter()

for file_path in fasta_dir.glob("*.fa"):
    sequence = ""

    with open(file_path, "r", encoding="utf-8") as file:
        for line in file:
            line = line.strip()

            if line and not line.startswith(">"):
                sequence += line.upper()

    n_counts[sequence.count("N")] += 1

    for position, nucleotide in enumerate(sequence, start=1):
        if nucleotide == "N":
            n_positions[position] += 1

print("Количество N в одной последовательности:")
for count, samples in sorted(n_counts.items()):
    print(f"{count} N: {samples} образцов")

print("\nНаиболее частые позиции N:")
for position, count in n_positions.most_common(20):
    print(f"Позиция {position}: {count} образцов")

# ID из JSONL
json_ids = {record["sample_id"] for record in records}

# ID из FASTA
fasta_ids = set()

for file_path in fasta_dir.glob("*.fa"):
    sample_id = file_path.name.split("_")[0]
    fasta_ids.add(sample_id)

print("Уникальных ID в JSONL:", len(json_ids))
print("Уникальных ID в FASTA:", len(fasta_ids))

# Проверяем совпадения

print("\nЕсть в JSONL, но нет в FASTA:", len(json_ids - fasta_ids))
print("Есть в FASTA, но нет в JSONL:", len(fasta_ids - json_ids))
print("Общих ID:", len(json_ids & fasta_ids))

# Папка для результатов
results_dir = RESULTS_DIR

# 1. QC-таблица FASTA по каждому образцу

fasta_qc = []
n_positions = Counter()

for file_path in sorted(fasta_dir.glob("*.fa")):
    sequence = ""

    with open(file_path, "r", encoding="utf-8") as file:
        for line in file:
            line = line.strip()

            if line and not line.startswith(">"):
                sequence += line.upper()

    sample_id = file_path.name.split("_")[0]

    other_symbols = sorted(set(sequence) - set("ACGTN"))

    fasta_qc.append({
        "sample_id": sample_id,
        "file": file_path.name,
        "length": len(sequence),
        "N_count": sequence.count("N"),
        "other_symbols": "".join(other_symbols),
        "sequence_count": 1
    })

    for position, nucleotide in enumerate(sequence, start=1):
        if nucleotide == "N":
            n_positions[position] += 1

with open(
    results_dir / "fasta_qc.csv",
    "w",
    newline="",
    encoding="utf-8-sig"
) as file:
    writer = csv.DictWriter(
        file,
        fieldnames=[
            "sample_id",
            "file",
            "length",
            "N_count",
            "other_symbols",
            "sequence_count"
        ],
        delimiter=";"
    )
    writer.writeheader()
    writer.writerows(fasta_qc)

print("Сохранён fasta_qc.csv")

# 2. Таблица частот позиций N

with open(
    results_dir / "N_position_frequencies.csv",
    "w",
    newline="",
    encoding="utf-8-sig"
) as file:
    writer = csv.writer(file, delimiter=";")

    writer.writerow([
        "Position",
        "Sample_count",
        "Frequency_percent"
    ])

    for position, count in sorted(n_positions.items()):
        writer.writerow([
            position,
            count,
            round(count / len(fasta_qc) * 100, 2)
        ])

print("Сохранён N_position_frequencies.csv")

# 3. График частот гаплогрупп
groups = [
    ("HaploGrep", haplogroups_haplogrep),
    ("Deep", haplogroups_deep)
]

fig, axes = plt.subplots(1, 2, figsize=(14, 7))

for ax, (group_name, counts) in zip(axes, groups):
    total = sum(counts.values())

    top = counts.most_common(15)
    labels = [item[0] for item in top]
    values = [item[1] / total * 100 for item in top]

    ax.barh(labels[::-1], values[::-1])
    ax.set_title(f"{group_name} (n={total})")
    ax.set_xlabel("Frequency (%)")
    ax.set_ylabel("Haplogroup")

plt.tight_layout()
plt.savefig(
    results_dir / "haplogroup_frequencies.png",
    dpi=300,
    bbox_inches="tight"
)
plt.close()

print("Сохранён haplogroup_frequencies.png")

# 4. График распределения позиций N

positions = sorted(n_positions.keys())
counts = [n_positions[position] for position in positions]

plt.figure(figsize=(12, 5))
plt.bar(positions, counts)

plt.xlabel("Position in FASTA sequence")
plt.ylabel("Number of samples with N")
plt.title("Distribution of ambiguous nucleotide positions")

plt.tight_layout()
plt.savefig(
    results_dir / "N_positions.png",
    dpi=300,
    bbox_inches="tight"
)
plt.close()

print("Сохранён N_positions.png")

# 5. Журнал  анализа
log = """
LOCAL ANALYSIS LOG

INPUT FILES:
- mt.jsonl
- 1000 FASTA files (.fa)

COMPLETED:
1. JSONL structure and basic QC.
2. Sample ID uniqueness check.
3. Version and technical placeholder checks.
4. SNP frequency calculation from list_of_mut_all.
5. Haplogroup frequency calculation using hap_short.
6. Separate frequency tables for HaploGrep and Deep groups.
7. FASTA file count and format check.
8. Sequence length and nucleotide composition QC.
9. N position distribution analysis.
10. FASTA and JSONL sample ID matching.
11. QC tables and preliminary plots.

NEXT STEPS:
1. Read README.md and DATA_DICTIONARY.md.
2. Inspect deep.jsonl and metadata.tsv.
3. Match records using tubeid.
4. Build samples_qc.tsv.
5. Analyze sampling categories, score and coverage.
6. Compare classifications where appropriate.
7. Analyze autosomal ancestry.
8. Check relatedness data.
9. Prepare final tables and plots.
"""

with open(
    results_dir / "analysis_log.txt",
    "w",
    encoding="utf-8"
) as file:
    file.write(log)

print("Сохранён analysis_log.txt")
print("\nВсе результаты сохранены в папке:", results_dir.resolve())