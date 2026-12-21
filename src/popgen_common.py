"""Общие функции для diversity.py и structure.py (1000 Genomes).

Что есть:
  - поиск корня проекта и чтение samples_1000g.tsv (берём только selection_category == 'ok');
  - чтение FASTA и перевод в таблицу чисел (A,C,G,T = 0..3, всё остальное = 4, т.е. "нет данных");
  - haplotype diversity (Nei), nucleotide diversity (pi), FST по Hudson, рарефакция;
  - цвета и подписи для графиков.
"""
import csv
import gzip
import re
from collections import Counter
from pathlib import Path

import numpy as np

BASES = "ACGT"

# Участки, которые при филогенетическом анализе мтДНК обычно маскируют: полицитозиновые тракты
# (около 303-315 и 16184-16193), повтор AC около 515-524, позиции 3106-3107 - типичные границы
DEFAULT_MASK = [(303, 315), (515, 526), (3106, 3107), (16182, 16194)]

SUPERPOP_ORDER = ["AFR", "AMR", "EAS", "EUR", "SAS"]

SUPERPOP_COLORS = {"AFR": "#257de0", "AMR": "#f47230", "EAS": "#00b894", "EUR": "#f2a600", "SAS": "#ee7fac"}

SUPERPOP_MARKERS = {"AFR": "o", "AMR": "s", "EAS": "^", "EUR": "D", "SAS": "v"}
INK, INK_SECONDARY, GRID = "#191919", "#666666", "#e7e7e7"


def find_project_dir():
    """Ближайшая папка выше скрипта (или сама папка скрипта), где есть data/haplogroups."""
    here = Path(__file__).resolve().parent
    for d in [here, *here.parents]:
        if (d / "data" / "haplogroups").is_dir():
            return d
    return here.parent

# Таблица образцов

def load_samples(path, only_ok=True):
    path = Path(path)
    if not path.is_file():
        raise SystemExit(f"Не найден файл {path}\nСначала запусти mutations.py (режим 1000g) с метаданными.")
    with open(path, "r", encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    need = ["sample_id", "haplogroup", "macro_haplogroup", "population", "superpopulation", "selection_category"]
    missing = [c for c in need if not rows or c not in rows[0]]
    if missing:
        raise SystemExit(f"В {path.name} нет колонок {missing}. Запусти mutations.py с метаданными "
                         f"(файлы популяций должны лежать в data/).")
    if only_ok:
        rows = [r for r in rows if r["selection_category"] == "ok"]
    return rows


def group_by(rows, key):
    out = {}
    for r in rows:
        out.setdefault(r[key], []).append(r)
    return out


def pop_to_superpop(rows):
    return {r["population"]: r["superpopulation"] for r in rows}


def ordered_populations(rows):
    """Популяции в порядке: суперпопуляция, затем код популяции."""
    sp = pop_to_superpop(rows)
    rank = {s: i for i, s in enumerate(SUPERPOP_ORDER)}
    return sorted(sp, key=lambda p: (rank.get(sp[p], 99), p))

# FASTA

def _read_fasta(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    name, parts = None, []
    with opener(path, "rt", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(parts).upper()
                tokens = line[1:].split()
                name, parts = (tokens[0] if tokens else ""), []
            elif line and not line.startswith(("#", "!")):  # строки MEGA-заголовка пропускаем
                parts.append(line)
    if name is not None:
        yield name, "".join(parts).upper()

def _id_token(text):
    return re.split(r"[._\s|]", text)[0]


def load_fasta_dir(fasta_dir, wanted_ids):
    """Читает FASTA из папки, ID образца берётся из имени файла (если в файле одна последовательность)
    или из заголовка. подходит тот вариант, который есть в wanted_ids. Возвращает {id: последовательность}."""
    wanted_ids = set(wanted_ids)
    fasta_dir = Path(fasta_dir)
    # берём .fa/.fasta/.fna (в тч .gz) и имена вида HG00096.fasta.for.mega
    pat = re.compile(r"\.(fa|fasta|fna)(\.|$)")
    files = sorted(p for p in fasta_dir.iterdir() if p.is_file() and pat.search(p.name.lower()))
    seqs = {}
    for p in files:
        records = list(_read_fasta(p))
        for name, seq in records:
            candidates = ([_id_token(p.name)] if len(records) == 1 else []) + [_id_token(name)]
            sid = next((c for c in candidates if c in wanted_ids), None)
            if sid:
                seqs[sid] = seq
    return seqs, len(files)


_LUT = np.full(256, 4, dtype=np.uint8)
for _i, _b in enumerate(BASES):
    _LUT[ord(_b)] = _i


def encode_sequences(seqs, ids, mask=DEFAULT_MASK):
    """Последовательности - массив (образцы x позиции) из 0..3 (A,C,G,T) и 4 (N, IUPAC, маска).
    Берутся только последовательности самой частой длины: если длины разные, значит есть инделы
    и нужно выравнивание. такие образцы исключаются и возвращаются в списке dropped."""
    lengths = Counter(len(seqs[i]) for i in ids)
    L = lengths.most_common(1)[0][0]
    keep = [i for i in ids if len(seqs[i]) == L]
    dropped = [i for i in ids if len(seqs[i]) != L]
    arr = np.vstack([_LUT[np.frombuffer(seqs[i].encode("ascii"), dtype=np.uint8)] for i in keep])
    for a, b in mask or []:
        arr[:, a - 1:b] = 4  # координаты 1-based, включительно
    return keep, arr, dropped, L

# Формулы

def allele_counts(arr):
    """(образцы x позиции) - (позиции x 4): сколько раз встретились A, C, G, T."""
    return np.stack([(arr == a).sum(axis=0) for a in range(4)], axis=1).astype(np.int64)


def within_diversity(counts):
    """По каждой позиции: n/(n-1) * (1 - sum p_i^2). counts: (позиции x аллели). NaN, если n < 2."""
    n = counts.sum(axis=1).astype(float)
    with np.errstate(divide="ignore", invalid="ignore"):
        p = counts / n[:, None]
        h = n / (n - 1) * (1 - (p ** 2).sum(axis=1))
    h[n < 2] = np.nan
    return h


def haplotype_diversity(labels):
    """Haplotype diversity по Nei: H = n/(n-1) * (1 - sum p_i^2)."""
    n = len(labels)
    if n < 2:
        return float("nan")
    c = np.array(list(Counter(labels).values()), dtype=float)
    return float(n / (n - 1) * (1 - ((c / n) ** 2).sum()))


def nucleotide_diversity(counts):
    """pi: среднее число отличий между двумя случайными последовательностями на позицию.
    Считается по позициям, где есть данные минимум у двух образцов. Равно среднему попарному различию."""
    h = within_diversity(counts)
    ok = ~np.isnan(h)
    return float(np.nansum(h) / ok.sum()) if ok.any() else float("nan")


def segregating_sites(counts):
    return int(((counts > 0).sum(axis=1) > 1).sum())


def hudson_fst(ca, cb):
    """FST по Hudson (отношение сумм по позициям).
    ca, cb: частоты аллелей в двух популяциях, форма (позиции x аллели).
    Для последовательностей позиции это нуклеотидные позиции; для гаплогрупп это одна позиция,
    где аллели это гаплогруппы. Отрицательные значения означают практически ноль."""
    na, nb = ca.sum(axis=1).astype(float), cb.sum(axis=1).astype(float)
    ha, hb = within_diversity(ca), within_diversity(cb)
    with np.errstate(divide="ignore", invalid="ignore"):
        between = 1 - ((ca / na[:, None]) * (cb / nb[:, None])).sum(axis=1)
    ok = ~np.isnan(ha) & ~np.isnan(hb)
    if not ok.any():
        return float("nan")
    hw, hbt = ((ha + hb) / 2)[ok].sum(), between[ok].sum()
    return float(1 - hw / hbt) if hbt > 0 else float("nan")


def label_counts(labels, vocab):
    """Список меток (гаплогрупп) - вектор частот формы (1 x len(vocab))."""
    c = Counter(labels)
    return np.array([[c.get(v, 0) for v in vocab]], dtype=np.int64)


def rarefy_haplotype_diversity(labels, k, reps, rng):
    """Случайные подвыборки по k образцов без возвращения: средние H и число разных гаплотипов,
    95% интервал для H. сравнивает разнообразие популяций разного размера."""
    labels = np.asarray(labels)
    if len(labels) < k or k < 2:
        return dict(H_mean=np.nan, H_lo=np.nan, H_hi=np.nan, richness_mean=np.nan)
    _, inv = np.unique(labels, return_inverse=True)
    hs, rs = [], []
    for _ in range(reps):
        idx = rng.choice(len(inv), size=k, replace=False)
        c = np.bincount(inv[idx])
        c = c[c > 0]
        hs.append(k / (k - 1) * (1 - ((c / k) ** 2).sum()))
        rs.append(len(c))
    return dict(H_mean=float(np.mean(hs)), H_lo=float(np.percentile(hs, 2.5)),
                H_hi=float(np.percentile(hs, 97.5)), richness_mean=float(np.mean(rs)))

# Графики

def style_axes(ax):
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color("#c2c2c2")
    ax.tick_params(colors=INK_SECONDARY, labelsize=9)
    ax.xaxis.label.set_color(INK_SECONDARY)
    ax.yaxis.label.set_color(INK_SECONDARY)
    ax.title.set_color(INK)
    ax.grid(color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)


def superpop_legend(ax, superpops=SUPERPOP_ORDER, markers=True, loc="best"):
    from matplotlib.lines import Line2D
    handles = [Line2D([0], [0], marker=SUPERPOP_MARKERS[s] if markers else "s", linestyle="",
                      color=SUPERPOP_COLORS[s], markersize=8, label=s) for s in superpops if s in SUPERPOP_COLORS]
    leg = ax.legend(handles=handles, frameon=False, loc=loc, fontsize=9)
    for t in leg.get_texts():
        t.set_color(INK_SECONDARY)