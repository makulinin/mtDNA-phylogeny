"""Связь гаплогруппы мтДНК с группой по аутосомам: "гаплогруппа x группа".

Читает samples_1000g_admixture.tsv (если нет, то samples_1000g.tsv)
и для каждого анализа из ANALYSES делает:
  1. таблицу сопряжённости - сколько людей с каждой гаплогруппой в каждой группе;
  2. общий тест "зависит ли гаплогруппа от группы": хи-квадрат, p-значение методом перестановок,
     Cramers V (сила связи от 0 до 1);
  3. для каждой пары (гаплогруппа, группа): обогащение = сколько людей есть / сколько ожидалось бы без связи,
     p-значение (точный критерий Фишера, односторонний, на избыток) и q (поправка Бенджамини-Хохберга
     на множество пар);
  4. тепловую карту обогащения (для макрогаплогрупп).

Анализы:
  - "superpopulation": группа = суперпопуляция 1000G (известный ответ, проверка скрипта);
  - "admixture": группа = главный компонент ADMIXTURE (если доля главного компонента >= ASSIGN_THRESHOLD,
    иначе человек считается смешанным и в тест не берётся).
Для Генотековских данных достаточно поменять входную таблицу, GROUP_COLUMN и HAP_COLUMN.
"""
import csv
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap

from popgen_common import GRID, INK, INK_SECONDARY, SUPERPOP_ORDER, find_project_dir

# НАСТРОЙКИ
PROJECT_DIR = find_project_dir()
OUT_1000G = PROJECT_DIR / "out" / "1000g"
SAMPLES_TSV = OUT_1000G / "samples_1000g_admixture.tsv"      # если нет, возьмётся samples_1000g.tsv
OUT_DIR = OUT_1000G / "association"

HAP_COLUMNS = ["macro_haplogroup", "haplogroup"]  # уровни гаплогруппы, для которых считаем
MIN_HAP_N = 10          # гаплогруппы, у которых людей меньше, объединяются в "other (rare)" и не тестируются
MIN_GROUP_N = 10        # группы, где людей меньше, не берутся
ASSIGN_THRESHOLD = 0.5  # для ADMIXTURE: минимальная доля главного компонента (0.5 = 50%)
PERMUTATIONS = 2000     # число перестановок для общего теста
SEED = 1
ALPHA = 0.05            # порог значимости для q


# статистика
def log_choose(n, k):
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)


def fisher_greater(a, hap_n, grp_n, total):
    """P(X >= a), где X ~ гипергеометрическое: из total людей hap_n с гаплогруппой, grp_n в группе.
    Односторонний точный критерий Фишера на избыток."""
    hi = min(hap_n, grp_n)
    lo_possible = max(0, hap_n + grp_n - total)
    a = max(a, lo_possible)
    if a > hi:
        return 0.0
    denom = log_choose(total, grp_n)
    terms = [log_choose(hap_n, k) + log_choose(total - hap_n, grp_n - k) - denom for k in range(a, hi + 1)]
    m = max(terms)
    return min(1.0, math.exp(m) * sum(math.exp(t - m) for t in terms))


def benjamini_hochberg(pvals):
    n = len(pvals)
    order = sorted(range(n), key=lambda i: pvals[i])
    q = [0.0] * n
    prev = 1.0
    for rank in range(n, 0, -1):
        i = order[rank - 1]
        prev = min(prev, pvals[i] * n / rank)
        q[i] = prev
    return q


def chi2_stat(table):
    table = np.asarray(table, dtype=float)
    expected = table.sum(1, keepdims=True) * table.sum(0, keepdims=True) / table.sum()
    return float(((table - expected) ** 2 / expected).sum())


def permutation_pvalue(hap_idx, grp_idx, n_hap, n_grp, reps, rng):
    """p-значение общего теста: случайно перемешиваем метки групп и смотрим, как часто хи-квадрат не меньше."""
    def stat(g):
        t = np.bincount(hap_idx * n_grp + g, minlength=n_hap * n_grp).reshape(n_hap, n_grp)
        return chi2_stat(t)
    obs = stat(grp_idx)
    ge = sum(stat(rng.permutation(grp_idx)) >= obs for _ in range(reps))
    return obs, (ge + 1) / (reps + 1)


# данные
def read_table(path):
    with open(path, encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def find_admixture_columns(rows):
    """Находит колонки admix_K<k>_main и admix_K<k>_main_share."""
    cols = [c for c in rows[0] if c.startswith("admix_K") and c.endswith("_main")]
    return (cols[0], cols[0] + "_share") if cols else (None, None)


def name_components(rows, main_col, share_col):
    """Подписывает компоненты ADMIXTURE по самой частой суперпопуляции среди людей этого компонента."""
    by = defaultdict(Counter)
    for r in rows:
        if r.get(main_col) and r.get("superpopulation"):
            by[r[main_col]][r["superpopulation"]] += 1
    names = {}
    for comp, cnt in by.items():
        sp, n = cnt.most_common(1)[0]
        names[comp] = f"c{comp} ({sp}, {n * 100 // sum(cnt.values())}%)"
    return names


def build_groups(rows, analysis):
    """Возвращает [(sample_row, group_label)] и сколько людей отброшено (нет группы или смешанные)."""
    out, dropped = [], 0
    if analysis == "superpopulation":
        for r in rows:
            g = r.get("superpopulation")
            if g:
                out.append((r, g))
            else:
                dropped += 1
        return out, dropped
    main_col, share_col = find_admixture_columns(rows)
    if main_col is None:
        return None, 0
    names = name_components(rows, main_col, share_col)
    for r in rows:
        try:
            share = float(r[share_col])
        except (KeyError, ValueError):
            dropped += 1
            continue
        if r.get(main_col) and share >= ASSIGN_THRESHOLD:
            out.append((r, names.get(r[main_col], f"c{r[main_col]}")))
        else:
            dropped += 1
    return out, dropped


def analyse(pairs, hap_col, label, out_dir, rng):
    # группы и гаплогруппы с достаточным числом людей
    grp_n = Counter(g for _, g in pairs)
    groups = [g for g, n in grp_n.items() if n >= MIN_GROUP_N]
    pairs = [(r, g) for r, g in pairs if g in groups and r.get(hap_col)]
    hap_total = Counter(r[hap_col] for r, _ in pairs)
    pool = lambda h: h if hap_total[h] >= MIN_HAP_N else "other (rare)"
    cells = Counter((pool(r[hap_col]), g) for r, g in pairs)
    haps = sorted({h for h, _ in cells}, key=lambda h: (h == "other (rare)", -sum(cells[(h, g)] for g in groups), h))
    order = {g: i for i, g in enumerate(SUPERPOP_ORDER)}
    groups = sorted(groups, key=lambda g: (order.get(g, 99), g))
    N = len(pairs)
    if len(haps) < 2 or len(groups) < 2:
        print(f"  [{label} / {hap_col}] слишком мало гаплогрупп или групп для теста")
        return None
    table = np.array([[cells[(h, g)] for g in groups] for h in haps])
    row_n, col_n = table.sum(1), table.sum(0)

    # 1. таблица сопряжённости
    with open(out_dir / f"contingency_{label}_{hap_col}.tsv", "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow([hap_col, *groups, "total"])
        for h, row in zip(haps, table):
            w.writerow([h, *row.tolist(), int(row.sum())])
        w.writerow(["total", *col_n.tolist(), N])

    # 2. общий тест
    hap_idx = np.array([haps.index(pool(r[hap_col])) for r, _ in pairs])
    grp_idx = np.array([groups.index(g) for _, g in pairs])
    chi2, p_perm = permutation_pvalue(hap_idx, grp_idx, len(haps), len(groups), PERMUTATIONS, rng)
    v = math.sqrt(chi2 / (N * min(len(haps) - 1, len(groups) - 1)))

    # 3. пары
    res = []
    for i, h in enumerate(haps):
        if h == "other (rare)":
            continue
        for j, g in enumerate(groups):
            a = int(table[i, j])
            exp = row_n[i] * col_n[j] / N
            res.append({"haplogroup": h, "group": g, "n": a, "n_haplogroup": int(row_n[i]), "n_group": int(col_n[j]),
                        "expected": round(exp, 2), "enrichment": round(a / exp, 3) if exp else "",
                        "p_enriched": fisher_greater(a, int(row_n[i]), int(col_n[j]), N)})
    q = benjamini_hochberg([r["p_enriched"] for r in res])
    for r, qq in zip(res, q):
        r["q"] = qq
        r["p_enriched"] = float(f"{r['p_enriched']:.3g}")
        r["q"] = float(f"{qq:.3g}")
    res.sort(key=lambda r: (r["q"], -float(r["enrichment"] or 0)))
    with open(out_dir / f"association_pairs_{label}_{hap_col}.tsv", "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res[0]), delimiter="\t")
        w.writeheader()
        w.writerows(res)
    n_sig = sum(r["q"] < ALPHA and float(r["enrichment"] or 0) > 1 for r in res)
    print(f"  [{label} / {hap_col}] людей {N}, гаплогрупп {len(haps)}, групп {len(groups)}: "
          f"chi2 = {chi2:.0f}, p(перестановки) = {p_perm:.4f}, Cramér's V = {v:.3f}; "
          f"пар с обогащением (q < {ALPHA}): {n_sig} из {len(res)}")

    # 4. тепловая карта
    if len(haps) <= 40:
        plot_heatmap(haps, groups, table, res, out_dir / f"heatmap_{label}_{hap_col}.png", label, hap_col)
    return {"analysis": label, "haplogroup_level": hap_col, "n_samples": N, "n_haplogroups": len(haps),
            "n_groups": len(groups), "chi2": round(chi2, 1), "p_permutation": p_perm, "cramers_v": round(v, 3),
            "pairs_enriched_q_lt_alpha": n_sig, "pairs_tested": len(res)}


def plot_heatmap(haps, groups, table, res, path, label, hap_col):
    exp = table.sum(1, keepdims=True) * table.sum(0, keepdims=True) / table.sum()
    log_enr = np.log2((table + 0.5) / (exp + 0.5))  # +0.5, чтобы нули не давали минус бесконечность
    log_enr = np.clip(log_enr, -3, 3)
    q_of = {(r["haplogroup"], r["group"]): r["q"] for r in res}
    cmap = LinearSegmentedColormap.from_list("div", ["#257de0", "#f2f2f2", "#f47230"])  # синий - меньше, оранжевый - больше
    fig, ax = plt.subplots(figsize=(1.0 + 0.95 * len(groups), 1.2 + 0.32 * len(haps)))
    im = ax.imshow(log_enr, cmap=cmap, vmin=-3, vmax=3, aspect="auto")
    for i, h in enumerate(haps):
        for j, g in enumerate(groups):
            star = "*" if q_of.get((h, g), 1) < ALPHA and table[i, j] > exp[i, j] else ""
            ax.text(j, i, f"{table[i, j]}{star}", ha="center", va="center", fontsize=8, color=INK)
    ax.set_xticks(range(len(groups)))
    ax.set_xticklabels(groups, rotation=30, ha="right", fontsize=9)
    ax.set_yticks(range(len(haps)))
    ax.set_yticklabels(haps, fontsize=9)
    ax.set_xticks(np.arange(-0.5, len(groups)), minor=True)
    ax.set_yticks(np.arange(-0.5, len(haps)), minor=True)
    ax.grid(which="minor", color="white", linewidth=1.5)
    ax.tick_params(which="both", length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    cb = fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02)
    cb.set_ticks([-3, -2, -1, 0, 1, 2, 3])
    cb.set_ticklabels(["1/8", "1/4", "1/2", "1", "2", "4", "8"])
    cb.ax.tick_params(labelsize=8, length=0)
    cb.set_label("во сколько раз людей больше/меньше, чем ожидалось", fontsize=8, color=INK_SECONDARY)
    cb.outline.set_visible(False)
    ax.set_title(f"{hap_col} x {label}\nчисло людей; * = обогащение (q < {ALPHA})", fontsize=10, color=INK, loc="left")
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def main():
    path = SAMPLES_TSV if SAMPLES_TSV.is_file() else OUT_1000G / "samples_1000g.tsv"
    if not path.is_file():
        sys.exit(f"Не найден файл {path}. Сначала запусти mutations.py")
    rows = [r for r in read_table(path) if r.get("selection_category", "ok") == "ok"]
    print(f"Образцов в анализе: {len(rows)} (из {path.name})")
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)

    summary = []
    for label in ("superpopulation", "admixture"):
        pairs, dropped = build_groups(rows, label)
        if pairs is None:
            print(f"Анализ '{label}': нет колонок ADMIXTURE (запусти admixture_k.py), пропускаю")
            continue
        extra = f", отброшено (нет группы или доля < {ASSIGN_THRESHOLD:.0%}): {dropped}" if dropped else ""
        print(f"Анализ '{label}': людей {len(pairs)}{extra}")
        for hap_col in HAP_COLUMNS:
            if hap_col not in rows[0]:
                continue
            s = analyse(pairs, hap_col, label, OUT_DIR, rng)
            if s:
                summary.append(s)
    if summary:
        with open(OUT_DIR / "association_summary.tsv", "w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(summary[0]), delimiter="\t")
            w.writeheader()
            w.writerows(summary)
    print("Результаты в:", OUT_DIR)


if __name__ == "__main__":
    main()