"""Результаты ADMIXTURE для 1000G: выбор K и доли происхождения по образцам

Читает то, что получили run_admixture_1000g.sh:
log<K>.out (там строка CV error (K=..)), data.fam (порядок образцов), data.<K>.Q (доли компонентов).

Что делает:
  1. Собирает CV error по всем K и печатает варианты выбора K (по умолчанию используется локоть кривой):
       - локоть кривой CV error (K, где падение ошибки замедляется);
       - минимум CV error (чем меньше ошибка, тем лучше);
       - все локальные минимумы (K, у которого ошибка меньше, чем у соседей K-1 и K+1);
  2. Для выбранного K (RULE или K_OVERRIDE) пишет admixture_K<k>.tsv: sample_id, доли компонентов,
     главный компонент и его доля, и сводку samples_1000g_admixture.tsv (сводка + доли).
  3. Считает средние доли компонентов по суперпопуляциям и по 26 популяциям (чтобы понять, какой компонент
     каким людям соответствует) и рисует по популяциям картинку.
  4. Рисует график CV error по K.
"""
import csv
import math
import re
import sys
from collections import defaultdict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap

from popgen_common import find_project_dir, SUPERPOP_ORDER

# ============================== НАСТРОЙКИ ====================================
PROJECT_DIR = find_project_dir()
ADM_DIR = PROJECT_DIR / "out" / "1000g" / "admixture"
SAMPLES_TSV = PROJECT_DIR / "out" / "1000g" / "samples_1000g.tsv"

RULE = "elbow"      # "elbow" - локоть кривой CV error (K, где резкое падение сменяется почти ровным участком);
                    # "local_min" - локальный минимум CV error (если их несколько, берётся с наименьшей ошибкой;
                    #   если нет ни одного, берётся общий минимум);
                    # "min" - просто K с минимальной CV error;
MIN_ELBOW_BEND = 0.05  # если кривая почти прямая (изгиб меньше этого), локоть не выбирается
K_OVERRIDE = None   # если задать число (например 5), оно будет использовано вместо правила

def read_cv_errors(adm_dir):
    """{K: CV error} из файлов log*.out."""
    cv = {}
    for p in sorted(adm_dir.glob("log*.out")):
        text = p.read_text(encoding="utf-8", errors="replace")
        m = re.search(r"CV error \(K=(\d+)\):\s*([0-9.eE+-]+)", text)
        if m:
            cv[int(m.group(1))] = float(m.group(2))
    return cv


def local_extrema(cv):
    """Возвращает (локальные минимумы, локальные максимумы) среди внутренних K (у которых есть оба соседа)."""
    ks = sorted(cv)
    mins, maxs = [], []
    for a, b, c in zip(ks, ks[1:], ks[2:]):
        if c - b != 1 or b - a != 1:
            continue
        if cv[b] < cv[a] and cv[b] < cv[c]:
            mins.append(b)
        if cv[b] > cv[a] and cv[b] > cv[c]:
            maxs.append(b)
    return mins, maxs


def elbow_k(cv):
    """K в "локте" кривой CV error: точка, дальше всего отстоящая от прямой между первой и последней точками.
    K и ошибка приводятся к шкале 0..1, чтобы единицы измерения не влияли. Возвращает (K, расстояния по K)."""
    ks = sorted(cv)
    if len(ks) < 3:
        return None, {}
    lo, hi = min(cv.values()), max(cv.values())
    if hi == lo:
        return None, {}
    xs = [(k - ks[0]) / (ks[-1] - ks[0]) for k in ks]
    ys = [(cv[k] - lo) / (hi - lo) for k in ks]
    # прямая из (x0, y0) в (x1, y1); расстояние до неё пропорционально |(y1-y0)*(x-x0) - (x1-x0)*(y-y0)|
    x0, y0, x1, y1 = xs[0], ys[0], xs[-1], ys[-1]
    norm = math.hypot(x1 - x0, y1 - y0)
    dist = {k: abs((y1 - y0) * (x - x0) - (x1 - x0) * (y - y0)) / norm for k, x, y in zip(ks, xs, ys)}
    best = max(dist, key=dist.get)
    if dist[best] < MIN_ELBOW_BEND:  # кривая почти прямая: локтя нет
        return None, dist
    return best, dist


def choose_k(cv, rule):
    if rule == "elbow":
        k, _ = elbow_k(cv)
        return k
    if rule == "local_min":
        mins, _ = local_extrema(cv)
        if mins:
            return min(mins, key=cv.get)
        print("Локальных минимумов нет (ошибка падает или растёт на всём диапазоне K): беру общий минимум. "
              "Если он на краю диапазона, расширь KMIN/KMAX в run_admixture_1000g.sh.")
        return min(cv, key=cv.get)
    if rule == "min":
        return min(cv, key=cv.get)
    raise ValueError("RULE должен быть 'elbow', 'local_min', 'min'")


def read_fam_ids(path):
    with open(path, encoding="utf-8") as f:
        return [line.split()[1] for line in f if line.strip()]


def read_q(path):
    with open(path, encoding="utf-8") as f:
        return [[float(x) for x in line.split()] for line in f if line.strip()]


def write_tsv(rows, path, fieldnames=None):
    fieldnames = fieldnames or list(rows[0].keys())
    with open(path, "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def plot_cv(cv, chosen, path):
    ks = sorted(cv)
    fig, ax = plt.subplots(figsize=(6, 3.8))
    ax.plot(ks, [cv[k] for k in ks], "-o", color="#257de0", lw=2, ms=6)
    if chosen in cv:
        ax.plot([chosen], [cv[chosen]], "o", ms=12, mfc="none", mec="#1a1a1a", mew=1.5)
        ax.annotate(f"выбрано K={chosen}", (chosen, cv[chosen]), textcoords="offset points", xytext=(8, 10), fontsize=9)
    ax.set_xlabel("K (число компонентов)")
    ax.set_ylabel("CV error")
    ax.set_xticks(ks)
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", color="#e6e6e6", lw=0.8)
    ax.set_axisbelow(True)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def population_table(samples, by_id, cols, k, adm_dir):
    """Средние доли компонентов по популяциям: какая популяция к какому компоненту относится."""
    acc = defaultdict(lambda: [0, [0.0] * k, ""])
    for s in samples:
        r = by_id.get(s["sample_id"])
        if r and s.get("selection_category") == "ok" and s.get("population"):
            a = acc[s["population"]]
            a[0] += 1
            a[2] = s.get("superpopulation", "")
            for i, c in enumerate(cols):
                a[1][i] += float(r[c])
    if not acc:
        return
    order = {sp: i for i, sp in enumerate(SUPERPOP_ORDER)}
    pops = sorted(acc, key=lambda p: (order.get(acc[p][2], 99), p))
    table, mat = [], []
    for p in pops:
        n, sums, sp = acc[p]
        means = [x / n for x in sums]
        mat.append(means)
        top = max(range(k), key=lambda i: means[i])
        table.append({"population": p, "superpopulation": sp, "n": n, "main_component": f"c{top + 1}",
                      "main_component_share": round(means[top], 3),
                      **{f"c{i + 1}": round(means[i], 3) for i in range(k)}})
    write_tsv(table, adm_dir / f"admixture_K{k}_mean_by_population.tsv")
    print("Главный компонент по популяциям (популяция, n, компонент, средняя доля):")
    for t in table:
        print(f"   {t['population']:4s} {t['superpopulation']:4s} n={t['n']:3d}  {t['main_component']}  {t['main_component_share']}")

    # картинка: строки - популяции, столбцы - компоненты, цвет - средняя доля
    cmap = LinearSegmentedColormap.from_list("blue", ["#f4f8fd", "#257de0", "#0b2f66"])
    m = np.array(mat)
    fig, ax = plt.subplots(figsize=(1.2 + 0.7 * k, 1.0 + 0.27 * len(pops)))
    im = ax.imshow(m, cmap=cmap, vmin=0, vmax=1, aspect="auto")
    for i in range(len(pops)):
        for j in range(k):
            if m[i, j] >= 0.1:
                ax.text(j, i, f"{m[i, j]:.2f}".lstrip("0"), ha="center", va="center", fontsize=7,
                        color="white" if m[i, j] > 0.5 else "#191919")
    ax.set_xticks(range(k))
    ax.set_xticklabels([f"c{i + 1}" for i in range(k)], fontsize=9)
    ax.set_yticks(range(len(pops)))
    ax.set_yticklabels([f"{p} ({acc[p][2]})" for p in pops], fontsize=8)
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    # тонкие линии между суперпопуляциями
    for i in range(1, len(pops)):
        if acc[pops[i]][2] != acc[pops[i - 1]][2]:
            ax.axhline(i - 0.5, color="white", lw=3)
    cb = fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02)
    cb.set_label("средняя доля компонента", fontsize=8, color="#666666")
    cb.ax.tick_params(labelsize=8, length=0)
    cb.outline.set_visible(False)
    fig.suptitle(f"ADMIXTURE K={k}: доли компонентов по популяциям\n(цифры показаны для долей от 0,10)",
                 fontsize=10, color="#191919", x=0.02, ha="left")
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(adm_dir / f"admixture_K{k}_by_population.png", dpi=200)
    plt.close(fig)


def main():
    cv = read_cv_errors(ADM_DIR)
    if not cv:
        sys.exit(f"Не нашла log*.out с CV error в {ADM_DIR}. Сначала запусти run_admixture_1000g.sh")
    print("CV error по K:")
    for k in sorted(cv):
        print(f"  K={k}: {cv[k]:.5f}")
    mins, maxs = local_extrema(cv)
    print(f"Минимум CV error: K={min(cv, key=cv.get)}")
    print(f"Локальные минимумы: {mins or 'нет'}; локальные максимумы: {maxs or 'нет'}")
    ek, dist = elbow_k(cv)
    if ek:
        print(f"Локоть кривой: K={ek}. Расстояние до прямой по K (больше = сильнее изгиб): "
              + ", ".join(f"K={x}: {dist[x]:.2f}" for x in sorted(dist)))

    k = K_OVERRIDE if K_OVERRIDE else choose_k(cv, RULE)
    if k is None:
        sys.exit("По выбранному правилу K не найден (нет локтя или подходящих экстремумов). "
                 "Смотри график и задай K_OVERRIDE вручную.")
    print(f"Использую K={k} (задано вручную: K_OVERRIDE)" if K_OVERRIDE else f"Использую K={k} (правило: {RULE})")

    ids = read_fam_ids(ADM_DIR / "data.fam")
    q = read_q(ADM_DIR / f"data.{k}.Q")
    if len(ids) != len(q):
        sys.exit(f"Число образцов в data.fam ({len(ids)}) не совпадает с числом строк в data.{k}.Q ({len(q)})")

    cols = [f"admix_K{k}_c{i + 1}" for i in range(k)]
    rows = []
    for sid, shares in zip(ids, q):
        top = max(range(k), key=lambda i: shares[i])
        row = {"sample_id": sid, f"admix_K{k}_main": top + 1, f"admix_K{k}_main_share": round(shares[top], 4)}
        row.update({c: round(s, 4) for c, s in zip(cols, shares)})
        rows.append(row)
    out_q = ADM_DIR / f"admixture_K{k}.tsv"
    write_tsv(rows, out_q)
    print("Доли по образцам:", out_q)

    plot_cv(cv, k, ADM_DIR / "admixture_cv_error.png")

    if SAMPLES_TSV.is_file():
        with open(SAMPLES_TSV, encoding="utf-8-sig", newline="") as f:
            samples = list(csv.DictReader(f, delimiter="\t"))
        by_id = {r["sample_id"]: r for r in rows}
        merged = []
        for s in samples:
            new = dict(s)
            r = by_id.get(s["sample_id"])
            for c in [f"admix_K{k}_main", f"admix_K{k}_main_share", *cols]:
                new[c] = r[c] if r else ""
            merged.append(new)
        n_with = sum(1 for s in samples if s["sample_id"] in by_id)
        out_s = SAMPLES_TSV.with_name("samples_1000g_admixture.tsv")
        write_tsv(merged, out_s, list(merged[0].keys()))
        print(f"Сводка с долями: {out_s} (доли есть у {n_with} из {len(samples)} образцов)")

        # средние доли по суперпопуляциям (только образцы из анализа)
        acc = defaultdict(lambda: [0, [0.0] * k])
        for s in samples:
            r = by_id.get(s["sample_id"])
            if r and s.get("selection_category") == "ok" and s.get("superpopulation"):
                a = acc[s["superpopulation"]]
                a[0] += 1
                for i, c in enumerate(cols):
                    a[1][i] += float(r[c])
        order = [x for x in SUPERPOP_ORDER if x in acc] + sorted(x for x in acc if x not in SUPERPOP_ORDER)
        table = [{"superpopulation": sp, "n": acc[sp][0],
                  **{f"c{i + 1}": round(acc[sp][1][i] / acc[sp][0], 3) for i in range(k)}} for sp in order]
        out_t = ADM_DIR / f"admixture_K{k}_mean_by_superpopulation.tsv"
        if table:
            write_tsv(table, out_t)
            print("Средние доли компонентов по суперпопуляциям:")
            for t in table:
                print("  ", t["superpopulation"], t["n"], [t[f"c{i + 1}"] for i in range(k)])
        population_table(samples, by_id, cols, k, ADM_DIR)
    else:
        print("Нет", SAMPLES_TSV, "- пропускаю объединение со сводкой")
    print("Результаты в:", ADM_DIR)


if __name__ == "__main__":
    main()