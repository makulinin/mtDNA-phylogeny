"""Популяционная структура мтДНК на 1000 Genomes

Читает out/1000g/samples_1000g.tsv, берёт образцы с selection_category == 'ok'
и считает:
  1. доли верхних гаплогрупп по популяциям и PCA по этим долям (какие популяции похожи по набору гаплогрупп);
  2. попарный FST между популяциями (по Hudson), на трёх уровнях:
       haplogroup: гаплотипом считается подробная гаплогруппа,
       macro: гаплотипом считается верхняя гаплогруппа (H, U, L3 ...),
       sequence: по нуклеотидным различиям в FASTA.
  3. MDS по матрице FST;
  4. проверку зависимости от размера выборки: FST на подвыборках одинакового размера против FST на всех образцах.
"""
import csv
import sys
from itertools import combinations
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap

from popgen_common import (DEFAULT_MASK, GRID, INK, INK_SECONDARY, SUPERPOP_COLORS, SUPERPOP_MARKERS,
                           SUPERPOP_ORDER, allele_counts, encode_sequences, find_project_dir, group_by,
                           hudson_fst, label_counts, load_fasta_dir, load_samples, ordered_populations,
                           pop_to_superpop, style_axes, superpop_legend)

# НАСТРОЙКИ
PROJECT_DIR = find_project_dir()
SAMPLES_TSV = PROJECT_DIR / "out" / "1000g" / "samples_1000g.tsv"
FASTA_DIR = PROJECT_DIR / "data" / "mtgenome_fasta"
OUT_DIR = PROJECT_DIR / "out" / "1000g" / "structure"

USE_FASTA = True       # считать FST по последовательностям, если FASTA найдены
MASK = DEFAULT_MASK    # участки, не учитываемые при сравнении последовательностей
SUB_K = None           # размер подвыборки для проверки; None = размер самой малой популяции
SUB_REPS = 100         # число подвыборок в проверке зависимости от размера выборки
SEED = 1

BLUES = LinearSegmentedColormap.from_list("blues", ["#cce3fd", "#519ced", "#1757ac", "#0e3d7e"])


def write_table(rows, path):
    fields = []
    for r in rows:
        for k in r:
            if k not in fields:
                fields.append(k)
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(rows)


def pairwise_fst(pops, counts):
    """counts: {популяция: (позиции x аллели)} -> симметричная матрица FST."""
    m = np.zeros((len(pops), len(pops)))
    for i, j in combinations(range(len(pops)), 2):
        m[i, j] = m[j, i] = hudson_fst(counts[pops[i]], counts[pops[j]])
    return m


def label_points(ax, xs, ys, names, superpops):
    """Рисует точки и подписывает их кодами популяций; подпись переносится на другую сторону точки,
    если иначе она налезла бы на другую подпись или точку."""
    from matplotlib.transforms import Bbox
    for x, y, sp in zip(xs, ys, superpops):
        ax.plot(x, y, SUPERPOP_MARKERS[sp], color=SUPERPOP_COLORS[sp], markersize=9,
                markeredgecolor="white", markeredgewidth=1.5)
    ax.margins(0.1)
    fig = ax.figure
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    px = ax.transData.transform(np.column_stack([xs, ys]))
    occupied = [Bbox.from_extents(px_ - 8, py_ - 8, px_ + 8, py_ + 8) for px_, py_ in px]  # сами точки
    options = [((6, 5), "left", "bottom"), ((-6, 5), "right", "bottom"), ((6, -5), "left", "top"),
               ((-6, -5), "right", "top"), ((0, 9), "center", "bottom"), ((0, -9), "center", "top")]
    for x, y, n in zip(xs, ys, names):
        chosen = None
        for off, ha, va in options:
            t = ax.annotate(n, (x, y), xytext=off, textcoords="offset points", ha=ha, va=va,
                            fontsize=8, color=INK_SECONDARY)
            box = t.get_window_extent(renderer)
            own = Bbox.from_extents(*(ax.transData.transform((x, y)) - 8), *(ax.transData.transform((x, y)) + 8))
            if not any(box.overlaps(o) for o in occupied if o.bounds != own.bounds):
                chosen = box
                break
            t.remove()
        if chosen is None:  # свободного места нет: оставляем первый вариант
            t = ax.annotate(n, (x, y), xytext=options[0][0], textcoords="offset points",
                            ha=options[0][1], va=options[0][2], fontsize=8, color=INK_SECONDARY)
            chosen = t.get_window_extent(renderer)
        occupied.append(chosen)


def main():
    rng = np.random.default_rng(SEED)
    rows = load_samples(SAMPLES_TSV)
    sp_of = pop_to_superpop(rows)
    pops = ordered_populations(rows)
    sps = [sp_of[p] for p in pops]
    by_pop = group_by(rows, "population")
    n_of = {p: len(by_pop[p]) for p in pops}
    print(f"Образцов в анализе: {len(rows)}; популяций: {len(pops)}; размер от {min(n_of.values())} до {max(n_of.values())}")
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    # 1. доли верхних гаплогрупп и PCA
    macros = sorted({r["macro_haplogroup"] for r in rows})
    freq = np.array([[sum(1 for r in by_pop[p] if r["macro_haplogroup"] == m) / n_of[p] for m in macros]
                     for p in pops])
    wide = [{"population": p, "superpopulation": sp_of[p], "n": n_of[p],
             **{m: round(freq[i, j], 4) for j, m in enumerate(macros)}} for i, p in enumerate(pops)]
    write_table(wide, OUT_DIR / "macro_haplogroup_fractions_by_population.tsv")
    detailed = [{"population": p, "superpopulation": sp_of[p], "haplogroup": h, "n": c, "population_n": n_of[p],
                 "fraction": round(c / n_of[p], 4)}
                for p in pops for h, c in sorted(
                    {h: sum(1 for r in by_pop[p] if r["haplogroup"] == h)
                     for h in {r["haplogroup"] for r in by_pop[p]}}.items(), key=lambda x: (-x[1], x[0]))]
    write_table(detailed, OUT_DIR / "haplogroup_counts_by_population.tsv")

    x = np.sqrt(freq)                      # преобразование Хеллингера: редкие гаплогруппы не теряются
    x = x - x.mean(axis=0)
    u, s, vt = np.linalg.svd(x, full_matrices=False)
    scores, expl = u * s, s ** 2 / (s ** 2).sum()
    write_table([{"population": p, "superpopulation": sp_of[p], "PC1": scores[i, 0], "PC2": scores[i, 1],
                  "PC3": scores[i, 2] if scores.shape[1] > 2 else np.nan} for i, p in enumerate(pops)],
                OUT_DIR / "pca_macro_haplogroups.tsv")
    top = []
    for k in range(2):
        order = np.argsort(-np.abs(vt[k]))[:3]
        top.append(", ".join(f"{macros[j]}" for j in order))
    fig, ax = plt.subplots(figsize=(7.5, 6))
    label_points(ax, scores[:, 0], scores[:, 1], pops, sps)
    ax.set_xlabel(f"PC1, {expl[0] * 100:.0f}% дисперсии (сильнее всего: {top[0]})")
    ax.set_ylabel(f"PC2, {expl[1] * 100:.0f}% дисперсии (сильнее всего: {top[1]})")
    ax.set_title("Популяции по долям верхних гаплогрупп мтДНК", loc="left", fontsize=11)
    style_axes(ax)
    superpop_legend(ax, loc="best")
    fig.tight_layout()
    fig.savefig(OUT_DIR / "pca_macro_haplogroups.png", dpi=200, facecolor="white")
    plt.close(fig)
    print(f"PCA: PC1 {expl[0] * 100:.0f}%, PC2 {expl[1] * 100:.0f}% (вклад гаплогрупп: {top[0]} | {top[1]})")

    # 2. FST
    levels = {}  # имя уровня -> (функция counts(pop), функция подвыборки counts(pop, k))
    for name, key in (("haplogroup", "haplogroup"), ("macro", "macro_haplogroup")):
        vocab = sorted({r[key] for r in rows})
        lab = {p: [r[key] for r in by_pop[p]] for p in pops}
        levels[name] = (
            lambda p, lab=lab, vocab=vocab: label_counts(lab[p], vocab),
            lambda p, k, rng, lab=lab, vocab=vocab: label_counts(
                [lab[p][i] for i in rng.choice(len(lab[p]), size=k, replace=False)], vocab),
            {p: len(lab[p]) for p in pops})

    if USE_FASTA and FASTA_DIR.is_dir():
        seqs, n_files = load_fasta_dir(FASTA_DIR, [r["sample_id"] for r in rows])
        ids = [r["sample_id"] for r in rows if r["sample_id"] in seqs]
        print(f"FASTA: файлов {n_files}, подошло к образцам из анализа {len(ids)} из {len(rows)}")
        if ids:
            keep, arr, dropped, length = encode_sequences(seqs, ids, MASK)
            if dropped:
                print(f"ВНИМАНИЕ: {len(dropped)} последовательностей другой длины исключены: нужно выравнивание")
            idx_of = {s: i for i, s in enumerate(keep)}
            sid = {p: [r["sample_id"] for r in by_pop[p] if r["sample_id"] in idx_of] for p in pops}
            levels["sequence"] = (
                lambda p, sid=sid: allele_counts(arr[[idx_of[s] for s in sid[p]]]),
                lambda p, k, rng, sid=sid: allele_counts(
                    arr[[idx_of[sid[p][i]] for i in rng.choice(len(sid[p]), size=k, replace=False)]]),
                {p: len(sid[p]) for p in pops})
    else:
        print("FASTA не найдены или отключены: FST только по гаплогруппам")

    results, long_rows = {}, []
    for name, (full, _, sizes) in levels.items():
        counts = {p: full(p) for p in pops}
        m = pairwise_fst(pops, counts)
        results[name] = m
        for i, j in combinations(range(len(pops)), 2):
            long_rows.append({"level": name, "population_1": pops[i], "population_2": pops[j],
                              "superpopulation_1": sps[i], "superpopulation_2": sps[j],
                              "n_1": sizes[pops[i]], "n_2": sizes[pops[j]], "fst": m[i, j]})
        write_table([{"population": p, **{q: m[i, j] for j, q in enumerate(pops)}} for i, p in enumerate(pops)],
                    OUT_DIR / f"fst_matrix_{name}.tsv")
        within = [m[i, j] for i, j in combinations(range(len(pops)), 2) if sps[i] == sps[j]]
        between = [m[i, j] for i, j in combinations(range(len(pops)), 2) if sps[i] != sps[j]]
        print(f"FST [{name}]: внутри суперпопуляций в среднем {np.nanmean(within):.4f}, "
              f"между суперпопуляциями {np.nanmean(between):.4f}")
    write_table(long_rows, OUT_DIR / "fst_pairwise.tsv")

    primary = "sequence" if "sequence" in results else "haplogroup"
    for name, m in results.items():
        fig, ax = plt.subplots(figsize=(8.5, 7.5))
        shown = np.clip(m, 0, None)
        np.fill_diagonal(shown, np.nan)
        im = ax.imshow(shown, cmap=BLUES, vmin=0)
        ax.set_xticks(range(len(pops)))
        ax.set_xticklabels(pops, rotation=90, fontsize=8)
        ax.set_yticks(range(len(pops)))
        ax.set_yticklabels(pops, fontsize=8)
        bounds = [i for i in range(1, len(pops)) if sps[i] != sps[i - 1]]
        for b in bounds:
            ax.axhline(b - 0.5, color="white", linewidth=2)
            ax.axvline(b - 0.5, color="white", linewidth=2)
        ax.tick_params(colors=INK_SECONDARY, length=0)
        for side in ax.spines.values():
            side.set_visible(False)
        ax.set_title(f"Попарный FST между популяциями (уровень: {name}); белые линии разделяют суперпопуляции",
                     loc="left", fontsize=10, color=INK)
        cb = fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02)
        cb.ax.tick_params(colors=INK_SECONDARY, labelsize=8)
        cb.outline.set_visible(False)
        fig.tight_layout()
        fig.savefig(OUT_DIR / f"fst_heatmap_{name}.png", dpi=200, facecolor="white")
        plt.close(fig)

    #  3. MDS по FST (линеаризованный FST: FST/(1-FST))
    m = results[primary]
    d = np.clip(m, 0, 0.99)
    d = d / (1 - d)
    np.fill_diagonal(d, 0)
    j = np.eye(len(pops)) - 1 / len(pops)
    b = -0.5 * j @ (d ** 2) @ j
    w, v = np.linalg.eigh(b)
    order = np.argsort(-w)[:2]
    coords = v[:, order] * np.sqrt(np.clip(w[order], 0, None))
    share = np.clip(w[order], 0, None) / np.clip(w, 0, None).sum()
    write_table([{"population": p, "superpopulation": sp_of[p], "MDS1": coords[i, 0], "MDS2": coords[i, 1]}
                 for i, p in enumerate(pops)], OUT_DIR / f"mds_fst_{primary}.tsv")
    fig, ax = plt.subplots(figsize=(7.5, 6))
    label_points(ax, coords[:, 0], coords[:, 1], pops, sps)
    ax.set_xlabel(f"MDS1 ({share[0] * 100:.0f}%)")
    ax.set_ylabel(f"MDS2 ({share[1] * 100:.0f}%)")
    ax.set_title(f"Популяции по попарному FST (уровень: {primary})", loc="left", fontsize=11)
    style_axes(ax)
    superpop_legend(ax, loc="best")
    fig.tight_layout()
    fig.savefig(OUT_DIR / f"mds_fst_{primary}.png", dpi=200, facecolor="white")
    plt.close(fig)

    #  4. зависимость от размера выборки
    check_rows = []
    for name, (_, sub, sizes) in levels.items():
        k = SUB_K or min(sizes.values())
        print(f"Проверка размера выборки [{name}]: {SUB_REPS} подвыборок по {k} образцов из каждой популяции...")
        acc = np.zeros((SUB_REPS, len(pops), len(pops)))
        for r in range(SUB_REPS):
            counts = {p: sub(p, k, rng) for p in pops}
            acc[r] = pairwise_fst(pops, counts)
        mean, sd = acc.mean(axis=0), acc.std(axis=0)
        for i, jj in combinations(range(len(pops)), 2):
            check_rows.append({"level": name, "population_1": pops[i], "population_2": pops[jj], "k": k,
                               "min_n": min(sizes[pops[i]], sizes[pops[jj]]),
                               "fst_all_samples": results[name][i, jj], "fst_subsample_mean": mean[i, jj],
                               "fst_subsample_sd": sd[i, jj]})
        full_v = np.array([results[name][i, jj] for i, jj in combinations(range(len(pops)), 2)])
        sub_v = np.array([mean[i, jj] for i, jj in combinations(range(len(pops)), 2)])
        sd_v = np.array([sd[i, jj] for i, jj in combinations(range(len(pops)), 2)])
        print(f"   корреляция FST(все образцы) и FST(подвыборки): {np.corrcoef(full_v, sub_v)[0, 1]:.3f}; "
              f"среднее различие {np.mean(full_v - sub_v):+.4f}; типичный разброс между подвыборками (SD) {np.mean(sd_v):.4f}")
    write_table(check_rows, OUT_DIR / "fst_sample_size_check.tsv")

    names = list(levels)
    fig, axes = plt.subplots(1, len(names), figsize=(4.6 * len(names), 4.6), squeeze=False)
    for ax, name in zip(axes[0], names):
        pts = [r for r in check_rows if r["level"] == name]
        xs = [r["fst_all_samples"] for r in pts]
        ys = [r["fst_subsample_mean"] for r in pts]
        lim = max(max(xs), max(ys)) * 1.05
        ax.plot([min(0, min(xs)), lim], [min(0, min(xs)), lim], color="#c2c2c2", linewidth=1)
        ax.scatter(xs, ys, s=14, color=SUPERPOP_COLORS["AFR"], alpha=0.6, linewidths=0)
        ax.set_xlabel("FST, все образцы")
        ax.set_ylabel(f"FST, подвыборки по {pts[0]['k']}")
        ax.set_title(f"Уровень: {name}", loc="left", fontsize=10)
        style_axes(ax)
    fig.suptitle("Одинаковы ли оценки FST на всех образцах и на подвыборках (серая линия: полное совпадение)",
                 x=0.01, ha="left", fontsize=10, color=INK)
    fig.tight_layout()
    fig.savefig(OUT_DIR / "fst_sample_size_check.png", dpi=200, facecolor="white")
    plt.close(fig)
    print("Результаты в:", OUT_DIR)


if __name__ == "__main__":
    sys.exit(main())