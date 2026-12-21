"""Генетическое разнообразие мтДНК по популяциям 1000 Genomes.

Читает out/1000g/samples_1000g.tsv и берёт образцы с selection_category == 'ok'.
Если есть FASTA считает и по последовательностям

Считает для каждой популяции, суперпопуляции и для всех вместе:
  - haplotype diversity H (Nei) по подробным гаплогруппам и по верхним (H, U, L3 ...);
  - число разных гаплогрупп;
  - рарефакцию: H на подвыборках одинакового размера (выборки разного размера);
  - по FASTA: число разных последовательностей, H по последовательностям, nucleotide diversity pi.
"""
import csv
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from popgen_common import (DEFAULT_MASK, SUPERPOP_COLORS, SUPERPOP_MARKERS, SUPERPOP_ORDER, INK, INK_SECONDARY,
                           allele_counts, encode_sequences, find_project_dir, group_by, haplotype_diversity,
                           load_fasta_dir, load_samples, nucleotide_diversity, ordered_populations,
                           pop_to_superpop, rarefy_haplotype_diversity, segregating_sites, style_axes,
                           superpop_legend)

# НАСТРОЙКИ
PROJECT_DIR = find_project_dir()
SAMPLES_TSV = PROJECT_DIR / "out" / "1000g" / "samples_1000g.tsv"
FASTA_DIR = PROJECT_DIR / "data" / "mtgenome_fasta"
OUT_DIR = PROJECT_DIR / "out" / "1000g" / "diversity"

USE_FASTA = True         # считать ещё и по последовательностям, если FASTA найдены
MASK = DEFAULT_MASK      # участки, которые не учитываются в pi (полицитозиновые тракты и т.п.)
RAREFY_K = None          # до скольких образцов сводить популяции; None = размер самой малой популяции
REPS = 1000              # число случайных подвыборок для рарефакции
CURVE_REPS = 200         # то же для кривых "разнообразие против размера выборки"
SEED = 1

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


def main():
    rng = np.random.default_rng(SEED)
    rows = load_samples(SAMPLES_TSV)
    print(f"Образцов в анализе (selection_category == ok): {len(rows)}")
    sp_of = pop_to_superpop(rows)
    pops = ordered_populations(rows)
    by_pop, by_sp = group_by(rows, "population"), group_by(rows, "superpopulation")
    print(f"Популяций: {len(by_pop)}, размер от {min(map(len, by_pop.values()))} "
          f"до {max(map(len, by_pop.values()))}")

    # последовательности
    arr, idx_of, seq_hap = None, {}, {}
    if USE_FASTA and FASTA_DIR.is_dir():
        seqs, n_files = load_fasta_dir(FASTA_DIR, [r["sample_id"] for r in rows])
        ids = [r["sample_id"] for r in rows if r["sample_id"] in seqs]
        print(f"FASTA: файлов {n_files}, подошло к образцам из анализа {len(ids)} из {len(rows)}")
        if ids:
            keep, arr, dropped, length = encode_sequences(seqs, ids, MASK)
            idx_of = {s: i for i, s in enumerate(keep)}
            uniq = {}
            for s in keep:
                seq_hap[s] = uniq.setdefault(arr[idx_of[s]].tobytes(), len(uniq))
            print(f"Длина последовательности {length}; использовано {len(keep)}")
            if dropped:
                print(f"ВНИМАНИЕ: {len(dropped)} последовательностей другой длины исключены "
                      f"(например {dropped[:5]}): для них нужно выравнивание")
            masked_len = sum(b - a + 1 for a, b in (MASK or []))
            with_n = int(((arr == 4).sum(axis=1) > masked_len).sum())
            print(f"Последовательностей с N или другими символами вне маски: {with_n}")
    else:
        print("FASTA не найдены или отключены: считаю только по гаплогруппам")

    def n_seq(grows):
        return sum(1 for r in grows if r["sample_id"] in seq_hap)

    k_hg = {"population": RAREFY_K or min(map(len, by_pop.values())),
            "superpopulation": min(map(len, by_sp.values()))}
    k_sq = {}
    if arr is not None:
        k_sq = {"population": RAREFY_K or min(n_seq(g) for g in by_pop.values()),
                "superpopulation": min(n_seq(g) for g in by_sp.values())}
    print(f"Рарефакция: популяции до {k_hg['population']} образцов, суперпопуляции до {k_hg['superpopulation']}")

    def summarize(gtype, name, grows):
        det = [r["haplogroup"] for r in grows]
        mac = [r["macro_haplogroup"] for r in grows]
        out = {"group_type": gtype, "group": name,
               "superpopulation": sp_of.get(name, name if gtype == "superpopulation" else ""),
               "n": len(grows), "n_haplogroups": len(set(det)), "H_haplogroup": haplotype_diversity(det),
               "n_macro_haplogroups": len(set(mac)), "H_macro": haplotype_diversity(mac)}
        if gtype != "all":
            rar = rarefy_haplotype_diversity(det, k_hg[gtype], REPS, rng)
            out.update(rarefied_k=k_hg[gtype], H_haplogroup_rarefied=rar["H_mean"], H_rarefied_lo=rar["H_lo"],
                       H_rarefied_hi=rar["H_hi"], n_haplogroups_rarefied=rar["richness_mean"])
        if arr is not None:
            sids = [r["sample_id"] for r in grows if r["sample_id"] in seq_hap]
            labels = [seq_hap[s] for s in sids]
            counts = allele_counts(arr[[idx_of[s] for s in sids]]) if sids else None
            out.update(n_seq=len(sids), n_seq_haplotypes=len(set(labels)),
                       H_seq=haplotype_diversity(labels),
                       pi=nucleotide_diversity(counts) if sids else np.nan,
                       segregating_sites=segregating_sites(counts) if sids else np.nan)
            if gtype != "all":
                rar = rarefy_haplotype_diversity(labels, k_sq[gtype], REPS, rng)
                out.update(rarefied_k_seq=k_sq[gtype], H_seq_rarefied=rar["H_mean"],
                           H_seq_rarefied_lo=rar["H_lo"], H_seq_rarefied_hi=rar["H_hi"])
        return out

    table = [summarize("population", p, by_pop[p]) for p in pops]
    table += [summarize("superpopulation", s, by_sp[s]) for s in SUPERPOP_ORDER if s in by_sp]
    table.append(summarize("all", "ALL", rows))
    write_table(table, OUT_DIR / "diversity_table.tsv")

    # кривые - как H зависит от размера выборки
    kmax = min(map(len, by_pop.values()))
    ks = list(range(10, kmax + 1, 10)) + ([kmax] if kmax % 10 else [])
    curves = []
    for p in pops:
        det = [r["haplogroup"] for r in by_pop[p]]
        for k in ks:
            curves.append({"population": p, "superpopulation": sp_of[p], "k": k,
                           "H_haplogroup_mean": rarefy_haplotype_diversity(det, k, CURVE_REPS, rng)["H_mean"]})
    write_table(curves, OUT_DIR / "diversity_vs_sample_size.tsv")

    # рисунок 1: H после рарефакции
    panels = [("H_haplogroup_rarefied", "H_rarefied_lo", "H_rarefied_hi", k_hg["population"],
               "Haplotype diversity по гаплогруппам")]
    if arr is not None:
        panels.append(("H_seq_rarefied", "H_seq_rarefied_lo", "H_seq_rarefied_hi", k_sq["population"],
                       "Haplotype diversity по последовательностям"))
    fig, axes = plt.subplots(1, len(panels), figsize=(5.6 * len(panels) + 1, 8), squeeze=False)
    pop_rows = [r for r in table if r["group_type"] == "population"]
    for ax, (col, lo, hi, k, title) in zip(axes[0], panels):
        data = sorted((r for r in pop_rows if not np.isnan(r[col])), key=lambda r: r[col])
        for y, r in enumerate(data):
            sp = r["superpopulation"]
            ax.plot([r[lo], r[hi]], [y, y], color=SUPERPOP_COLORS[sp], linewidth=2, solid_capstyle="round")
            ax.plot(r[col], y, SUPERPOP_MARKERS[sp], color=SUPERPOP_COLORS[sp], markersize=8,
                    markeredgecolor="white", markeredgewidth=1.5)
        ax.set_yticks(range(len(data)))
        ax.set_yticklabels([r["group"] for r in data])
        ax.set_xlabel(f"H после сведения всех популяций к {k} образцам (интервал 95%)")
        ax.set_title(title, loc="left", fontsize=11)
        lows = [r[lo] for r in data]
        ax.set_xlim(max(0, min(lows) - 0.03), 1.004)  # чуть больше 1, чтобы маркер у 1.0 не обрезался
        style_axes(ax)
        ax.grid(axis="y", visible=False)
    superpop_legend(axes[0][0], loc="lower right")
    fig.tight_layout()
    fig.savefig(OUT_DIR / "diversity_rarefied.png", dpi=200, facecolor="white")
    plt.close(fig)

    # рисунок 2: кривые разнообразия против размера выборки
    fig, ax = plt.subplots(figsize=(7, 5))
    for p in pops:
        pts = [(c["k"], c["H_haplogroup_mean"]) for c in curves if c["population"] == p]
        ax.plot(*zip(*pts), color=SUPERPOP_COLORS[sp_of[p]], linewidth=1.3, alpha=0.9)
    ax.set_xlabel("Размер подвыборки, образцов")
    ax.set_ylabel("Haplotype diversity (гаплогруппы)")
    ax.set_title("Как разнообразие зависит от размера выборки (каждая линия: популяция)", loc="left", fontsize=11)
    style_axes(ax)
    superpop_legend(ax, markers=False, loc="lower right")
    fig.tight_layout()
    fig.savefig(OUT_DIR / "diversity_vs_sample_size.png", dpi=200, facecolor="white")
    plt.close(fig)

    print("Результаты в:", OUT_DIR)
    show = [r for r in table if r["group_type"] != "population"]
    for r in show:
        extra = f", pi = {r['pi']:.5f}" if "pi" in r and not np.isnan(r["pi"]) else ""
        print(f"  {r['group']}: n = {r['n']}, H(гаплогруппы) = {r['H_haplogroup']:.3f}{extra}")


if __name__ == "__main__":
    sys.exit(main())