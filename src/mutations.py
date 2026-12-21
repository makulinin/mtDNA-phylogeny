"""Нормализация мутаций мтДНК (нумерация rCRS) и перевод mt.jsonl в длинную таблицу.

Единый формат записи (колонка `normalized`):
SNV: A263G
вставка: 315.1C (позиция, после которой вставка, номер вставленного основания, основание)
делеция: 523del или 522-523del
Обратная мутация помечается отдельным флагом is_back
"""
import csv
import json
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

def _find_project_dir():
    here = Path(__file__).resolve().parent
    for d in [here, *here.parents]:
        if (d / "data" / "haplogroups").is_dir():
            return d
    return here.parent  # запасной вариант, если data не нашлась


PROJECT_DIR = _find_project_dir()

MODE = "1000g"  # "1000g" или "genotek"

# 1000 Genomes
HAPLOGROUP_DIR = PROJECT_DIR / "data" / "haplogroups"
VARIANTS_DIR = PROJECT_DIR / "data" / "variants"
OUT_1000G = PROJECT_DIR / "out" / "1000g"
HET_MIN, HET_MAX = 5.0, 95.0  # доля ALT (%), между которыми считаем позицию гетероплазмичной
# Метаданные 1000G (файлы лежат в data/); если какого-то файла нет, метаданные не добавляются
PED_FILE = PROJECT_DIR / "data" / "20130606_g1k_3202_samples_ped_population.txt"
PANEL_FILE = PROJECT_DIR / "data" / "integrated_call_samples_v3.20130502.ALL.txt"
POPS_FILE = PROJECT_DIR / "data" / "20131219.populations.tsv"
COPYNUM_FILE = PROJECT_DIR / "data" / "1000G_WGS_mitochondrial_copy_numbers.txt"
# Критерии качества для категории отбора (selection_category == 'low_quality').
# None = критерий не применяется. По умолчанию ничего не отсеивается
# сначала смотреть распределения в samples_1000g.tsv.
MIN_MITO_COVERAGE = None  # минимальное среднее покрытие мтДНК (avg_mito_coverage)
MIN_MITO_CN = None        # минимальное число копий мтДНК на клетку (mito_cn)
MAX_HET_SITES = None      # максимальное число гетероплазмичных позиций (n_het_sites)

# Генотек
GENOTEK_JSONL = PROJECT_DIR / "data" / "genotek" / "mt.jsonl"
OUT_GENOTEK = PROJECT_DIR / "out" / "genotek" / "mutations_long.tsv"

SNV_RE = re.compile(r"^(?P<ref>[ACGT])?(?P<pos>\d+)(?P<alt>[ACGTRYKMSWBDHVN])$")
INS_RE = re.compile(r"^(?P<pos>\d+)\.(?P<idx>\d+)(?P<seq>[ACGTN]+)$")
DEL_RE = re.compile(r"^(?P<ref>[ACGT])?(?P<start>\d+)(?:-(?P<end>\d+))?(?:d|del)$", re.I)

def parse_mutation(raw):
    """Разбирает одну запись мутации в словарь. Нераспознанное получает type='unknown'."""
    s = str(raw).strip()
    is_back = s.endswith("!")
    s = s.rstrip("!")
    is_questionable = s.startswith("(") and s.endswith(")")
    s = s.strip("()")

    out = {"raw": raw, "pos": None, "end": None, "type": "unknown", "ref": "", "alt": "",
           "normalized": s, "is_back": is_back, "is_questionable": is_questionable}

    if m := SNV_RE.match(s):
        out.update(type="SNV", pos=int(m["pos"]), end=int(m["pos"]), ref=m["ref"] or "", alt=m["alt"])
        out["normalized"] = f"{out['ref']}{out['pos']}{out['alt']}"
    elif m := INS_RE.match(s):
        out.update(type="ins", pos=int(m["pos"]), end=int(m["pos"]), alt=m["seq"])
        out["normalized"] = f"{m['pos']}.{m['idx']}{m['seq']}"
    elif m := DEL_RE.match(s):
        start = int(m["start"])
        end = int(m["end"]) if m["end"] else start
        out.update(type="del", pos=start, end=end, ref=(m["ref"] or "").upper())
        out["normalized"] = f"{start}del" if start == end else f"{start}-{end}del"
    return out


def collapse_deletions(muts):
    """Склеивает подряд идущие делеции (523del, 524del -> 523-524del). Остальное не трогает."""
    dels = sorted((m for m in muts if m["type"] == "del"), key=lambda m: m["pos"])
    others = [m for m in muts if m["type"] != "del"]
    merged = []
    for d in dels:
        prev = merged[-1] if merged else None
        if (prev and d["pos"] == prev["end"] + 1 and d["is_back"] == prev["is_back"]
                and d.get("branch") == prev.get("branch")):
            prev["end"] = d["end"]
            prev["normalized"] = f"{prev['pos']}-{prev['end']}del"
        else:
            merged.append(dict(d))
    # порядок в исходном списке важен (путь по ветвям), возвращаем его
    return sorted(others + merged, key=lambda m: m.get("order", 0))


def load_jsonl(path):
    with open(path, "r", encoding="utf-8") as f:
        return [json.loads(line) for line in f if line.strip()]


def mutations_to_rows(records, mut_field="list_of_mut_all", snp_key="SNP"):
    """Один образец -> много строк (длинная таблица). Дополнительные поля мутации идут как m_<имя>."""
    for rec in records:
        parsed = []
        for i, item in enumerate(rec.get(mut_field, [])):
            m = parse_mutation(item[snp_key])
            m["order"] = i                       # позиция в пути от корня к гаплогруппе
            m["branch"] = item.get("Haplogroup")  # ветвь (ребро), на которой возникла мутация
            m["extra"] = {k: v for k, v in item.items() if k not in (snp_key, "Haplogroup")}
            parsed.append(m)
        seen = set()
        for m in collapse_deletions(parsed):
            row = {
                "sample_id": rec.get("sample_id"),
                "haplogroup": rec.get("hap_short"),
                "hap_long": rec.get("hap_long"),
                "hap_apex": rec.get("hap_apex"),
                "classifier": "HaploGrep" if rec.get("version") is not None else "Deep",
                "order": m["order"],
                "branch": m["branch"],
                "raw": m["raw"],
                "normalized": m["normalized"],
                "type": m["type"],
                "pos": m["pos"],
                "ref": m["ref"],
                "alt": m["alt"],
                "is_back": m["is_back"],
                "is_questionable": m["is_questionable"],
                "is_duplicate": m["normalized"] in seen,
                "source": "expected",  # мутации пути гаплогруппы (не наблюдаемые у образца)
            }
            seen.add(m["normalized"])
            for k, v in (m.get("extra") or {}).items():
                row[f"m_{k}"] = v
            yield row


def write_tsv(rows, path):
    rows = list(rows)
    fields = []
    for r in rows:  # объединяем колонки, т.к. m_* могут различаться
        for k in r:
            if k not in fields:
                fields.append(k)
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    return len(rows)

# 1000 Genomes: приведение к тому же формату (нотация rCRS: ref + pos + alt)

def _mut(type_, pos, end, ref, alt, normalized):
    return {"raw": normalized, "pos": pos, "end": end, "type": type_, "ref": ref, "alt": alt,
            "normalized": normalized, "is_back": False, "is_questionable": False}


def parse_allele_change(ref, pos, alt):
    """(ref, pos, alt) -> список мутаций в общем формате.
    Понимает SNV, '-' вместо отсутствующего аллеля и VCF-стиль инделов (C -> CC, CA -> C)."""
    ref = (ref or "").strip().upper()
    alt = (alt or "").strip().upper()
    pos = int(pos)
    if ref in ("", "-") and alt not in ("", "-"):  # вставка: 315.1C, 315.2C...
        return [_mut("ins", pos, pos, "", b, f"{pos}.{i}{b}") for i, b in enumerate(alt, 1)]
    if alt in ("", "-") and ref not in ("", "-"):  # делеция
        end = pos + len(ref) - 1
        return [_mut("del", pos, end, ref, "", f"{pos}del" if end == pos else f"{pos}-{end}del")]
    if len(ref) == 1 and len(alt) == 1:
        return [parse_mutation(f"{ref}{pos}{alt}")]
    if len(alt) > len(ref) and alt.startswith(ref):  # VCF-вставка
        after = pos + len(ref) - 1
        return [_mut("ins", after, after, "", b, f"{after}.{i}{b}")
                for i, b in enumerate(alt[len(ref):], 1)]
    if len(ref) > len(alt) and ref.startswith(alt):  # VCF-делеция
        start, end = pos + len(alt), pos + len(ref) - 1
        return [_mut("del", start, end, ref[len(alt):], "",
                     f"{start}del" if start == end else f"{start}-{end}del")]
    return [_mut("unknown", pos, pos, ref, alt, f"{ref}{pos}{alt}")]


def _read_tsv(path, required):
    with open(path, "r", encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        if reader.fieldnames is None:  # пустой файл (0 байт): строк нет, это не ошибка
            return
        missing = [c for c in required if c not in reader.fieldnames]
        if missing:
            raise ValueError(f"{Path(path).name}: нет колонок {missing}; есть {reader.fieldnames}")
        yield from reader


def _num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def _sample_id_from_name(path):
    return Path(path).name.split(".")[0]


def _row_1000g(sample_id, m, source, **extra):
    row = {"sample_id": sample_id, "haplogroup": None, "hap_long": None, "hap_apex": None,
           "classifier": "1000G", "order": None, "branch": None,
           "raw": m["raw"], "normalized": m["normalized"], "type": m["type"],
           "pos": m["pos"], "ref": m["ref"], "alt": m["alt"],
           "is_back": False, "is_questionable": False, "is_duplicate": False, "source": source}
    row.update(extra)
    return row


def read_haplogroup_1000g(path):
    """Таблица гаплогруппы (query, tpos, tnt, qnt, haplogroup, ...) -> ожидаемые мутации."""
    sid = _sample_id_from_name(path)
    for r in _read_tsv(path, ["tpos", "tnt", "qnt", "haplogroup"]):
        for m in parse_allele_change(r["tnt"], r["tpos"], r["qnt"]):
            yield _row_1000g(sid, m, "expected",
                             haplogroup=r["haplogroup"], hap_long=r.get("verbose_haplogroup"),
                             hap_perc=_num(r.get("hap_perc")), gb_perc=_num(r.get("gb_perc")),
                             is_polymorphism=r.get("is_polymorphism"))


def read_variants_1000g(path, het_min=5.0, het_max=95.0):
    """*.pysamstats.variants.txt -> наблюдаемые мутации с долей аллеля и глубиной.
    is_heteroplasmic: доля ALT между het_min и het_max (проценты, пороги можно менять)."""
    from statistics import median
    sid = _sample_id_from_name(path)

    def is_het(pct):
        return pct is not None and het_min <= pct <= het_max

    dels = []  # pysamstats пишет делецию как ALT='DELETIONS' отдельно для каждой позиции
    for r in _read_tsv(path, ["POS", "REF", "ALT", "PERCENTALT", "DEPTH"]):
        pct, depth, pos = _num(r["PERCENTALT"]), _num(r["DEPTH"]), int(r["POS"])
        alt = r["ALT"].strip().upper()
        if alt == "DELETIONS":
            dels.append((pos, r["REF"].strip().upper(), pct, depth))
        elif alt == "INSERTIONS":  # последовательность вставки в файле не указана
            m = _mut("ins_unresolved", pos, pos, r["REF"].strip().upper(), "", f"{pos}insertion")
            yield _row_1000g(sid, m, "observed", percent_alt=pct, depth=depth, is_heteroplasmic=is_het(pct))
        else:
            for m in parse_allele_change(r["REF"], pos, r["ALT"]):
                yield _row_1000g(sid, m, "observed", percent_alt=pct, depth=depth,
                                 is_heteroplasmic=is_het(pct))

    # склеиваем подряд идущие позиции в одну делецию (например 8272-8280del)
    groups = []
    for d in sorted(dels):
        if groups and d[0] == groups[-1][-1][0] + 1:
            groups[-1].append(d)
        else:
            groups.append([d])
    for g in groups:
        start, end = g[0][0], g[-1][0]
        pcts = [x[2] for x in g if x[2] is not None]
        deps = [x[3] for x in g if x[3] is not None]
        pct = median(pcts) if pcts else None
        m = _mut("del", start, end, "".join(x[1] for x in g), "",
                 f"{start}del" if start == end else f"{start}-{end}del")
        yield _row_1000g(sid, m, "observed", percent_alt=pct, depth=median(deps) if deps else None,
                         is_heteroplasmic=is_het(pct), n_positions=len(g))


def read_heteroplasmy_1000g(path):
    """*.pysamstats.heteroplasmy.txt -> по строке на позицию (мажорный и минорный аллели).
    Если минорный аллель не буква (например 'insertions'), индел не разрешён: minor_kind='indel_unresolved'."""
    sid = _sample_id_from_name(path)
    req = ["POS", "REF", "MAJORALLELE", "MAJORALLELEPERCENT", "MINORALLELE", "MINORALLELEPERCENT"]
    for r in _read_tsv(path, req):
        minor = r["MINORALLELE"].strip()
        yield {"sample_id": sid, "pos": int(r["POS"]), "ref": r["REF"],
               "major": r["MAJORALLELE"], "major_pct": _num(r["MAJORALLELEPERCENT"]),
               "minor": minor, "minor_pct": _num(r["MINORALLELEPERCENT"]),
               "minor_kind": "base" if minor.upper() in set("ACGT") else "indel_unresolved"}


def macro_haplogroup(h):
    """Грубая верхняя гаплогруппа: L0-L6 вместе с цифрой, остальные по ведущим буквам (H16a -> H, HV0 -> HV)."""
    if not h:
        return None
    m = re.match(r"^(L\d|[A-Z]+)", h)
    return m.group(1) if m else h


def read_metadata_1000g(ped, panel=None, pops=None):
    """Читает метаданные 1000G. ped: семьи, пол, популяции (3202 образца);
    panel: список фазы 3 (2504 образца); pops: описания популяций."""
    members, panel_ids, pop_desc = {}, set(), {}
    with open(ped, "r", encoding="utf-8-sig") as f:
        for line in f:
            p = line.split()
            if len(p) < 7 or p[0] == "FamilyID":
                continue
            fam, sid, fa, mo, sex, pop, sup = p[:7]
            members[sid] = {"family_id": fam, "father_id": "" if fa == "0" else fa,
                            "mother_id": "" if mo == "0" else mo,
                            "sex": {"1": "male", "2": "female"}.get(sex, sex),
                            "population": pop, "superpopulation": sup}
    if panel:
        with open(panel, "r", encoding="utf-8-sig") as f:
            for line in f:
                p = line.split()
                if len(p) < 4 or p[0] == "sample":
                    continue
                sid, pop, sup, gender = p[:4]
                panel_ids.add(sid)
                members.setdefault(sid, {"family_id": "", "father_id": "", "mother_id": "", "sex": gender,
                                         "population": pop, "superpopulation": sup})
    pop_blood = {}
    if pops:
        with open(pops, "r", encoding="utf-8-sig", newline="") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                code = (r.get("Population Code") or "").strip()
                if code:
                    pop_desc[code] = (r.get("Population Description") or "").strip()
                    pop_blood[code] = (r.get("DNA from Blood") or "").strip()  # yes/no: из крови или из клеточной линии
    return {"members": members, "panel_ids": panel_ids, "pop_desc": pop_desc, "pop_blood": pop_blood}


def read_copy_numbers(path):
    """1000G_WGS_mitochondrial_copy_numbers.txt (sample, avg_chr1_coverage, avg_mito_coverage, mito_cn) -> {id: {...}}."""
    out = {}
    with open(path, "r", encoding="utf-8-sig") as f:
        header = f.readline().split()
        for line in f:
            p = line.split()
            if len(p) < len(header) or not p:
                continue
            rec = dict(zip(header, p))
            out[rec["sample"]] = {"avg_chr1_coverage": _num(rec.get("avg_chr1_coverage")),
                                  "avg_mito_coverage": _num(rec.get("avg_mito_coverage")),
                                  "mito_cn": _num(rec.get("mito_cn"))}
    return out


def add_copy_numbers(summary, copynum):
    """Добавляет к сводке покрытие и число копий мтДНК (пусто, если образца нет в файле)."""
    for r in summary:
        c = copynum.get(r["sample_id"])
        r["has_copy_number"] = c is not None
        for k in ("avg_chr1_coverage", "avg_mito_coverage", "mito_cn"):
            r[k] = c[k] if c else None
    return summary


def _qc_fail_reasons(r, qc):
    """Список причин, по которым образец не проходит критерии качества (пустой, если проходит)."""
    qc = qc or {}
    reasons = []
    for field, key, label in (("avg_mito_coverage", "min_mito_coverage", "avg_mito_coverage<{}"),
                              ("mito_cn", "min_mito_cn", "mito_cn<{}")):
        lim, val = qc.get(key), r.get(field)
        if lim is not None and val is not None and val < lim:
            reasons.append(label.format(lim))
    lim = qc.get("max_het_sites")
    if lim is not None and r.get("n_het_sites") is not None and r["n_het_sites"] > lim:
        reasons.append(f"n_het_sites>{lim}")
    return reasons


def _maternal_top(sid, members):
    """Предок по материнской линии (мтДНК наследуется от матери). Если мать не секвенирована,
    линией считается её ID: так дети одной матери попадают в одну линию."""
    seen = set()
    while sid not in seen:
        seen.add(sid)
        mother = members.get(sid, {}).get("mother_id")
        if not mother:
            return sid
        sid = mother
    return sid  # защита от циклов


def add_metadata(summary, meta, qc=None):
    """Добавляет к сводке популяцию, пол, семью, материнскую линию и категорию отбора.
    Категории отбора (первая подходящая сверху):
      not_in_phase3_2504 - образца нет в списке фазы 3 (если список задан)
      no_metadata        - образца нет в файле с популяциями
      no_haplogroup      - нет файла гаплогруппы или он пустой
      low_quality        - не проходит пороги качества qc (причины в колонке qc_fail_reasons)
      maternal_relative  - есть родственник по матери, оставлен другой образец (с наибольшим покрытием мтДНК,
                           а если покрытие неизвестно, первый по ID)
      ok                 - образец попадает в анализ
    """
    members, panel_ids = meta["members"], meta["panel_ids"]
    lineage = {s: _maternal_top(s, members) for s in members}
    size = Counter(lineage.values())
    reasons_of = {r["sample_id"]: _qc_fail_reasons(r, qc) for r in summary}

    def eligible(r):
        sid = r["sample_id"]
        return (sid in members and (not panel_ids or sid in panel_ids) and bool(r["haplogroup"])
                and not reasons_of[sid])

    rep, best = {}, {}  # представитель линии: образец с наибольшим покрытием мтДНК среди подходящих
    for r in sorted(summary, key=lambda r: r["sample_id"]):
        if eligible(r):
            sid = r["sample_id"]
            cov = r.get("avg_mito_coverage")
            score = cov if cov is not None else -1.0
            if lineage[sid] not in rep or score > best[lineage[sid]]:
                rep[lineage[sid]], best[lineage[sid]] = sid, score
    out = []
    for r in summary:
        sid, m = r["sample_id"], members.get(r["sample_id"], {})
        if panel_ids and sid not in panel_ids:
            cat = "not_in_phase3_2504"
        elif sid not in members:
            cat = "no_metadata"
        elif not r["haplogroup"]:
            cat = "no_haplogroup"
        elif reasons_of[sid]:
            cat = "low_quality"
        elif rep.get(lineage[sid]) != sid:
            cat = "maternal_relative"
        else:
            cat = "ok"
        new = {"sample_id": sid, "haplogroup": r["haplogroup"],
               "macro_haplogroup": macro_haplogroup(r["haplogroup"]),
               "population": m.get("population"), "pop_description": meta["pop_desc"].get(m.get("population")),
               "superpopulation": m.get("superpopulation"), "sex": m.get("sex"),
               "family_id": m.get("family_id"), "mother_id": m.get("mother_id"),
               "maternal_lineage": lineage.get(sid), "n_in_maternal_lineage": size.get(lineage.get(sid)),
               "dna_from_blood": meta.get("pop_blood", {}).get(m.get("population")),
               "in_phase3_2504": sid in panel_ids, "qc_fail_reasons": ";".join(reasons_of[sid]),
               "selection_category": cat}
        for k, v in r.items():
            new.setdefault(k, v)
        out.append(new)
    return out


def haplogroup_counts(rows):
    """Число образцов по популяциям и верхним гаплогруппам (только selection_category == 'ok')."""
    ok = [r for r in rows if r["selection_category"] == "ok"]
    pop_n = Counter(r["population"] for r in ok)
    cnt = Counter((r["superpopulation"], r["population"], r["macro_haplogroup"]) for r in ok)
    return [{"superpopulation": s, "population": p, "macro_haplogroup": h, "n": n,
             "population_n": pop_n[p], "fraction": round(n / pop_n[p], 4)}
            for (s, p, h), n in sorted(cnt.items(), key=lambda x: (x[0][0] or "", x[0][1] or "", -x[1], x[0][2] or ""))]


def build_1000g(hap_dir, variants_dir, out_dir, het_min=5.0, het_max=95.0, meta_files=None,
                copynum_file=None, qc=None):
    """Собирает таблицы: mutations_long_1000g.tsv, heteroplasmy_1000g.tsv, samples_1000g.tsv
    (и haplogroup_counts_1000g.tsv, если заданы метаданные: meta_files = {'ped':..., 'panel':..., 'pops':...}).
    copynum_file: файл с покрытием и числом копий мтДНК; qc: пороги качества
    {'min_mito_coverage':..., 'min_mito_cn':..., 'max_het_sites':...} (None = не применять)."""
    from statistics import median
    hap_dir, variants_dir, out_dir = Path(hap_dir), Path(variants_dir), Path(out_dir)

    def progress(label, i, n):
        if i % 1000 == 0 or i == n:
            percent = i / n * 100 if n else 100
            print(f"  {label}: {i}/{n} ({percent:.1f}%)", flush=True)

    mut_rows, hap_of, hap_ids, empty_hap_ids = [], {}, set(), set()
    hap_files = sorted(hap_dir.glob("*.haplogroup.txt"))
    print(f"Файлов гаплогрупп: {len(hap_files)}", flush=True)
    for i, p in enumerate(hap_files, 1):
        progress("гаплогруппы", i, len(hap_files))
        sid = _sample_id_from_name(p)
        hap_ids.add(sid)
        rows = list(read_haplogroup_1000g(p))
        if rows:
            hap_of[sid] = Counter(r["haplogroup"] for r in rows).most_common(1)[0][0]
        else:
            empty_hap_ids.add(sid)
        mut_rows += rows
    obs_ids, het_ids = set(), set()
    var_files = sorted(variants_dir.glob("*.pysamstats.variants.txt"))
    print(f"Файлов variants: {len(var_files)}", flush=True)
    for i, p in enumerate(var_files, 1):
        progress("variants", i, len(var_files))
        rows = list(read_variants_1000g(p, het_min, het_max))
        if rows:
            obs_ids.add(rows[0]["sample_id"])
        mut_rows += rows
    het_rows = []
    het_files = sorted(variants_dir.glob("*.pysamstats.heteroplasmy.txt"))
    print(f"Файлов heteroplasmy: {len(het_files)}", flush=True)
    for i, p in enumerate(het_files, 1):
        progress("heteroplasmy", i, len(het_files))
        rows = list(read_heteroplasmy_1000g(p))
        het_ids.add(_sample_id_from_name(p))
        het_rows += rows

    seen = set()
    for r in mut_rows:
        if r["haplogroup"] is None:
            r["haplogroup"] = hap_of.get(r["sample_id"])
        key = (r["sample_id"], r["source"], r["normalized"])
        r["is_duplicate"] = key in seen
        seen.add(key)

    print("Типы наблюдаемых мутаций:",
          dict(Counter(r["type"] for r in mut_rows if r["source"] == "observed")), flush=True)
    print("Считаю сводку по образцам...", flush=True)
    by_obs, by_het, n_exp = defaultdict(list), defaultdict(list), Counter()
    for r in mut_rows:  # группируем один раз, не перебираем все строки для каждого образца
        if r["source"] == "observed":
            by_obs[r["sample_id"]].append(r)
        else:
            n_exp[r["sample_id"]] += 1
    for r in het_rows:
        by_het[r["sample_id"]].append(r)

    summary = []
    for sid in sorted(hap_ids | obs_ids | het_ids):
        obs = by_obs.get(sid, [])
        het = by_het.get(sid, [])
        depths = [r["depth"] for r in obs if r["depth"] is not None]
        summary.append({
            "sample_id": sid, "haplogroup": hap_of.get(sid),
            "n_expected": n_exp[sid],
            "n_observed": len(obs),
            "n_observed_heteroplasmic": sum(1 for r in obs if r["is_heteroplasmic"]),
            "n_het_sites": sum(1 for r in het if r["minor_pct"] is not None and r["minor_pct"] >= het_min),
            "n_het_indel_unresolved": sum(1 for r in het if r["minor_kind"] == "indel_unresolved"),
            "median_depth_at_variants": median(depths) if depths else None,
            "has_haplogroup_file": sid in hap_ids, "haplogroup_file_empty": sid in empty_hap_ids,
            "has_variants_file": sid in obs_ids,
            "has_heteroplasmy_file": sid in het_ids,
        })

    if copynum_file:
        summary = add_copy_numbers(summary, read_copy_numbers(copynum_file))
        n_cn = sum(1 for r in summary if r["has_copy_number"])
        print(f"Число копий мтДНК: найдено для {n_cn} из {len(summary)} образцов", flush=True)
    if meta_files:
        summary = add_metadata(summary, read_metadata_1000g(**meta_files), qc)
        print("Категории отбора:", dict(Counter(r["selection_category"] for r in summary)), flush=True)
        write_tsv(haplogroup_counts(summary), Path(out_dir) / "haplogroup_counts_1000g.tsv")

    print("Записываю таблицы...", flush=True)
    out_dir.mkdir(parents=True, exist_ok=True)
    write_tsv(mut_rows, out_dir / "mutations_long_1000g.tsv")
    write_tsv(het_rows, out_dir / "heteroplasmy_1000g.tsv")
    write_tsv(summary, out_dir / "samples_1000g.tsv")
    print(f"Образцов: гаплогруппа {len(hap_of)}, variants {len(obs_ids)}, heteroplasmy {len(het_ids)}; "
          f"во всех трёх: {len(set(hap_of) & obs_ids & het_ids)}")
    if empty_hap_ids:
        print(f"Пустых файлов гаплогруппы: {len(empty_hap_ids)}: {sorted(empty_hap_ids)[:10]}")
    return len(mut_rows), len(het_rows), len(summary)


def _selftest():
    p = parse_mutation
    assert p("A263G")["normalized"] == "A263G"
    assert p("263G")["type"] == "SNV"
    assert p("T152C!")["is_back"] and p("T152C!")["normalized"] == "T152C"
    assert p("(T152C)")["is_questionable"]
    assert p("315.1C")["type"] == "ins" and p("315.1C")["normalized"] == "315.1C"
    assert p("523d")["normalized"] == "523del"
    assert p("522-523del")["normalized"] == "522-523del"
    assert p("3107N")["type"] == "SNV"
    assert p("???")["type"] == "unknown"
    muts = [p("523d"), p("524d"), p("A263G")]
    assert sorted(m["normalized"] for m in collapse_deletions(muts)) == ["523-524del", "A263G"]
    recs = [{"sample_id": "S1", "hap_short": "H16a", "version": None,
             "list_of_mut_all": [{"SNP": "A263G"}, {"SNP": "A263G"}, {"SNP": "315.1C"}]}]
    rows = list(mutations_to_rows(recs))
    assert len(rows) == 3 and rows[1]["is_duplicate"] and rows[0]["classifier"] == "Deep"
    a = parse_allele_change
    assert a("T", 152, "C")[0]["normalized"] == "T152C"
    assert a("-", 315, "C")[0]["normalized"] == "315.1C"
    assert [m["normalized"] for m in a("C", 315, "CCC")] == ["315.1C", "315.2C"]
    assert a("CA", 523, "-")[0]["normalized"] == "523-524del"
    assert a("CA", 522, "C")[0]["normalized"] == "523del"
    assert a("T", 310, "TC")[0]["normalized"] == "310.1C"
    import tempfile
    with tempfile.TemporaryDirectory() as d:  # делеция 9 п.н. в формате pysamstats
        f = Path(d) / "S1.pysamstats.variants.txt"
        lines = ["CHROM\tPOS\tREF\tALT\tPERCENTREF\tPERCENTALT\tDEPTH"]
        for i, b in enumerate("CCCCCTCTA"):
            lines.append(f"chrM\t{8272 + i}\t{b}\tDELETIONS\t10\t{90 + i / 10}\t7000")
        lines += ["chrM\t3107\tN\tDELETIONS\t0\t100\t5000", "chrM\t309\tC\tINSERTIONS\t66\t33\t4000",
                  "chrM\t152\tT\tC\t0\t99.9\t3500"]
        f.write_text("\n".join(lines) + "\n", encoding="utf-8")
        got = {r["normalized"]: r for r in read_variants_1000g(f)}
    assert got["8272-8280del"]["n_positions"] == 9 and got["8272-8280del"]["ref"] == "CCCCCTCTA"
    assert "3107del" in got and got["309insertion"]["type"] == "ins_unresolved" and "T152C" in got
    assert len(got) == 4
    mem = {"C1": {"mother_id": "M1"}, "C2": {"mother_id": "M1"}, "M1": {"mother_id": ""},
           "K1": {"mother_id": "C1"}, "X": {"mother_id": ""}}
    top = {s: _maternal_top(s, mem) for s in mem}
    assert top["C1"] == top["C2"] == top["K1"] == "M1" and top["X"] == "X"
    assert macro_haplogroup("H16a") == "H" and macro_haplogroup("L3e2b") == "L3" and macro_haplogroup("HV0") == "HV"
    with tempfile.TemporaryDirectory() as d:  # файл с числом копий в том виде, как он лежит в репозитории
        f = Path(d) / "cn.txt"
        f.write_text("sample  avg_chr1_coverage  avg_mito_coverage  mito_cn\nHG00096 34.9789    13825.4    790.5\n"
                     "HG00097 33.7262    15006.3    889.89\n", encoding="utf-8")
        cn = read_copy_numbers(f)
    assert cn["HG00096"]["mito_cn"] == 790.5 and cn["HG00097"]["avg_mito_coverage"] == 15006.3
    assert abs(2 * cn["HG00096"]["avg_mito_coverage"] / cn["HG00096"]["avg_chr1_coverage"] - 790.5) < 0.1
    summ = [{"sample_id": s, "haplogroup": "H1", "n_het_sites": h} for s, h in
            (("M1", 1), ("C1", 2), ("C2", 40), ("X", 3))]
    summ = add_copy_numbers(summ, {"M1": {"avg_chr1_coverage": 30, "avg_mito_coverage": 900.0, "mito_cn": 60.0},
                                   "C1": {"avg_chr1_coverage": 30, "avg_mito_coverage": 5000.0, "mito_cn": 300.0},
                                   "C2": {"avg_chr1_coverage": 30, "avg_mito_coverage": 9000.0, "mito_cn": 600.0}})
    meta = {"members": {"M1": {"mother_id": "", "population": "GBR", "superpopulation": "EUR"},
                        "C1": {"mother_id": "M1", "population": "GBR", "superpopulation": "EUR"},
                        "C2": {"mother_id": "M1", "population": "GBR", "superpopulation": "EUR"},
                        "X": {"mother_id": "", "population": "CEU", "superpopulation": "EUR"}},
            "panel_ids": set(), "pop_desc": {}, "pop_blood": {"GBR": "no", "CEU": "yes"}}
    res = {r["sample_id"]: r for r in add_metadata(summ, meta)}  # без порогов: из семьи остаётся образец с лучшим покрытием
    assert res["C2"]["selection_category"] == "ok" and res["C1"]["selection_category"] == "maternal_relative"
    assert res["M1"]["selection_category"] == "maternal_relative" and res["X"]["selection_category"] == "ok"
    assert res["X"]["dna_from_blood"] == "yes" and res["X"]["avg_mito_coverage"] is None
    res = {r["sample_id"]: r for r in add_metadata(summ, meta, {"max_het_sites": 10, "min_mito_cn": 100})}
    assert res["C2"]["selection_category"] == "low_quality" and res["C2"]["qc_fail_reasons"] == "n_het_sites>10"
    assert res["M1"]["qc_fail_reasons"] == "mito_cn<100" and res["C1"]["selection_category"] == "ok"
    print("Все проверки пройдены")


if __name__ == "__main__":
    if "--test" in sys.argv:
        _selftest()
    elif len(sys.argv) == 5 and sys.argv[1] == "1000g":
        n_mut, n_het, n_samples = build_1000g(sys.argv[2], sys.argv[3], sys.argv[4])
        print(f"Строк мутаций: {n_mut}, строк гетероплазмий: {n_het}, образцов: {n_samples}")
    elif len(sys.argv) == 3:
        n = write_tsv(mutations_to_rows(load_jsonl(sys.argv[1])), sys.argv[2])
        print("Записано строк:", n)
    else:  # запуск без аргументов: берём пути из настроек вверху файла
        if MODE == "1000g":
            for d in (HAPLOGROUP_DIR, VARIANTS_DIR):
                if not d.is_dir():
                    sys.exit(f"Папка не найдена: {d}\nПроверь настройки в начале mutations.py "
                             f"(PROJECT_DIR сейчас: {PROJECT_DIR})")
            meta = {"ped": PED_FILE, "panel": PANEL_FILE, "pops": POPS_FILE}
            if not all(p.is_file() for p in meta.values()):
                print("Метаданные не найдены, пропускаю:", [str(p) for p in meta.values() if not p.is_file()])
                meta = None
            copynum = COPYNUM_FILE if COPYNUM_FILE.is_file() else None
            if copynum is None:
                print("Файл с числом копий мтДНК не найден, пропускаю:", COPYNUM_FILE)
            qc = {"min_mito_coverage": MIN_MITO_COVERAGE, "min_mito_cn": MIN_MITO_CN, "max_het_sites": MAX_HET_SITES}
            n_mut, n_het, n_samples = build_1000g(HAPLOGROUP_DIR, VARIANTS_DIR, OUT_1000G, HET_MIN, HET_MAX, meta,
                                                  copynum, qc)
            print(f"Строк мутаций: {n_mut}, строк гетероплазмий: {n_het}, образцов: {n_samples}")
            print("Результаты в:", OUT_1000G)
        elif MODE == "genotek":
            if not GENOTEK_JSONL.is_file():
                sys.exit(f"Файл не найден: {GENOTEK_JSONL}\nПроверь GENOTEK_JSONL в начале mutations.py")
            n = write_tsv(mutations_to_rows(load_jsonl(GENOTEK_JSONL)), OUT_GENOTEK)
            print("Записано строк:", n, "->", OUT_GENOTEK)
        else:
            sys.exit(f'MODE должен быть "1000g" или "genotek", сейчас: {MODE!r}')