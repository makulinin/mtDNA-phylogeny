#!/usr/bin/env bash
# ADMIXTURE для 1000 Genomes.
#
# Что делает:
#   1. скачивает VCF хромосом из CHROMS (20 21 22)
#   2. оставляет только образцы из анализа (selection_category == ok в samples_1000g.tsv)
#   3. оставляет простые SNP (два варианта), не редкие (MAF >= 0.05), убирает зависимые друг от друга (LD-прореживание)
#   4. запускает ADMIXTURE для K = KMIN..KMAX с кросс-валидацией

set -euo pipefail

#настройки
# Путь к проекту ИЗ WSL
PROJECT="/mnt/c/Users/arina/PycharmProjects/mtDNA-phylogeny"
CHROMS="20 21 22"          # потом можно "1 2 3 ... 22"
KMIN=2
KMAX=10
MAF=0.05
LD_WINDOW=50               # LD-прореживание: окно (число SNP), шаг, порог r^2
LD_STEP=5
LD_R2=0.2
THREADS=$(nproc)

WORK="$HOME/admixture_1000g"
BASE_URL="https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502"


SAMPLES_TSV="$PROJECT/out/1000g/samples_1000g.tsv"
OUT_DIR="$PROJECT/out/1000g/admixture"

for tool in plink2 admixture wget awk; do
  command -v "$tool" >/dev/null || { echo "Не найдена программа: $tool (см. инструкцию в начале файла)"; exit 1; }
done
[ -f "$SAMPLES_TSV" ] || { echo "Нет файла $SAMPLES_TSV. Сначала запусти mutations.py"; exit 1; }

mkdir -p "$WORK" "$OUT_DIR"
cd "$WORK"

echo "== 1. Скачиваю VCF =="
for c in $CHROMS; do
  f="ALL.chr${c}.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz"
  wget -c -nv "$BASE_URL/$f"
done

echo "== 2. Список образцов для анализа =="
# plink2 ждёт файл с заголовком #IID
awk -F'\t' 'NR==1{for(i=1;i<=NF;i++){if($i=="sample_id")a=i; if($i=="selection_category")b=i}; print "#IID"; next}
            $b=="ok"{print $a}' "$SAMPLES_TSV" > keep.txt
echo "Образцов в списке: $(( $(wc -l < keep.txt) - 1 ))"

echo "== 3. Отбор SNP =="
: > merge_list.txt
for c in $CHROMS; do
  f="ALL.chr${c}.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz"
  plink2 --vcf "$f" --keep keep.txt \
         --snps-only just-acgt --min-alleles 2 --max-alleles 2 \
         --maf "$MAF" --set-all-var-ids '@:#:$r:$a' --rm-dup exclude-all \
         --threads "$THREADS" --make-pgen --out "chr${c}"
  echo "chr${c}" >> merge_list.txt
done

if [ "$(wc -l < merge_list.txt)" -gt 1 ]; then
  plink2 --pmerge-list merge_list.txt --threads "$THREADS" --make-pgen --out all_chr
else
  first=$(head -n1 merge_list.txt)
  for ext in pgen pvar psam; do cp "$first.$ext" "all_chr.$ext"; done
fi

echo "== 4. LD-прореживание =="
plink2 --pfile all_chr --indep-pairwise "$LD_WINDOW" "$LD_STEP" "$LD_R2" --threads "$THREADS" --out pruned
plink2 --pfile all_chr --extract pruned.prune.in --threads "$THREADS" --make-bed --out data
echo "SNP после отбора: $(wc -l < data.bim), образцов: $(wc -l < data.fam)"

echo "== 5. ADMIXTURE, K = $KMIN..$KMAX =="
for K in $(seq "$KMIN" "$KMAX"); do
  echo "--- K=$K ---"
  admixture --cv -j"$THREADS" data.bed "$K" | tee "log${K}.out"
done

echo "== 6. Копирую результаты в $OUT_DIR =="
cp data.fam data.bim "$OUT_DIR"/
cp data.*.Q log*.out "$OUT_DIR"/
grep -h "CV error" log*.out | tee "$OUT_DIR/cv_errors.txt"
echo "Готово. Порядок людей в файлах .Q такой же, как в data.fam (2-я колонка = ID образца)."