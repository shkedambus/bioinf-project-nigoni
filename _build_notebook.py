"""Генератор адаптированного ноутбука для Caenorhabditis nigoni (GCA_027920645.1)."""
import json, nbformat as nbf  # nbformat may be missing; fallback below

def md(t): return {"cell_type":"markdown","metadata":{},"source":t}
def code(t): return {"cell_type":"code","metadata":{},"execution_count":None,"outputs":[],"source":t}

cells = []

# ---- 0. Заголовок ----
cells.append(md(r"""# Индивидуальная часть проекта — *Caenorhabditis nigoni*

**Сборка:** `GCA_027920645.1` (ASM2792064v1), GenBank, штамм **JU1421**
**Организм:** *Caenorhabditis nigoni* — свободноживущая почвенная нематода, ближайший родственник *C. briggsae* (клада *Elegans*).

| Параметр | Значение |
|---|---|
| Уровень сборки | Chromosome (6 хромосом: I–V, X) |
| Длина генома | ~128.5 Мб |
| Scaffold N50 | 20.46 Мб (геном **не** фрагментирован) |
| Contig N50 | 3.97 Мб |
| GC-состав | 37.5 % |
| Доля N (gaps) | 39.7 кб (~0.03 %) — для аннотации пригоден |
| Аннотация NCBI | **отсутствует** (GenBank-сборка, 0 генов) → аннотируем **AUGUSTUS** |
| Среда обитания | почва / гниющая органика, ~20 °C |

> **Главное отличие от RefSeq-варианта** (как у *C. remanei*, `GCF_…`): у GenBank-сборки `GCA_027920645.1`
> **нет ни GFF-аннотации, ни протеома**. Поэтому ген-предсказание делаем локально программой
> **AUGUSTUS** со встроенной моделью `caenorhabditis` (без лицензии, без обучения) — пункт 2 задания
> («скачиваем аннотацию **или делаем через GeneMark**»). Из предсказания получаем GFF и протеом.

## Что и откуда скачиваем (NCBI FTP `GCA_027920645.1_ASM2792064v1`)
1. **`*_genomic.fna.gz`** — последовательность генома (FASTA). *(GFF и протеома на FTP нет.)*

## План
0. Установка инструментов · 1. Скачивание генома · 2. Статистика генома
2.5 **Аннотация генов (AUGUSTUS)** → GFF + протеом
3. Эпигенетические гены (Pfam/HMMER) · 4. G-квадруплексы · 5. Z-ДНК (zhunt)
6. Распределение структур по геному · 7. Сравнение с фоном · 8. Итоги

> **TEST_MODE** (ячейка с путями): при `True` тяжёлые шаги (AUGUSTUS, zhunt, G4, таблицы)
> считаются только по хромосомам из `TEST_CHROMS` — удобно проверить пайплайн за ~30–45 мин.
> Для полного генома поставьте `TEST_MODE = False`."""))

# ---- 0. Установка ----
cells.append(md(r"""## 0. Установка инструментов

Платформа — **Linux** (а не macOS, как в исходной тетрадке с Homebrew). CLI-инструменты
(`augustus`, `bedtools`, `hmmer`) ставим через **conda/mamba (bioconda)**. `hmmsearch` может уже
стоять в системе. Все бинарники лежат в conda-окружении; чтобы ядро ноутбука их видело, в первой
ячейке добавляем путь окружения в `PATH` и задаём `AUGUSTUS_CONFIG_PATH`."""))

cells.append(code("%pip install -q pandas openpyxl"))

cells.append(code(r"""import os
# Бинарники augustus/bedtools/getAnnoFasta.pl и модели AUGUSTUS лежат в conda-окружении.
# Подставьте свой префикс окружения, если он другой:
CONDA_PREFIX = "/home/donskoydmv/miniforge3"
os.environ["PATH"] = f"{CONDA_PREFIX}/bin:" + os.environ["PATH"]
os.environ["AUGUSTUS_CONFIG_PATH"] = f"{CONDA_PREFIX}/config"
print("PATH ok; AUGUSTUS_CONFIG_PATH =", os.environ["AUGUSTUS_CONFIG_PATH"])"""))

cells.append(code(r"""%%bash
# идемпотентная установка: если инструменты уже есть — ничего не делаем
if command -v augustus >/dev/null && command -v bedtools >/dev/null && command -v hmmsearch >/dev/null; then
  echo "инструменты на месте"
else
  mamba install -y -c bioconda -c conda-forge augustus bedtools hmmer
fi"""))

cells.append(code(r"""!augustus --version 2>&1 | head -1
!bedtools --version
!hmmsearch -h | head -2
!command -v getAnnoFasta.pl"""))

cells.append(code(r"""from pathlib import Path
from collections import defaultdict, Counter
import re, gzip, subprocess
import pandas as pd

GENOME = "data/genome.fna"
GFF    = "data/anno.gff"      # будет создан AUGUSTUS
PROT   = "data/proteome.faa"  # будет создан AUGUSTUS (getAnnoFasta)
SIZES  = "data/genome.sizes"

# --- режим теста ---------------------------------------------------------
# TEST_MODE=True  -> тяжёлые шаги только по TEST_CHROMS (быстрая проверка)
# TEST_MODE=False -> полный геном (6 хромосом)
TEST_MODE   = False            # False -> полный геном (6 хромосом); True -> только TEST_CHROMS
TEST_CHROMS = ["CP115869.1"]   # хромосома X — самая длинная (29 Мб); используется при TEST_MODE=True"""))

# ---- 1. Скачивание ----
cells.append(md(r"""## 1. Скачивание генома

У GenBank-сборки на FTP есть только последовательность (`*_genomic.fna.gz`).
Аннотацию и протеом получим сами в разделе 2.5."""))

cells.append(code(r"""%%bash
mkdir -p data
B=https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/027/920/645/GCA_027920645.1_ASM2792064v1
[ -s data/genome.fna ] || curl -sL $B/GCA_027920645.1_ASM2792064v1_genomic.fna.gz | gunzip > data/genome.fna
ls -lh data/genome.fna
echo "последовательностей: $(grep -c '^>' data/genome.fna)"
grep '^>' data/genome.fna"""))

# ---- 2. Статистика ----
cells.append(md(r"""## 2. Статистика генома (для отчёта)

Длина, GC, доля N, N50, число хромосом."""))

cells.append(code(r"""def read_fasta(path):
    seqs, name, buf = {}, None, []
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                if name: seqs[name] = "".join(buf)
                name = line[1:].split()[0]; buf = []
            else:
                buf.append(line.strip())
        if name: seqs[name] = "".join(buf)
    return seqs"""))

cells.append(code(r"""genome = {k: v.upper() for k, v in read_fasta(GENOME).items()}
CHROM_SIZES = {k: len(v) for k, v in genome.items()}

# рабочий набор хромосом (полный геном или подмножество в режиме теста)
WORK_CHROMS = TEST_CHROMS if TEST_MODE else list(genome.keys())

total = sum(CHROM_SIZES.values())
gc = sum(s.count("G")+s.count("C") for s in genome.values())
nN = sum(s.count("N") for s in genome.values())
lens  = sorted(CHROM_SIZES.values(), reverse=True)
run, n50 = 0, 0
for L in lens:
    run += L
    if run >= total/2: n50 = L; break"""))

cells.append(code(r"""print(f"Последовательностей : {len(genome)}")
print(f"Длина генома: {total:,} bp")
print(f"GC-состав: {100*gc/(total-nN):.2f} %")
print(f"Доля N (gaps): {100*nN/total:.4f} %  ({nN:,} bp)")
print(f"N50: {n50:,} bp")
for k,v in sorted(CHROM_SIZES.items(), key=lambda x:-x[1]):
    print(f"   {k:16} {v:>12,} bp")

# genome.sizes — только по рабочим хромосомам (для bedtools complement/shuffle)
with open(SIZES, "w") as f:
    for k in WORK_CHROMS:
        f.write(f"{k}\t{CHROM_SIZES[k]}\n")
print("\nрабочих хромосом (WORK_CHROMS):", WORK_CHROMS, "| TEST_MODE =", TEST_MODE)"""))

# ---- 2.5 Аннотация AUGUSTUS ----
cells.append(md(r"""## 2.5. Аннотация генов — AUGUSTUS (модель `caenorhabditis`)

У GenBank-сборки аннотации нет → предсказываем гены локально. **AUGUSTUS** имеет встроенную
обученную модель `caenorhabditis` (на *C. elegans*), что идеально подходит для *C. nigoni* —
ни лицензии, ни обучения не требуется.

- Запускаем **по одной хромосоме параллельно** (по процессу на хромосому) — упирается в самую
  длинную (~26 мин на 29 Мб на этой машине), полный геном ~26 мин на 16 ядрах.
- `--gff3=on` даёт GFF3 с признаками `gene, transcript, CDS, intron, five/three_prime_utr,
  transcription_start_site`. UTR включён → у генов есть настоящий TSS (нужен для промоторов).
- ID генов AUGUSTUS нумерует заново в каждом запуске (`g1, g2, …`), поэтому при склейке
  **префиксуем ID именем хромосомы**, чтобы не было коллизий.
- Протеом берём через `getAnnoFasta.pl` (имена белков = ID транскриптов, напр. `…_g1.t1`)."""))

cells.append(code(r"""# одна FASTA на хромосому + параллельный запуск AUGUSTUS
Path("aug").mkdir(exist_ok=True)
for c in WORK_CHROMS:
    (Path("aug")/f"{c}.fna").write_text(f">{c}\n{genome[c]}\n")

procs = {}
for c in WORK_CHROMS:
    gff = Path(f"aug/{c}.gff")
    if gff.exists() and gff.stat().st_size > 0:        # кэш: не пересчитываем
        print("пропуск (GFF уже есть):", c); continue
    out = open(f"aug/{c}.gff", "w"); err = open(f"aug/{c}.err", "w")
    procs[c] = (subprocess.Popen(
        ["augustus", "--species=caenorhabditis", "--gff3=on", "--softmasking=off",
         f"aug/{c}.fna"], stdout=out, stderr=err), out, err)
    print("запущен AUGUSTUS:", c)

for c,(p,out,err) in procs.items():
    p.wait(); out.close(); err.close()
    print(f"готово: {c}  (rc={p.returncode})")"""))

cells.append(code(r"""# getAnnoFasta -> протеом per-chrom; склейка GFF и протеома с префиксацией ID
def chrom_prefix(c): return c.replace(".", "_") + "_"

with open(GFF, "w") as gout, open(PROT, "w") as pout:
    for c in WORK_CHROMS:
        pref = chrom_prefix(c)
        # протеом: getAnnoFasta.pl пишет aug/<c>.aa рядом с gff
        subprocess.run(["getAnnoFasta.pl", f"aug/{c}.gff"], check=True)
        aa = Path(f"aug/{c}.aa")
        if aa.exists():
            for line in open(aa):
                pout.write(">"+pref+line[1:] if line.startswith(">") else line)
        # gff: только строки-признаки, ID/Parent с префиксом хромосомы
        for line in open(f"aug/{c}.gff"):
            if line.startswith("#") or not line.strip():
                continue
            col = line.rstrip("\n").split("\t")
            if len(col) < 9:
                continue
            col[8] = col[8].replace("ID=g", "ID="+pref+"g").replace("Parent=g", "Parent="+pref+"g")
            gout.write("\t".join(col)+"\n")

n_genes = sum(1 for l in open(GFF) if l.split("\t")[2:3]==["gene"])
n_prot  = sum(1 for l in open(PROT) if l.startswith(">"))
print(f"GFF: {GFF}  | генов: {n_genes:,}")
print(f"Протеом: {PROT}  | белков: {n_prot:,}")"""))

# ---- 3. Эпигенетические гены ----
cells.append(md(r"""## 3. Эпигенетические гены: поиск ≥10 семейств по Pfam/HMMER

**Логика:** протеом → `hmmsearch` против профилей выбранных Pfam-семейств →
сопоставляем найденные белки с генами (через GFF) → таблица «семейство–ген».

Профили Pfam тянем поштучно из InterPro (`…?annotation=hmm`).

Семейства подобраны из листа **selected** и покрывают требуемые группы:
ДНК-метилтрансферазы, модификации гистонов (write/erase/read), гистон-подобные белки."""))

cells.append(code(r"""FAMILIES = [
 ("PF00145","DNA_methylase", "ДНК-метилтрансферазы C5 (DNMT1/3)", "DNA methylation (write)"),
 ("PF01429","MBD", "Метил-CpG-связывающий домен (MeCP2/MBD)", "DNA methylation (read)"),
 ("PF02008","zf-CXXC", "CXXC цинк-палец (связывание неметил-CpG)", "DNA/CpG binding"),
 ("PF12851","Tet_JBP", "TET/JBP диоксигеназы (деметилирование)", "DNA demethylation"),
 ("PF00856","SET", "SET гистон-метилтрансферазы (EZH2/SETD)", "Histone methylation (write)"),
 ("PF02373","JmjC", "JmjC гистон-деметилазы (KDM)", "Histone demethylation (erase)"),
 ("PF00850","Hist_deacetyl", "Гистон-деацетилазы HDAC I/II", "Histone deacetylation (erase)"),
 ("PF02146","SIR2", "Сиртуины - HDAC класс III", "Histone deacetylation (erase)"),
 ("PF01853","MOZ_SAS", "MYST гистон-ацетилтрансферазы", "Histone acetylation (write)"),
 ("PF00583","Acetyltransf_1", "GNAT ацетилтрансферазы", "Histone acetylation (write)"),
 ("PF00439","Bromodomain", "Бромодомен - чтение ацетил-лизина", "Histone acetyl (read)"),
 ("PF00385","Chromo","Хромодомен - чтение метил-лизина (HP1)", "Histone methyl (read)"),
 ("PF00628","PHD", "PHD-палец - чтение метилирования", "Histone (read)"),
 ("PF00567","Tudor", "Tudor-домен - чтение метил-остатков", "Histone (read)"),
 ("PF00125","Histone", "Кор-гистоны / гистон-подобные H2A/B/H3/H4","Histone fold"),
 ("PF00176","SNF2_N", "SNF2 АТФазы (SWI/SNF, ISWI, CHD)", "Chromatin remodeling"),
]"""))

cells.append(code(r"""fam_df = pd.DataFrame(FAMILIES, columns=["Pfam","Имя","Описание","Категория"])
ACCS = " ".join(f[0] for f in FAMILIES)
print(f"Семейств: {len(FAMILIES)} (требовалось >=10)")
fam_df"""))

cells.append(md("Скачиваем HMM-профили семейств из InterPro и собираем в `hmm/epi.hmm`"))

cells.append(code(r"""!mkdir -p hmm
!rm -f hmm/epi.hmm
for acc in ACCS.split():
    !curl -sL "https://www.ebi.ac.uk/interpro/api/entry/pfam/{acc}?annotation=hmm" | gunzip >> hmm/epi.hmm
!grep -c '^NAME' hmm/epi.hmm"""))

cells.append(md("hmmsearch: профили семейств (query) против протеома (db); порог — gathering (`--cut_ga`)"))

cells.append(code(r"""!hmmsearch --cut_ga --noali --domtblout epi_hits.domtbl hmm/epi.hmm {PROT} > /dev/null
!echo "готово: $(grep -vc '^#' epi_hits.domtbl) строк попаданий" """))

cells.append(code(r"""hits = []
with open("epi_hits.domtbl") as f:
    for line in f:
        if line.startswith("#"):
            continue
        c = line.split()
        if len(c) < 13: continue
        # c[3]=имя HMM-модели, c[4]=Pfam-accession (PFxxxxx.вер), c[6]=E-value
        hits.append((c[0], c[3], c[4].split(".")[0], float(c[6])))
hits_df = pd.DataFrame(hits, columns=["protein","family","acc","evalue"]).drop_duplicates(["protein","acc"])
print(f"попаданий белок-семейство: {len(hits_df)}; уникальных белков: {hits_df.protein.nunique()}")
hits_df.family.value_counts()"""))

cells.append(md(r"""Сопоставление белок → ген через GFF.

> Отличие от RefSeq-версии: у AUGUSTUS в CDS **нет** `protein_id`, а имя белка из `getAnnoFasta`
> совпадает с **ID транскрипта** (`…_g1.t1`). Поэтому: белок → транскрипт (тождество) →
> ген (`transcript.Parent`). У генов AUGUSTUS нет `Name`, поэтому имя гена = его ID."""))

cells.append(code(r"""def parse_attrs(s):
    return dict(kv.split("=",1) for kv in s.split(";") if "=" in kv)

gene_name, gene_coords, tx2gene = {}, {}, {}
with open(GFF) as f:
    for line in f:
        if line.startswith("#"):
            continue
        c = line.rstrip("\n").split("\t")
        if len(c) < 9: continue
        ftype, attr = c[2], parse_attrs(c[8])
        if ftype == "gene":
            gid = attr.get("ID")
            gene_name[gid] = attr.get("Name", gid)
            gene_coords[gid] = f"{c[0]}:{c[3]}-{c[4]}({c[6]})"
        elif ftype in ("transcript", "mRNA"):
            tx2gene[attr.get("ID")] = attr.get("Parent")

def protein_to_gene(p):           # p — это ID транскрипта (…_g1.t1)
    g = tx2gene.get(p)
    if g is None and ".t" in p:   # запасной разбор: …_g1.t1 -> …_g1
        g = p.rsplit(".t", 1)[0]
    return g, gene_name.get(g, g)

hits_df[["gene_id","gene"]] = hits_df.protein.apply(lambda p: pd.Series(protein_to_gene(p)))
print("белков сопоставлено с генами:", hits_df.gene_id.notna().sum(), "/", len(hits_df))
hits_df.head()"""))

cells.append(md("Итоговая таблица «Проверяемое семейство — Ген — Координаты»"))

cells.append(code(r"""acc2info = {acc:(name,desc,cat) for acc,name,desc,cat in FAMILIES}  # ключ — Pfam accession
rows = []
for _, r in hits_df.iterrows():
    name, desc, cat = acc2info.get(r.acc, (r.family, "", ""))
    rows.append({
        "Проверяемое семейство": f"{r.acc} {name} - {desc}",
        "Категория": cat,
        "Название гена": r.gene if pd.notna(r.gene) else r.protein,
        "Белок (AUGUSTUS)": r.protein,
        "Координаты гена": gene_coords.get(r.gene_id, ""),
    })
epi_table = (pd.DataFrame(rows)
             .sort_values(["Категория","Проверяемое семейство","Название гена"])
             .reset_index(drop=True))
epi_table.to_csv("epigenetic_genes.csv", index=False)

print("Генов по эпигенетическим семействам:")
print(epi_table.groupby("Проверяемое семейство")["Название гена"].nunique().sort_values(ascending=False))
print("\nВсего уникальных генов:", epi_table["Название гена"].nunique())
epi_table.head(30)"""))

# ---- 4. G4 ----
cells.append(md(r"""## 4. G-квадруплексы

Паттерн: `(G{3,5}[ATGC]{1,7}){3,}G{3,5}`.
- ищем на **обоих** стрендах: «+» — по G-паттерну, «−» — по комплементарному
  C-паттерну `(C{3,5}[ATGC]{1,7}){3,}C{3,5}` на той же (плюс-)цепи;
- последовательность в **верхнем регистре** (учёт регистра);
- считаем только по рабочим хромосомам `WORK_CHROMS`.

Результат — `g4.bed` (BED6, координаты 0-based)."""))

cells.append(code(r"""g4_plus  = re.compile(r"(G{3,5}[ATGC]{1,7}){3,}G{3,5}")
g4_minus = re.compile(r"(C{3,5}[ATGC]{1,7}){3,}C{3,5}")"""))

cells.append(code(r"""g4_rows = []
for chrom in WORK_CHROMS:
    seq = genome[chrom]
    for strand, rx in (("+", g4_plus), ("-", g4_minus)):
        for m in rx.finditer(seq):
            g4_rows.append((chrom, m.start(), m.end(), strand))

with open("g4.bed", "w") as f:
    for i,(c,s,e,st) in enumerate(g4_rows):
        f.write(f"{c}\t{s}\t{e}\tG4_{i:06d}\t{e-s}\t{st}\n")"""))

cells.append(code(r"""work_len = sum(CHROM_SIZES[c] for c in WORK_CHROMS)
print(f"G-квадруплексов всего: {len(g4_rows):,}")
print("  по стрендам:", Counter(r[3] for r in g4_rows))
print("  плотность: %.1f на Мб" % (len(g4_rows)/(work_len/1e6)))"""))

# ---- 5. Z-DNA ----
cells.append(md(r"""## 5. Z-ДНК — `zhunt` (фильтр z-score > 400)

Компилируем `zhun3.c` (Ho Lab). Запуск: `zhunt windowsize minsize maxsize file`.

**Формат `<file>.Z-SCORE`:** шапка `имя seqlen fromdin todin`, далее по строке на нуклеотид
(строка j = позиция j, 0-based), 4 колонки: `bestdl  slope  Z-Hunt-score  antisyn`.
Третья колонка — **Z-Hunt score**; фильтруем её по **> 400** (порог из методики ZDNABERT,
Beknazarov et al. 2020).

`zhunt` после расчёта открывает интерактивное меню → запускаем со вводом из `/dev/null`.
Параметры (для отчёта): **windowsize=12, min=8, max=12**. Считаем по `WORK_CHROMS`."""))

cells.append(code(r"""%%bash
mkdir -p zhunt
[ -x zhunt/zhunt ] && { echo "zhunt уже собран"; exit 0; }
curl -sL https://raw.githubusercontent.com/Ho-Lab-Colostate/zhunt/master/zhun3.c -o zhunt/zhun3.c
# ВАЖНО: zhun3.c (старый код) на современном Linux падает с 'buffer overflow detected',
# если собрать обычным cc. Отключаем _FORTIFY_SOURCE и stack-protector — тогда работает.
cc -O2 -U_FORTIFY_SOURCE -D_FORTIFY_SOURCE=0 -fno-stack-protector -o zhunt/zhunt zhunt/zhun3.c -lm
echo "compiled: $([ -x zhunt/zhunt ] && echo yes || echo no)" """))

cells.append(md("готовим по одному файлу-последовательности на хромосому (N→A, координаты 1:1)"))

cells.append(code(r"""CHROMS = WORK_CHROMS
for chrom in CHROMS:
    safe = re.sub(r"[^ACGT]", "A", genome[chrom])
    (Path("zhunt")/f"{chrom}.seq").write_text(safe + "\n")
print("подготовлено .seq:", len(CHROMS))"""))

cells.append(md("запуск zhunt по каждой хромосоме (последовательно; долго — ~18 мин на 29 Мб)"))

cells.append(code(r"""for chrom in CHROMS:
    z = Path("zhunt")/f"{chrom}.seq.Z-SCORE"
    if z.exists() and z.stat().st_size > 0:           # кэш
        print("zhunt пропуск (есть):", chrom); continue
    print("zhunt:", chrom)
    !cd zhunt && ./zhunt 12 8 12 "{chrom}.seq" < /dev/null > /dev/null 2>&1"""))

cells.append(md("фильтр Z-Hunt score > 400, координаты в `_zdna_raw.bed`"))

cells.append(code(r"""ZSCORE_MIN = 400
with open("_zdna_raw.bed", "w") as bed:
    for chrom in CHROMS:
        zfile = Path("zhunt")/f"{chrom}.seq.Z-SCORE"
        if not zfile.exists():
            print("нет вывода для", chrom); continue
        n = 0
        with open(zfile) as f:
            f.readline()
            for j, line in enumerate(f):
                c = line.split()
                if len(c) >= 3 and float(c[2]) > ZSCORE_MIN:
                    bed.write(f"{chrom}\t{j}\t{j+2}\t{c[2]}\n")
                    n += 1
        print(f"  {chrom}: позиций z>{ZSCORE_MIN} = {n:,}")"""))

cells.append(md("сливаем соседние позиции в Z-ДНК-участки (score = макс. z-score)"))

cells.append(code(r"""!sort -k1,1 -k2,2n _zdna_raw.bed | bedtools merge -c 4 -o max | awk 'BEGIN{OFS="\t"}{print $1,$2,$3,"Z_"NR,$4,"+"}' > zdna_zhunt.bed
!echo "Z-ДНК участков: $(wc -l < zdna_zhunt.bed)" """))

cells.append(md(r"""### (Опционально) ZDNABERT
Альтернативный предсказатель Z-ДНК на трансформере (PyTorch + веса, желателен GPU).
Для зачёта достаточно `zhunt`. При запуске режьте хромосому на куски (во избежание OOM)
и результат сохраните в `zdna_zdnabert.bed`."""))

# ---- 6. Распределение ----
cells.append(md(r"""## 6. Распределение структур по геному

Из GFF (AUGUSTUS) строим BED участков: **Exons, Introns, Promoters (1000 bp вверх от TSS),
Downstream (200 bp), Intergenic** — и считаем, куда попали структуры.

> Отличие от RefSeq-версии: AUGUSTUS **не выдаёт признак `exon`**. Поэтому экзоны собираем
> как объединение `CDS + 5'/3'-UTR` каждого транскрипта; интроны — промежутки между
> экзонными фрагментами (как в исходной тетрадке).

- **Таблица 1** — число и доля самих структур по участкам (структура → один участок по приоритету
  Exon>Intron>Promoter>Downstream>Intergenic).
- **Таблица 2** — число и доля участков, содержащих ≥1 структуру."""))

cells.append(code(r"""# координаты фичей из GFF (AUGUSTUS): exon = CDS + UTR
genes, exons_by_rna = [], defaultdict(list)
with open(GFF) as f:
    for line in f:
        if line.startswith("#"): continue
        c = line.rstrip("\n").split("\t")
        if len(c) < 9: continue
        seqid, ftype, start, end, strand, attr = c[0], c[2], int(c[3]), int(c[4]), c[6], parse_attrs(c[8])
        if ftype == "gene":
            genes.append((seqid, start-1, end, strand))
        elif ftype in ("CDS", "five_prime_utr", "three_prime_utr"):
            exons_by_rna[attr.get("Parent")].append((seqid, start-1, end, strand))

def write_bed(path, intervals):
    with open(path, "w") as f:
        for iv in intervals:
            chrom, s, e = iv[0], max(0, iv[1]), min(iv[2], CHROM_SIZES.get(iv[0], iv[2]))
            if e > s:
                f.write(f"{chrom}\t{s}\t{e}\n")

Path("features").mkdir(exist_ok=True)
write_bed("features/exons.bed", [e for lst in exons_by_rna.values() for e in lst])

introns = []
for lst in exons_by_rna.values():
    s = sorted(lst, key=lambda x: x[1])
    for a, b in zip(s, s[1:]):
        if b[1] > a[2]:
            introns.append((a[0], a[2], b[1]))
write_bed("features/introns.bed", introns)

promoters, downstream, gene_iv = [], [], []
for chrom, s, e, strand in genes:
    gene_iv.append((chrom, s, e))
    if strand == "+":
        promoters.append((chrom, s-1000, s)); downstream.append((chrom, e, e+200))
    else:
        promoters.append((chrom, e, e+1000)); downstream.append((chrom, s-200, s))
write_bed("features/promoters.bed", promoters)
write_bed("features/downstream.bed", downstream)
write_bed("features/genes.bed", gene_iv)
print("BED участков записаны в features/")"""))

cells.append(code(r"""# сортировка + слияние перекрытий; межгенник = геном минус гены
for name in ["exons","introns","promoters","downstream","genes"]:
    !sort -k1,1 -k2,2n features/{name}.bed | bedtools merge -i - > features/{name}.merged
    !mv features/{name}.merged features/{name}.bed
!sort -k1,1 -k2,2n features/genes.bed | bedtools complement -i - -g {SIZES} > features/intergenic.bed

for name in ["exons","introns","promoters","downstream","intergenic"]:
    n = sum(1 for _ in open(f"features/{name}.bed"))
    print(f"{name:12} участков: {n:>8,}")"""))

cells.append(code(r"""# приоритет отнесения структуры к ОДНОМУ участку
PRIORITY = [("Exons","exons"), ("Introns","introns"),
            ("Promoters (1000 up)","promoters"), ("Downstream (200 bp)","downstream"),
            ("Intergenic","intergenic")]

def classify(struct_bed):
    "Каждую структуру относим к первому по приоритету участку, который она пересекает."
    assigned = Counter()
    !sort -k1,1 -k2,2n {struct_bed} > _remaining.bed
    total_s = sum(1 for _ in open("_remaining.bed"))
    for label, key in PRIORITY:
        feat = f"features/{key}.bed"
        hit = !bedtools intersect -u -a _remaining.bed -b {feat}
        !bedtools intersect -v -a _remaining.bed -b {feat} > _rest.bed
        assigned[label] = len(hit)
        !mv _rest.bed _remaining.bed
    return assigned, total_s

def regions_with_structure(struct_bed):
    "Сколько участков каждого типа содержат >=1 структуру."
    res = {}
    for label, key in PRIORITY:
        feat = f"features/{key}.bed"
        n_tot = sum(1 for _ in open(feat))
        hit = !bedtools intersect -u -a {feat} -b {struct_bed}
        res[label] = (len(hit), n_tot)
    return res"""))

cells.append(code(r"""# Таблица 1: число и доля СТРУКТУР по участкам
def table1(struct_bed, name):
    counts, tot = classify(struct_bed)
    return pd.DataFrame({
        "Участок":[l for l,_ in PRIORITY],
        f"Число ({name})":[counts[l] for l,_ in PRIORITY],
        f"Доля ({name})":[round(counts[l]/tot,4) if tot else 0 for l,_ in PRIORITY]})

TABLE1 = table1("g4.bed","G4").merge(table1("zdna_zhunt.bed","Zhunt"), on="Участок")
TABLE1.to_csv("table1_structures_distribution.csv", index=False)
print("=== Таблица 1: распределение структур по участкам ===")
TABLE1"""))

cells.append(code(r"""# Таблица 2: число и доля УЧАСТКОВ, содержащих структуру
def table2(struct_bed, name):
    res = regions_with_structure(struct_bed)
    return pd.DataFrame({
        "Участок":[l for l,_ in PRIORITY],
        f"Участков со структурой ({name})":[res[l][0] for l,_ in PRIORITY],
        f"Доля участков ({name})":[round(res[l][0]/res[l][1],4) if res[l][1] else 0 for l,_ in PRIORITY]})

TABLE2 = table2("g4.bed","G4").merge(table2("zdna_zhunt.bed","Zhunt"), on="Участок")
TABLE2.to_csv("table2_regions_with_structure.csv", index=False)
print("=== Таблица 2: доля участков с >=1 структурой ===")
TABLE2"""))

# ---- 7. Фон ----
cells.append(md(r"""## 7. Сравнение с фоном

`bedtools shuffle` случайно перемещает структуры по геному (сохраняя число и длины);
классифицируем так же и усредняем по нескольким перестановкам.
**Обогащение** = доля наблюдаемая / доля фоновая (>1 — структуры в участке чаще случайного)."""))

cells.append(code(r"""def enrichment_table(struct_bed, name, n_iter=5):
    obs, tot = classify(struct_bed)
    bg = Counter()
    for it in range(n_iter):
        seed = it+1
        !bedtools shuffle -i {struct_bed} -g {SIZES} -seed {seed} -noOverlapping 2>/dev/null | sort -k1,1 -k2,2n > _shuf.bed
        counts, t = classify("_shuf.bed")
        for l,_ in PRIORITY:
            bg[l] += (counts[l]/t)/n_iter if t else 0
    rows = []
    for l,_ in PRIORITY:
        o = obs[l]/tot if tot else 0
        rows.append({"Участок":l, f"Доля набл. ({name})":round(o,4),
                     f"Доля фон ({name})":round(bg[l],4),
                     f"Обогащение ({name})":round(o/bg[l],2) if bg[l] else float('nan')})
    return pd.DataFrame(rows)

ENRICH = enrichment_table("g4.bed","G4").merge(enrichment_table("zdna_zhunt.bed","Zhunt"), on="Участок")
ENRICH.to_csv("table1_vs_background.csv", index=False)
print("=== Сравнение распределения структур с фоном ===")
ENRICH"""))

# ---- 8. Итоги ----
cells.append(md(r"""## 8. Итоговые файлы для GitHub / README

- `data/genome.fna` — геном; `data/anno.gff`, `data/proteome.faa` — аннотация AUGUSTUS
- `g4.bed`, `zdna_zhunt.bed` — найденные структуры
- `epigenetic_genes.csv` — таблица «семейство–ген»
- `table1_structures_distribution.csv`, `table2_regions_with_structure.csv`, `table1_vs_background.csv`"""))

cells.append(code(r"""print("ИТОГО для отчёта — GCA_027920645.1 (C. nigoni)")
print("="*60)
print(f"Длина генома          : {total:,} bp,  GC {100*gc/(total-nN):.1f}%,  N50 {n50:,}")
print(f"Режим                 : {'ТЕСТ ('+','.join(WORK_CHROMS)+')' if TEST_MODE else 'ПОЛНЫЙ ГЕНОМ'}")
print(f"Генов (AUGUSTUS, GFF) : {sum(1 for l in open(GFF) if l.split(chr(9))[2:3]==['gene']):,}")
print(f"Эпигенетич. генов     : {epi_table['Название гена'].nunique()} по {epi_table['Проверяемое семейство'].nunique()} семействам")
print(f"G-квадруплексов        : {len(g4_rows):,}")
for p in ["data/anno.gff","data/proteome.faa","g4.bed","zdna_zhunt.bed","epigenetic_genes.csv",
          "table1_structures_distribution.csv","table2_regions_with_structure.csv",
          "table1_vs_background.csv"]:
    print(("  OK  " if Path(p).exists() else "  --  ")+p)"""))

# ----- запись -----
for c in cells:
    if isinstance(c["source"], str):
        c["source"] = c["source"].splitlines(keepends=True)

nb = {"cells": cells,
      "metadata": {"kernelspec": {"display_name":"Python 3","language":"python","name":"python3"},
                   "language_info": {"name":"python"}},
      "nbformat": 4, "nbformat_minor": 5}
json.dump(nb, open("nigoni.ipynb","w"), ensure_ascii=False, indent=1)
print("written nigoni.ipynb with", len(cells), "cells")
