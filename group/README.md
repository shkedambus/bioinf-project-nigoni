# Вклад *Caenorhabditis nigoni* в групповую часть

Файлы и данные от *C. nigoni* (`GCA_027920645.1`) для трёх пунктов групповой части.
Все последовательности помечены тегом `_Cnigoni`, чтобы их можно было слить с
последовательностями других участников.

---

## Пункт 1. CTCF и когезин

Искали ортологи так: референсные белки человека из UniProt прогнали `blastp` против
протеома *C. nigoni* (`makeblastdb` + `blastp`, e-value ≤ 1e-5).

| Белок (референс) | Хит в *C. nigoni* | %id | E-value | Вывод |
|---|---|---|---|---|
| SMC1A (Q14683) | `CP115864_1_g1807` | 42 % | 0.0 | когезин есть |
| SMC3 (Q9UQE7) | `CP115866_1_g1614` | 41 % | 0.0 | когезин есть |
| RAD21/SCC1 (O60216) | `CP115869_1_g3839` | 31 % | 3e-68 | когезин есть |
| STAG/SCC3 (Q8N3U4) | `CP115868_1_g3049` | 36 % | 0.0 | когезин есть |
| CTCF (P49711) | `CP115867_1_g4691` | 29 % | 3e-33 (только zinc-fingers, частично) | ортолога нет |

Коровый комплекс когезина (SMC1/SMC3/RAD21/STAG) на месте полностью. А вот CTCF нет:
единственный хит покрывает лишь массив цинковых пальцев C2H2 и ортологом не является.
Это ровно то, чего ждёшь — CTCF у нематод потерян (Heger et al., PNAS 2012).
Белки-ортологи лежат в `cnigoni_cohesin_ctcf.faa`.

## Пункт 2. Дерево белков (группа выбрала когезин)

Раз CTCF у нематод нет, для общего дерева берём субъединицы когезина: они есть у всех
эукариот и хорошо консервативны, так что ортологи найдутся у каждого организма группы.

- Последовательности *C. nigoni*: [`out/cohesin.proteins.faa`](out/cohesin.proteins.faa)
  (SMC1, SMC3, RAD21, STAG — по одному белку, заголовки вида `>SMC1_Cnigoni`).

## Пункт 3. Гены с G-квадруплексами в промоторе

Кандидаты от *C. nigoni* — эпигенетические гены, у которых в промоторе (1000 bp до TSS)
нашёлся G4:

| Ген | Семейство | label |
|---|---|---|
| `CP115869_1_g4586` | SET | SET |
| `CP115867_1_g2887` | JmjC | JmjC_g2887 |
| `CP115869_1_g4749` | JmjC | JmjC_g4749 |
| `CP115865_1_g1189` | Bromodomain | Bromodomain |
| `CP115867_1_g1402` | Acetyltransf | Acetyltransf |

- G4-мотивы для выравнивания: [`out/g4_promoter.g4_motifs.faa`](out/g4_promoter.g4_motifs.faa) (11 шт.)
- Промоторы этих генов: [`out/g4_promoter.promoters.fna`](out/g4_promoter.promoters.fna)

## Пункт 4. Гены с Z-ДНК в промоторе

Здесь удачно совпало: у промоторов когезиновых SMC1 и RAD21 есть Z-ДНК — то есть те же
гены, что и в дереве белков. Плюс эпигенетические гены с Z-ДНК (`candidates_zdna_promoter.tsv`).

- Промоторы для выравнивания: [`out/zdna_promoter.promoters.fna`](out/zdna_promoter.promoters.fna)
- Сами Z-ДНК-сегменты: [`out/zdna_promoter.zdna_motifs.faa`](out/zdna_promoter.zdna_motifs.faa)

Полный список именованных генов (когезин + эпигенетика) со структурами в промоторе —
[`named_genes_with_promoter_structures.tsv`](named_genes_with_promoter_structures.tsv)
(66 генов). Полные списки всех генов: `genes_g4_promoter.bed` (976) и
`genes_zdna_promoter.bed` (4605).

---

## Как собрать общие выравнивания и деревья (когда придут данные группы)

Если будете заново извлекать последовательности из генома (`extract_for_group.py`), сначала
распакуйте его: `gunzip -k data/genome.fna.gz`. Дальше каждый участник присылает свои файлы
с тегом своего вида; объединяем по каждому гену и строим выравнивание, потом дерево.

```bash
# --- ДЕРЕВО БЕЛКОВ (на примере SMC1; так же SMC3, RAD21, STAG) ---
# 1) собрать ортологи SMC1 от всех организмов в один файл:
cat */SMC1*.faa > SMC1.all.faa            # или вручную из out/*.proteins.faa
# 2) выравнивание:
mafft --auto SMC1.all.faa > SMC1.aln.faa
# 3) дерево (любой из вариантов):
FastTree SMC1.aln.faa > SMC1.nwk                       # быстро
iqtree2 -s SMC1.aln.faa -m MFP -bb 1000 -nt AUTO       # с бутстрепом

# --- ВЫРАВНИВАНИЕ G-КВАДРУПЛЕКСОВ ---
cat */g4_promoter.g4_motifs.faa > g4.all.faa
mafft --auto g4.all.faa > g4.aln.faa      # смотрим вариации в петлях / числе G-трактов

# --- ВЫРАВНИВАНИЕ ПРОМОТОРОВ с Z-ДНК ---
cat */zdna_promoter.promoters.fna > zdna_prom.all.fna
mafft --auto zdna_prom.all.fna > zdna_prom.aln.fna
```

> По заданию внутри группы для каждого пункта должны быть одни и те же гены-ортологи.
> Сначала группа согласует список генов, затем каждый участник переизвлекает свои
> последовательности тем же скриптом:
> ```bash
> python3 extract_for_group.py <свои_gene_id>.tsv --prefix <набор>
> ```

## Файлы в этой директории

| Файл | Содержимое |
|---|---|
| `extract_for_group.py` | извлечение белков/промоторов/мотивов по списку gene_id |
| `cnigoni_cohesin_ctcf.faa` | белки когезина + кандидат CTCF (для blast-проверки) |
| `candidates_*.tsv` | списки генов-кандидатов (cohesin / G4 / Z-ДНК) |
| `out/*.proteins.faa` | белки для дерева |
| `out/*.promoters.fna` | промоторы (1000 bp до TSS) |
| `out/*.g4_motifs.faa`, `out/*.zdna_motifs.faa` | вторичные структуры в промоторах |
| `named_genes_with_promoter_structures.tsv` | когезин + эпигенетика со структурами в промоторе |
| `genes_g4_promoter.bed`, `genes_zdna_promoter.bed` | полные списки генов со структурой в промоторе |
