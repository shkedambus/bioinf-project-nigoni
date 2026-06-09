#!/usr/bin/env python3
"""Извлекает вклад C. nigoni для групповой части по списку генов.

Вход : TSV «<gene_id>\\t<label>» (label — понятное имя, напр. SMC1 / SET_g4586).
Выход (в out_dir):
  <prefix>.proteins.faa   — белки (самый длинный транскрипт), заголовки >label_Cnigoni
  <prefix>.promoters.fna  — промоторы (1000 bp до TSS, с учётом цепи)
  <prefix>.g4_motifs.faa  — G-квадруплексы, попавшие в эти промоторы
  <prefix>.zdna_motifs.faa— Z-ДНК-участки, попавшие в эти промоторы

Запуск:
  python3 extract_for_group.py genes.tsv --prefix cohesin
Файлы данных берутся из родительской директории проекта (../).
"""
import argparse, subprocess, sys, os
from pathlib import Path

ROOT   = Path(__file__).resolve().parent.parent      # .../bioinf
GENOME = ROOT/"data/genome.fna"
GFF    = ROOT/"data/anno.gff"
PROT   = ROOT/"data/proteome.faa"
G4     = ROOT/"g4.bed"
ZDNA   = ROOT/"zdna_zhunt.bed"
SPECIES = "Cnigoni"

def parse_attrs(s): return dict(kv.split("=",1) for kv in s.split(";") if "=" in kv)

def read_fasta(path):
    seqs, name, buf = {}, None, []
    for line in open(path):
        if line.startswith(">"):
            if name: seqs[name] = "".join(buf)
            name = line[1:].split()[0]; buf = []
        else: buf.append(line.strip())
    if name: seqs[name] = "".join(buf)
    return seqs

def load_genes():
    """gene_id -> (chrom, start0, end, strand); transcripts per gene."""
    coords, tx = {}, {}
    for line in open(GFF):
        if line.startswith("#"): continue
        c = line.rstrip("\n").split("\t")
        if len(c) < 9: continue
        a = parse_attrs(c[8])
        if c[2] == "gene":
            coords[a.get("ID")] = (c[0], int(c[3])-1, int(c[4]), c[6])
        elif c[2] in ("transcript","mRNA"):
            tx.setdefault(a.get("Parent"), []).append(a.get("ID"))
    return coords, tx

def chrom_sizes():
    s = {}
    for l in open(ROOT/"data/genome.sizes"):
        k,v = l.split(); s[k]=int(v)
    return s

def getfasta(bed_lines, strand=False):
    """bed_lines: list of '\t'-joined BED6; вернёт dict name->seq через bedtools getfasta -name."""
    if not bed_lines: return {}
    tmp = ROOT/"group/_tmp.bed"
    tmp.write_text("\n".join(bed_lines)+"\n")
    cmd = ["bedtools","getfasta","-fi",str(GENOME),"-bed",str(tmp),"-nameOnly"]
    if strand: cmd.append("-s")
    out = subprocess.run(cmd, capture_output=True, text=True).stdout
    tmp.unlink(missing_ok=True)
    res, name = {}, None
    for line in out.splitlines():
        if line.startswith(">"): name=line[1:].split("(")[0]; res[name]=""
        else: res[name]+=line.strip().upper()   # снимаем soft-masking (нижний регистр)
    return res

def bed_intersect(prom_bed_line, struct_bed):
    """Вернёт строки struct_bed, пересекающие данный промотор."""
    tmp = ROOT/"group/_prom.bed"; tmp.write_text(prom_bed_line+"\n")
    out = subprocess.run(["bedtools","intersect","-u","-a",str(struct_bed),"-b",str(tmp)],
                         capture_output=True, text=True).stdout
    tmp.unlink(missing_ok=True)
    return [l for l in out.splitlines() if l.strip()]

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("genes_tsv")
    ap.add_argument("--prefix", default="genes")
    ap.add_argument("--out", default=str(ROOT/"group/out"))
    args = ap.parse_args()
    out = Path(args.out); out.mkdir(parents=True, exist_ok=True)

    coords, tx = load_genes()
    sizes = chrom_sizes()
    proteome = read_fasta(PROT)

    items = []
    for line in open(args.genes_tsv):
        line=line.strip()
        if not line or line.startswith("#"): continue
        gid, label = (line.split("\t")+[None])[:2]
        label = label or gid
        items.append((gid, label))

    prot_recs, prom_recs, g4_recs, z_recs = [], [], [], []
    for gid, label in items:
        if gid not in coords:
            print(f"  ! ген не найден: {gid}", file=sys.stderr); continue
        chrom, s, e, strand = coords[gid]
        # белок: самый длинный транскрипт
        cand = [t for t in tx.get(gid, []) if t in proteome] or \
               [k for k in proteome if k.startswith(gid+".t")]
        if cand:
            best = max(cand, key=lambda t: len(proteome[t]))
            prot_recs.append(f">{label}_{SPECIES} {gid}|{best}\n{proteome[best]}")
        # промотор 1000 bp до TSS
        if strand=="+": ps,pe = s-1000, s
        else:           ps,pe = e, e+1000
        ps=max(0,ps); pe=min(pe, sizes.get(chrom,pe))
        prom_line = f"{chrom}\t{ps}\t{pe}\t{label}_{SPECIES}_prom\t0\t{strand}"
        seqd = getfasta([prom_line], strand=True)
        for n,sq in seqd.items(): prom_recs.append(f">{n}\n{sq}")
        # структуры в этом промоторе
        for tag, sb, recs in (("G4", G4, g4_recs), ("Zdna", ZDNA, z_recs)):
            hits = bed_intersect(prom_line, sb)
            for i,h in enumerate(hits,1):
                c=h.split("\t"); st = c[5] if len(c)>5 else "+"
                bl=f"{c[0]}\t{c[1]}\t{c[2]}\t{label}_{SPECIES}_{tag}{i}\t0\t{st}"
                sd=getfasta([bl], strand=True)
                for n,sq in sd.items(): recs.append(f">{n}\n{sq}")

    def dump(path, recs):
        Path(path).write_text("\n".join(recs)+"\n" if recs else "")
        print(f"  {path}  ({len(recs)} записей)")
    print(f"[{args.prefix}] извлечено для {len(items)} генов:")
    dump(out/f"{args.prefix}.proteins.faa",  prot_recs)
    dump(out/f"{args.prefix}.promoters.fna", prom_recs)
    dump(out/f"{args.prefix}.g4_motifs.faa", g4_recs)
    dump(out/f"{args.prefix}.zdna_motifs.faa", z_recs)

if __name__ == "__main__":
    main()
