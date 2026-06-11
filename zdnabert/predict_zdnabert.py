#!/usr/bin/env python
"""
Запуск ZDNABERT (mitiau/Z-DNABERT, DNABERT 6-mer) по геному:
- последовательность преобразуется в 6-mer token id через base-4 кодирование;
- используется скользящее окно 512 токенов, шаг 512-16, батчи на GPU;
- per-position prob(class=Z) переводится в BED-участки через порог и scipy.ndimage.label.

Параметры соответствуют ZDNA-prediction.ipynb:
seq2kmer, split_seq, stitch, threshold, min_len.

Использование:
  predict_zdnabert.py <genome.fna> <model_dir> <out.bed> [chrom1 chrom2 ...]
Без списка хромосом обрабатывает все.
"""

import itertools
import sys

import numpy as np
import torch
from scipy import ndimage
from transformers import BertForTokenClassification, BertTokenizer

GENOME, MODEL_DIR, OUT_BED = sys.argv[1], sys.argv[2], sys.argv[3]
ONLY = set(sys.argv[4:]) if len(sys.argv) > 4 else None

K, WIN, PAD = 6, 512, 16
THRESH, MIN_LEN = 0.5, 10
BATCH = 128


def read_fasta(path):
    seqs, name, buf = {}, None, []
    for line in open(path):
        if line.startswith(">"):
            if name:
                seqs[name] = "".join(buf)
            name = line[1:].split()[0]
            buf = []
        else:
            buf.append(line.strip())
    if name:
        seqs[name] = "".join(buf)
    return seqs


print("loading model:", MODEL_DIR, flush=True)
tok = BertTokenizer.from_pretrained(MODEL_DIR)
model = BertForTokenClassification.from_pretrained(MODEL_DIR).cuda().eval()
vocab = tok.get_vocab()
UNK, PADID = tok.unk_token_id, tok.pad_token_id

# base-4 индекс 6-мера -> token id (порядок A,C,G,T = 0,1,2,3).
lookup = np.full(4**K, UNK, dtype=np.int64)
for idx, combo in enumerate(itertools.product("ACGT", repeat=K)):
    lookup[idx] = vocab.get("".join(combo), UNK)


def seq_to_kmer_ids(seq):
    code = np.frombuffer(seq.upper().encode("ascii", "replace"), dtype=np.uint8)
    b = np.full(code.shape[0], -1, dtype=np.int64)
    for ch, v in ((65, 0), (67, 1), (71, 2), (84, 3)):  # A C G T
        b[code == ch] = v
    n = code.shape[0] - K + 1
    if n <= 0:
        return np.empty(0, dtype=np.int64)
    idx = np.zeros(n, dtype=np.int64)
    valid = np.ones(n, dtype=bool)
    for j in range(K):
        bj = b[j : j + n]
        idx += np.where(bj >= 0, bj, 0) * (4 ** (K - 1 - j))
        valid &= bj >= 0
    return np.where(valid, lookup[idx], UNK)


@torch.no_grad()
def predict_chrom(seq):
    # реконструкция per-position вероятности накоплением по координате (усреднение перекрытий):
    # надёжно при любом размере последовательности, включая короткие скаффолды
    kids = seq_to_kmer_ids(seq)
    n = len(kids)
    if n == 0:
        return np.empty(0)
    full = np.zeros(n, dtype=np.float64)
    cov = np.zeros(n, dtype=np.float64)
    starts = list(range(0, n, WIN - PAD))
    for i in range(0, len(starts), BATCH):
        batch_starts = starts[i : i + BATCH]
        lens = [min(WIN, n - s) for s in batch_starts]
        m = max(lens)
        arr = np.full((len(batch_starts), m), PADID, dtype=np.int64)
        mask = np.zeros((len(batch_starts), m), dtype=np.int64)
        for j, (s, L) in enumerate(zip(batch_starts, lens)):
            arr[j, :L] = kids[s : s + L]
            mask[j, :L] = 1
        logits = model(
            torch.from_numpy(arr).cuda(), attention_mask=torch.from_numpy(mask).cuda()
        ).logits
        p = torch.softmax(logits, dim=-1)[:, :, 1].float().cpu().numpy()
        for j, (s, L) in enumerate(zip(batch_starts, lens)):
            full[s : s + L] += p[j, :L]
            cov[s : s + L] += 1
    cov[cov == 0] = 1
    return full / cov


genome = read_fasta(GENOME)
chroms = [c for c in genome if (ONLY is None or c in ONLY)]
print("chromosomes:", chroms, flush=True)
nreg = 0
with open(OUT_BED, "w") as bed:
    for c in chroms:
        full = predict_chrom(genome[c])
        labeled, maxlab = ndimage.label(full > THRESH)
        cnt = 0
        for lab in range(1, maxlab + 1):
            cand = np.where(labeled == lab)[0]
            if cand.shape[0] > MIN_LEN:
                s, e = int(cand[0]), int(cand[-1]) + K
                bed.write(f"{c}\t{s}\t{e}\tZB_{nreg:06d}\t{cand.shape[0]}\t+\n")
                nreg += 1
                cnt += 1
        print(
            f"  {c}: участков ZDNABERT = {cnt:,}  (len={len(genome[c]):,})", flush=True
        )
print(f"ИТОГО участков ZDNABERT: {nreg:,} -> {OUT_BED}", flush=True)
