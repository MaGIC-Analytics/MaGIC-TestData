#!/usr/bin/env python3
"""Synthetic transgene `uvGFP` of the pbmc_tiny fixture (Python standard library only).

The sequence is synthetic: seeded random bases (seed 42), GC between 48% and 52%, no
homopolymer run above five. It is not the gene of the GFPuv protein. A random sequence of
this length shares a few 20-mers with the human genome by chance, so candidates are drawn
in a fixed order and the first one none of whose 20-mers (either strand) occurs in GRCh38
is kept.

  derive_transgene.py candidates --out DIR        candidates.tsv and kmers.txt (both strands)
  derive_transgene.py pick --out DIR --hits HITS  the first candidate without a hit; writes
                                                   uvGFP.fa and uvGFP.gtf into DIR
  derive_transgene.py kmers --fasta uvGFP.fa      20-mers of one sequence, both strands

HITS is the list of 20-mers found in the genome, one per line (any leading count ignored).
"""

import argparse
import itertools
import os
import random
import sys

SEED = 42
NAME = "uvGFP"
LENGTH = 720
MAX_RUN = 5
GC_RANGE = (0.48, 0.52)
CANDIDATES = 200
K = 20
LINE = 60
COMP = str.maketrans("ACGT", "TGCA")


def candidate(i):
    rng = random.Random(f"{SEED}:transgene:{i}")
    while True:
        seq = []
        while len(seq) < LENGTH:
            b = rng.choice("ACGT")
            if len(seq) >= MAX_RUN and all(x == b for x in seq[-MAX_RUN:]):
                continue
            seq.append(b)
        s = "".join(seq)
        gc = (s.count("G") + s.count("C")) / LENGTH
        if GC_RANGE[0] <= gc <= GC_RANGE[1]:
            return s


def kmers(seq):
    out = set()
    for s in (seq, seq.translate(COMP)[::-1]):
        out.update(s[i:i + K] for i in range(len(s) - K + 1))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["candidates", "pick", "kmers"])
    ap.add_argument("--out")
    ap.add_argument("--hits")
    ap.add_argument("--fasta")
    a = ap.parse_args()
    if a.mode == "kmers":
        seq = "".join(l.strip() for l in open(a.fasta) if not l.startswith(">"))
        sys.stdout.write("\n".join(sorted(kmers(seq))) + "\n")
        return
    os.makedirs(a.out, exist_ok=True)
    if a.mode == "candidates":
        allk = set()
        with open(os.path.join(a.out, "candidates.tsv"), "w") as fh:
            for i in range(CANDIDATES):
                s = candidate(i)
                fh.write(f"{i}\t{s}\n")
                allk |= kmers(s)
        with open(os.path.join(a.out, "kmers.txt"), "w") as fh:
            fh.write("\n".join(sorted(allk)) + "\n")
        return
    hits = {l.split()[-1] for l in open(a.hits) if l.strip()}
    for line in open(os.path.join(a.out, "candidates.tsv")):
        i, s = line.split()
        if not kmers(s) & hits:
            break
    else:
        sys.exit("no candidate is free of genome 20-mers")
    run = max(len(list(g)) for _, g in itertools.groupby(s))
    gc = (s.count("G") + s.count("C")) / LENGTH
    with open(os.path.join(a.out, f"{NAME}.fa"), "w") as fh:
        fh.write(f">{NAME}\n" + "\n".join(s[j:j + LINE] for j in range(0, LENGTH, LINE)) + "\n")
    g = f'gene_id "{NAME}"; gene_name "{NAME}"; gene_type "protein_coding";'
    t = (f'gene_id "{NAME}"; transcript_id "{NAME}-T1"; gene_type "protein_coding"; '
         f'gene_name "{NAME}"; transcript_type "protein_coding"; transcript_name "{NAME}-T1";')
    with open(os.path.join(a.out, f"{NAME}.gtf"), "w") as fh:
        fh.write(f"{NAME}\tsynthetic\tgene\t1\t{LENGTH}\t.\t+\t.\t{g}\n")
        fh.write(f"{NAME}\tsynthetic\ttranscript\t1\t{LENGTH}\t.\t+\t.\t{t}\n")
        fh.write(f"{NAME}\tsynthetic\texon\t1\t{LENGTH}\t.\t+\t.\t{t} exon_number 1;\n")
    print(f"candidate\t{i}\nlength\t{LENGTH}\tgc\t{gc:.4f}\tlongest_run\t{run}")


if __name__ == "__main__":
    main()
