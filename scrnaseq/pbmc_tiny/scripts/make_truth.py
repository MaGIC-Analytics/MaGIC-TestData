#!/usr/bin/env python3
"""Write the truth tables of the pbmc_tiny fixture (Python standard library only).

  make_truth.py --expected DIR [--barcodes TSV] [--spikes TSV]

The fixed columns (sample, role, class; the transgene molecules spiked into each cell) come
from --barcodes and --spikes, by default from the committed truth tables themselves. The
counted columns are read from the STARsolo output in DIR/<sample>/Solo.out:

  truth/barcodes.tsv   barcode, sample, role (cell or background), class (T, B, monocyte,
                       NK; background), umis (GeneFull_Ex50pAS, raw), called (in
                       GeneFull_Ex50pAS/filtered), transgene_umis (spiked)
  truth/transgene.tsv  barcode, sample, transgene_umis (spiked), transgene_read_pairs
                       (spiked), starsolo_umis (uvGFP in GeneFull_Ex50pAS, raw)
"""

import argparse
import os

HERE = os.path.dirname(os.path.abspath(__file__))
FIXTURE = os.path.dirname(HERE)
TRANSGENE = "uvGFP"


def table(path):
    with open(path) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        return [dict(zip(head, l.rstrip("\n").split("\t"))) for l in fh if l.strip()]


def raw_counts(solo):
    d = os.path.join(solo, "GeneFull_Ex50pAS", "raw")
    feats = [l.split("\t")[0] for l in open(os.path.join(d, "features.tsv"))]
    bcs = [l.strip() for l in open(os.path.join(d, "barcodes.tsv"))]
    tot, tg = {}, {}
    with open(os.path.join(d, "matrix.mtx")) as fh:
        line = fh.readline()
        while line.startswith("%"):
            line = fh.readline()
        for line in fh:
            g, c, v = line.split()
            bc = bcs[int(c) - 1]
            tot[bc] = tot.get(bc, 0) + int(v)
            if feats[int(g) - 1] == TRANSGENE:
                tg[bc] = int(v)
    called = {l.strip() for l in open(os.path.join(solo, "GeneFull_Ex50pAS", "filtered", "barcodes.tsv"))}
    return tot, tg, called


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--expected", required=True)
    ap.add_argument("--barcodes", default=os.path.join(FIXTURE, "expected", "truth", "barcodes.tsv"))
    ap.add_argument("--spikes", default=os.path.join(FIXTURE, "expected", "truth", "transgene.tsv"))
    a = ap.parse_args()
    bars = table(a.barcodes)
    spikes = table(a.spikes)
    counts = {}
    for s in sorted({r["sample"] for r in bars}):
        counts[s] = raw_counts(os.path.join(a.expected, s, "Solo.out"))
    spiked = {r["barcode"]: r for r in spikes}
    out = os.path.join(a.expected, "truth")
    os.makedirs(out, exist_ok=True)
    rows = ["barcode\tsample\trole\tclass\tumis\tcalled\ttransgene_umis"]
    order = {"cell": 0, "background": 1}
    for r in sorted(bars, key=lambda r: (r["sample"], order[r["role"]], r["barcode"])):
        tot, _, called = counts[r["sample"]]
        tg = spiked[r["barcode"]]["transgene_umis"] if r["barcode"] in spiked else "0"
        rows.append("\t".join([r["barcode"], r["sample"], r["role"], r["class"],
                               str(tot.get(r["barcode"], 0)),
                               "yes" if r["barcode"] in called else "no", tg]))
    with open(os.path.join(out, "barcodes.tsv"), "w") as fh:
        fh.write("\n".join(rows) + "\n")
    rows = ["barcode\tsample\ttransgene_umis\ttransgene_read_pairs\tstarsolo_umis"]
    for r in sorted(spikes, key=lambda r: (r["sample"], r["barcode"])):
        _, tg, _ = counts[r["sample"]]
        rows.append("\t".join([r["barcode"], r["sample"], r["transgene_umis"],
                               r["transgene_read_pairs"], str(tg.get(r["barcode"], 0))]))
    with open(os.path.join(out, "transgene.tsv"), "w") as fh:
        fh.write("\n".join(rows) + "\n")


if __name__ == "__main__":
    main()
