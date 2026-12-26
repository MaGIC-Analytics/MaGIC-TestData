#!/usr/bin/env python3
"""Write the whitelist, the input tables, the cell-filter file and the fixed columns of the
truth tables of the pbmc_tiny fixture (Python standard library only).

  derive_tables.py --work WORKDIR --fixture FIXTURE

Reads WORKDIR/barcodes_final.tsv and WORKDIR/transgene_spikes.tsv (written by
derive_reads.py) and the reads in FIXTURE/fastq/.
"""

import argparse
import gzip
import os

SAMPLES = ("PRJ043_S01", "PRJ043_S02")
LANES = (1, 2)

# STARsolo --soloCellFilter for this fixture: EmptyDrops_CR with its ten numbers scaled to
# about 200 cells and 1,800 background barcodes per sample (README.md says why).
CELL_FILTER = "EmptyDrops_CR 200 0.99 10 500 2000 25 0.01 2000 0.01 10000"

METADATA = (("PRJ043_S01", "control", "b1"), ("PRJ043_S02", "treated", "b1"))


def table(path):
    with open(path) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        return [dict(zip(head, l.rstrip("\n").split("\t"))) for l in fh if l.strip()]


def barcodes_in_reads(fix):
    out = set()
    for name in sorted(os.listdir(os.path.join(fix, "fastq"))):
        if "_R1_" not in name:
            continue
        with gzip.open(os.path.join(fix, "fastq", name), "rt") as fh:
            for i, line in enumerate(fh):
                if i % 4 == 1:
                    out.add(line[:16])
    return out


def write(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as fh:
        fh.write(text)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--work", required=True)
    ap.add_argument("--fixture", required=True)
    a = ap.parse_args()
    fix = a.fixture
    write(os.path.join(fix, "reference", "whitelist.txt"), "\n".join(sorted(barcodes_in_reads(fix))) + "\n")
    write(os.path.join(fix, "reference", "starsolo_cell_filter.txt"), CELL_FILTER + "\n")

    def rows(chem, modality):
        out = []
        for i, s in enumerate(SAMPLES, 1):
            for lane in LANES:
                r = [f"fastq/{s}_S{i}_L00{lane}_R{k}_001.fastq.gz" for k in (1, 2)]
                out.append(",".join([s, r[0], r[1], modality, chem]))
        return out
    head = "sample,fastq_1,fastq_2,modality,chemistry"
    write(os.path.join(fix, "input", "starsolo_10x_3p_v3.csv"), "\n".join([head] + rows("10x_3p_v3", "gex")) + "\n")
    write(os.path.join(fix, "input", "cellranger_auto.csv"), "\n".join([head] + rows("auto", "gex")) + "\n")
    write(os.path.join(fix, "input", "metadata.csv"),
          "sample,condition,batch\n" + "".join(",".join(r) + "\n" for r in METADATA))

    bars = table(os.path.join(a.work, "barcodes_final.tsv"))
    spikes = table(os.path.join(a.work, "transgene_spikes.tsv"))
    lines = ["barcode\tsample\trole\tclass"] + [
        "\t".join([r["barcode"], r["sample"], r["role"], r["class"]]) for r in bars]
    write(os.path.join(fix, "expected", "truth", "barcodes.tsv"), "\n".join(lines) + "\n")
    lines = ["barcode\tsample\ttransgene_umis\ttransgene_read_pairs"] + [
        "\t".join([r["barcode"], r["sample"], r["transgene_umis"], r["transgene_read_pairs"]]) for r in spikes]
    write(os.path.join(fix, "expected", "truth", "transgene.tsv"), "\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
