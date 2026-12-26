#!/usr/bin/env python3
"""Check the pbmc_tiny fixture (Python standard library only).

Usage: python3 -B scripts/check_fixture.py [--fixture DIR] [--sam FILE ...] [--inventory]

1. Inventory: every file under the fixture folder (README.md aside) is listed in the
   "Inventory" table of README.md with its size in bytes and its sha256, and every listed
   file exists. --inventory prints the table rows for the current files instead.
2. FASTQ: every file is gzipped FASTQ with four-line records, read 1 of 28 bases (16-base
   barcode, 12-base UMI), sequence and quality of equal length, bases A, C, G, T or N;
   read 1 and read 2 of a lane hold the same read names in the same order.
3. Samples: the two samples share no barcode; the whitelist is sorted, one column, and
   equals the set of barcodes present in the reads; every barcode in the reads is listed
   in the truth table under its own sample.
4. Tables: every path in input/ exists; the transgene has counts in the spiked cells of
   the truth table and in no other barcode of expected/.
5. Sizes: no file above 10 MB; the folder at most 20 MB.
6. No absolute path and no host name inside any data file (gzipped files are read
   unpacked); no home folder inside the scripts and README.md.
7. With --sam (STAR alignments as text, from scripts/rebuild_expected.sh with KEEP_BAM=1):
   no alignment spans two slices of reference/slices.tsv.

Exits 1 on any failure.
"""

import argparse
import csv
import gzip
import hashlib
import os
import re
import socket
import sys
from pathlib import Path

FIXTURE = Path(__file__).resolve().parent.parent
SAMPLES = ("PRJ043_S01", "PRJ043_S02")
MAX_FILE = 10 * 1024 * 1024
MAX_FOLDER = 20 * 1024 * 1024
CB_LEN, UMI_LEN = 16, 12
TRANSGENE = "uvGFP"
BASES = set("ACGTN")
PATH_RE = re.compile(r"(?<![A-Za-z0-9_.])(/(home|Users|tmp|mnt|media|scratch|work|fixture|data|opt|srv|var|root|projects?)/|[A-Za-z]:\\)")

HOME_RE = re.compile(r"/(home|Users)/[A-Za-z0-9_.-]+")

failures = []


def fail(msg):
    failures.append(msg)
    print(f"FAIL {msg}")


def files(fix):
    return sorted(p for p in fix.rglob("*") if p.is_file() and "__pycache__" not in p.parts)


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def inventory(fix, print_rows):
    rows = {}
    readme = fix / "README.md"
    text = readme.read_text() if readme.exists() else ""
    sect = text.split("## Inventory", 1)
    if len(sect) == 2:
        for line in sect[1].splitlines():
            m = re.match(r"\|\s*`([^`]+)`\s*\|\s*([\d,]+)\s*\|\s*`([0-9a-f]{64})`\s*\|", line)
            if m:
                rows[m.group(1)] = (int(m.group(2).replace(",", "")), m.group(3))
    present = [p for p in files(fix) if p.name != "README.md" or p.parent != fix]
    if print_rows:
        for p in present:
            rel = p.relative_to(fix).as_posix()
            print(f"| `{rel}` | {p.stat().st_size:,} | `{sha256(p)}` |")
        return
    for p in present:
        rel = p.relative_to(fix).as_posix()
        if rel not in rows:
            fail(f"inventory: {rel} is not listed")
            continue
        size, digest = rows.pop(rel)
        if p.stat().st_size != size:
            fail(f"inventory: {rel} has {p.stat().st_size} bytes, listed {size}")
        if sha256(p) != digest:
            fail(f"inventory: {rel} sha256 differs")
    for rel in rows:
        fail(f"inventory: {rel} is listed but missing")


def fastq(path):
    with gzip.open(path, "rt") as fh:
        n = 0
        while True:
            rec = [fh.readline() for _ in range(4)]
            if not rec[0]:
                return
            n += 1
            if not all(r.endswith("\n") for r in rec) or not rec[0].startswith("@") or not rec[2].startswith("+"):
                raise ValueError(f"record {n} is not a FASTQ record")
            seq, qual = rec[1].rstrip("\n"), rec[3].rstrip("\n")
            if len(seq) != len(qual) or not seq or not set(seq) <= BASES:
                raise ValueError(f"record {n}: bad sequence or quality")
            yield rec[0][1:].split()[0], seq


def check_reads(fix):
    barcodes = {s: set() for s in SAMPLES}
    pairs = {}
    for r1 in sorted((fix / "fastq").glob("*_R1_001.fastq.gz")):
        r2 = r1.with_name(r1.name.replace("_R1_001", "_R2_001"))
        sample = next((s for s in SAMPLES if r1.name.startswith(s + "_")), None)
        if sample is None or not r2.exists():
            fail(f"fastq: {r1.name} has no sample or no read 2")
            continue
        n = 0
        try:
            it2 = fastq(r2)
            for (n1, s1) in fastq(r1):
                n2, _ = next(it2, (None, None))
                if n1 != n2:
                    raise ValueError(f"read names differ: {n1} / {n2}")
                if len(s1) != CB_LEN + UMI_LEN:
                    raise ValueError(f"read 1 of {n1} has {len(s1)} bases")
                barcodes[sample].add(s1[:CB_LEN])
                n += 1
            if next(it2, None) is not None:
                raise ValueError("read 2 has more records than read 1")
        except (ValueError, OSError, EOFError) as e:
            fail(f"fastq: {r1.name}: {e}")
        pairs[r1.name] = n
    shared = barcodes[SAMPLES[0]] & barcodes[SAMPLES[1]]
    if shared:
        fail(f"samples share {len(shared)} barcode(s), e.g. {sorted(shared)[0]}")
    wl = (fix / "reference" / "whitelist.txt").read_text().splitlines()
    if wl != sorted(set(wl)) or any(len(b) != CB_LEN or not set(b) <= set("ACGT") for b in wl):
        fail("whitelist: not a sorted, unique, one-column list of 16-base barcodes")
    present = barcodes[SAMPLES[0]] | barcodes[SAMPLES[1]]
    if set(wl) != present:
        fail(f"whitelist: {len(set(wl) - present)} listed but absent, {len(present - set(wl))} present but not listed")
    truth = fix / "expected" / "truth" / "barcodes.tsv"
    if truth.exists():
        rows = list(csv.DictReader(open(truth), delimiter="\t"))
        owner = {r["barcode"]: r["sample"] for r in rows}
        for s in SAMPLES:
            bad = [b for b in barcodes[s] if owner.get(b) != s]
            if bad:
                fail(f"truth: {len(bad)} barcode(s) of {s} not listed under {s}")
    return pairs, barcodes


def check_tables(fix):
    for t in sorted((fix / "input").glob("*.csv")):
        for row in csv.DictReader(open(t)):
            for col in ("fastq_1", "fastq_2"):
                if col in row and not (fix / row[col]).exists():
                    fail(f"{t.name}: {row[col]} does not exist")
    truth = fix / "expected" / "truth"
    if not truth.exists():
        fail("expected/truth is missing")
        return
    for s in SAMPLES:
        d = fix / "expected" / s / "Solo.out" / "GeneFull_Ex50pAS" / "raw"
        if not d.exists():
            fail(f"expected: {d.relative_to(fix)} is missing")
            continue
        feats = [l.split("\t")[0] for l in open(d / "features.tsv")]
        bcs = [l.strip() for l in open(d / "barcodes.tsv")]
        tg = feats.index(TRANSGENE) + 1 if TRANSGENE in feats else None
        if tg is None:
            fail(f"expected: {TRANSGENE} is not a feature of {s}")
            continue
        with_tg = set()
        with open(d / "matrix.mtx") as fh:
            line = fh.readline()
            while line.startswith("%"):
                line = fh.readline()         # the last line read is the size line
            for line in fh:
                f = line.split()
                if int(f[0]) == tg and int(f[2]) > 0:
                    with_tg.add(bcs[int(f[1]) - 1])
        mine = {r["barcode"] for r in csv.DictReader(open(truth / "transgene.tsv"), delimiter="\t")
                if r["sample"] == s and int(r["transgene_umis"]) > 0}
        if with_tg != mine:
            fail(f"expected: {TRANSGENE} counted in {len(with_tg)} barcodes of {s}, spiked in {len(mine)}")


def check_sizes(fix):
    total = 0
    for p in files(fix):
        size = p.stat().st_size
        total += size
        if size > MAX_FILE:
            fail(f"size: {p.relative_to(fix)} has {size} bytes")
    if total > MAX_FOLDER:
        fail(f"size: the folder has {total} bytes")
    return total


def check_paths(fix):
    hosts = {h for h in {socket.gethostname(), socket.getfqdn()} if h and h != "localhost"}
    host_re = [re.compile(rf"(?<![A-Za-z0-9_.-]){re.escape(h)}(?![A-Za-z0-9_-])") for h in hosts]
    for p in files(fix):
        data = gzip.open(p).read() if p.suffix == ".gz" else p.read_bytes()
        text = data.decode("utf-8", "replace")
        rel = p.relative_to(fix)
        if p.suffix in (".py", ".sh") or p.name == "README.md":
            # Scripts and the README name container paths (/work, /fixture) on purpose; a
            # home folder is never named, and a host name is not checked in code, where a
            # short one (for example "main") is an ordinary word.
            m = HOME_RE.search(text)
            if m:
                fail(f"paths: {rel} names a home folder near {text[max(0, m.start() - 20):m.end() + 20]!r}")
            continue
        m = PATH_RE.search(text)
        if m:
            fail(f"paths: {rel} holds an absolute path near {text[max(0, m.start() - 20):m.end() + 20]!r}")
        for r in host_re:
            if r.search(text):
                fail(f"paths: {rel} holds the host name")


def check_sam(fix, sams):
    slices = {}
    for r in csv.DictReader(open(fix / "reference" / "slices.tsv"), delimiter="\t"):
        slices.setdefault(r["contig"], []).append((int(r["contig_start"]), int(r["contig_end"])))
    for sam in sams:
        bad = n = 0
        with open(sam) as fh:
            for line in fh:
                if line.startswith("@"):
                    continue
                f = line.split("\t", 6)
                if int(f[1]) & 4 or f[2] not in slices:
                    continue
                pos, length = int(f[3]), sum(int(x) for x, op in re.findall(r"(\d+)([MDN=X])", f[5]))
                end = pos + length - 1
                n += 1
                if not any(s <= pos and end <= e for s, e in slices[f[2]]):
                    bad += 1
        print(f"alignments in {Path(sam).name}: {n}, spanning two slices: {bad}")
        if bad:
            fail(f"{Path(sam).name}: {bad} alignment(s) span two slices")


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--fixture", type=Path, default=FIXTURE)
    ap.add_argument("--sam", nargs="*", default=[])
    ap.add_argument("--inventory", action="store_true", help="print the inventory rows and exit")
    a = ap.parse_args()
    fix = a.fixture.resolve()
    if a.inventory:
        inventory(fix, True)
        return
    inventory(fix, False)
    pairs, barcodes = check_reads(fix)
    check_tables(fix)
    total = check_sizes(fix)
    check_paths(fix)
    check_sam(fix, a.sam)
    for name, n in sorted(pairs.items()):
        print(f"{name}: {n} read pairs")
    for s in SAMPLES:
        print(f"{s}: {len(barcodes[s])} barcodes")
    print(f"folder: {total} bytes")
    if failures:
        print(f"{len(failures)} check(s) failed")
        sys.exit(1)
    print("all checks passed")


if __name__ == "__main__":
    main()
