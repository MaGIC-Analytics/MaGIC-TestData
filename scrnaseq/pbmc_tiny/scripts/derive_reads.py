#!/usr/bin/env python3
"""Choose the cells of the pbmc_tiny fixture and write its reads (standard library only).

Three steps, each reading what the one before wrote into the work folder:

  select   count molecules per barcode from the alignments of the full dataset to the
           mini genome, classify the cells that STARsolo called, choose two disjoint sets
           of cells and two disjoint sets of background candidates
  plan     read the alignments of the chosen barcodes again and decide which read pairs
           are kept (class thinning, duplicate thinning); keep the background candidates
           that still have 1 to 5 molecules
  write    stream the delivered FASTQ files and write the kept pairs in their own lane, a
           seeded share of unmapped pairs of the same barcodes, and the transgene reads

The alignments are STAR's text output (`samtools view`) with the tags NH, nM, CR, UR, CB,
UB and GX. A read counts as mapped into the mini genome when its primary alignment has at
most MAX_MISMATCHES mismatches and every alignment of it lies inside one slice. Reads with
more mismatches are mostly reads of other loci (repeats, paralogues) forced onto the few
loci of the mini genome; they are not kept. Only reads whose raw barcode equals a chosen
barcode are kept.

Every random choice is a function of SEED and of a name (a barcode, a UMI, a read name),
so the result does not depend on the order in which records are read.
"""

import argparse
import collections
import gzip
import hashlib
import json
import os
import random
import statistics
import sys

SEED = 42
SAMPLES = ("PRJ043_S01", "PRJ043_S02")
MAX_MISMATCHES = 2

# Cells per sample and class. The two mixes differ on purpose.
CELLS = {
    "PRJ043_S01": {"T": 100, "monocyte": 50, "B": 25, "NK": 25},
    "PRJ043_S02": {"T": 70, "monocyte": 75, "B": 30, "NK": 25},
}
MIN_CELL_UMIS = 600          # a chosen cell has at least this many molecules (full data)
BACKGROUND = {"PRJ043_S01": 1800, "PRJ043_S02": 1800}
BACKGROUND_UMIS = (1, 5)

# Marker genes of each class (mini-genome symbols).
MARKERS = {
    "T": ("CD3D", "CD3E", "IL7R"),
    "B": ("MS4A1", "CD79A"),
    "monocyte": ("LYZ", "CD14"),
    "NK": ("NKG7", "GNLY"),
}
HB = ("HBB", "HBA1", "HBA2")
RIBO = ("RPS12", "RPS27", "RPS29", "RPL13", "RPL32", "RPL41")

# Thinning. A molecule is (raw barcode, raw UMI, gene or locus).
CLASS_KEEP = {"mito": 0.1, "ribo": 0.3, "malat1": 0.3, "other": 1.0}
DUP_SECOND_READ = 0.10       # share of molecules with two or more reads that keep a second
UNMAPPED_KEEP = 0.0005       # share of unmapped pairs of the chosen barcodes that are kept

# Transgene spike-in.
TRANSGENE = "uvGFP"
SPIKE_CELL_SHARE = 0.3
SPIKE_UMIS = (1, 12)
SPIKE_EXTRA_READ = 0.3       # share of spiked molecules that get a second read pair
SPIKE_WINDOW = 300           # read 2 starts in the last SPIKE_WINDOW + read-length bases


def h(*parts):
    """A number in [0, 1) from SEED and the given parts."""
    d = hashlib.sha256(":".join(map(str, (SEED,) + parts)).encode()).digest()
    return int.from_bytes(d[:8], "big") / 2 ** 64


def load_slices(path):
    sl = collections.defaultdict(list)
    with open(path) as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            sl[f[1]].append((int(f[2]), int(f[3])))
    return sl


def gene_table(gtf):
    """gene_id -> gene_name, and the spans of the genes of the thinned classes."""
    names, spans = {}, collections.defaultdict(list)
    with gzip.open(gtf, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t")
            if f[2] != "gene":
                continue
            gid = f[8].split('gene_id "')[1].split('"')[0]
            name = f[8].split('gene_name "')[1].split('"')[0] if 'gene_name "' in f[8] else gid
            names[gid] = name
            if f[0] == "chrM":
                continue
            if name in RIBO:
                spans[f[0]].append((int(f[3]), int(f[4]), "ribo"))
            elif name == "MALAT1":
                spans[f[0]].append((int(f[3]), int(f[4]), "malat1"))
    return names, spans


def ref_end(pos, cigar):
    n, num = 0, ""
    for ch in cigar:
        if ch.isdigit():
            num += ch
        else:
            if ch in "MDN=X":
                n += int(num)
            num = ""
    return pos + n - 1


def alignments(sam, slices, want=None):
    """Yield (name, primary record or None, inside) per read, grouped by read name across
    the whole file. `want` limits the reads to raw barcodes in that set."""
    reads = {}
    with open(sam) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            tags = {t[:2]: t[5:] for t in f[11:]}
            if want is not None and tags.get("CR") not in want:
                continue
            name, flag, contig, pos = f[0], int(f[1]), f[2], int(f[3])
            end = ref_end(pos, f[5])
            inside = any(s <= pos and end <= e for s, e in slices[contig])
            r = reads.setdefault(name, [None, True])
            if not inside:
                r[1] = False
            if not flag & 256:
                r[0] = (contig, pos, tags)
    return reads


def passes(r):
    prim, inside = r
    return prim is not None and inside and int(prim[2].get("nM", "99")) <= MAX_MISMATCHES


def classify(d):
    """Class by the largest marker count; None when the second class is within a factor of
    four or the best has fewer than three marker molecules. NK needs at most one CD3
    molecule per eight NK-marker molecules, because cytotoxic T cells carry NKG7 and GNLY
    as well."""
    score = {k: sum(d.get(g, 0) for g in gs) for k, gs in MARKERS.items()}
    if 8 * sum(d.get(g, 0) for g in ("CD3D", "CD3E")) > score["NK"]:
        score["NK"] = 0
    best = sorted(score, key=lambda k: (-score[k], k))
    if score[best[0]] < 3 or score[best[1]] * 4 > score[best[0]]:
        return None
    return best[0]


def read_barcodes(path):
    with open(path) as fh:
        return [l.strip() for l in fh if l.strip()]


def cmd_select(a):
    names, _ = gene_table(a.gtf)
    slices = load_slices(a.slices)
    cells = set(read_barcodes(os.path.join(a.solo, "GeneFull_Ex50pAS", "filtered", "barcodes.tsv")))
    # Primary alignments only, one pass; the plan step applies the exact rule.
    mol = collections.defaultdict(set)          # (barcode, gene) -> UMIs
    with open(a.sam) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if int(f[1]) & 256:
                continue
            tags = {t[:2]: t[5:] for t in f[11:]}
            cb, ub, gx = tags.get("CB", "-"), tags.get("UB", "-"), tags.get("GX", "-")
            if "-" in (cb, ub, gx) or cb != tags.get("CR") or int(tags.get("nM", "99")) > MAX_MISMATCHES:
                continue
            pos = int(f[3])
            end = ref_end(pos, f[5])
            if not any(s <= pos and end <= e for s, e in slices[f[2]]):
                continue
            mol[(cb, names.get(gx, gx))].add(ub)
    per = collections.defaultdict(dict)
    for (cb, g), u in mol.items():
        per[cb][g] = len(u)
    rows = []
    for bc in sorted(cells):
        d = per.get(bc, {})
        rows.append((bc, sum(d.values()), classify(d), sum(d.get(g, 0) for g in HB)))
    with open(os.path.join(a.work, "classes_full.tsv"), "w") as fh:
        fh.write("barcode\tumis\tclass\thb_umis\n")
        for bc, tot, cl, hb in rows:
            fh.write(f"{bc}\t{tot}\t{cl or 'unassigned'}\t{hb}\n")
    with open(os.path.join(a.work, "cell_gene_counts_full.json"), "w") as fh:
        json.dump({bc: per.get(bc, {}) for bc in sorted(cells)}, fh, sort_keys=True)
    by_class = collections.defaultdict(list)
    for bc, tot, cl, hb in rows:
        if cl and tot >= MIN_CELL_UMIS:
            by_class[cl].append((hb == 0, h("cell", bc), bc))
    out = []
    for cl in sorted(by_class):
        # Cells with haemoglobin molecules first (they are rare in this dataset), then seeded.
        bcs = [x[2] for x in sorted(by_class[cl])]
        need = [CELLS[s].get(cl, 0) for s in SAMPLES]
        if sum(need) > len(bcs):
            sys.exit(f"class {cl}: {len(bcs)} cells, {sum(need)} needed")
        chosen = bcs[:sum(need)]
        chosen.sort(key=lambda b: h("split", b))
        i = 0
        for s, n in zip(SAMPLES, need):
            for bc in chosen[i:i + n]:
                out.append((bc, s, "cell", cl))
            i += n
    bg = [bc for bc, d in per.items() if bc not in cells
          and BACKGROUND_UMIS[0] <= sum(d.values()) <= BACKGROUND_UMIS[1]]
    bg.sort(key=lambda b: h("background", b))
    i = 0
    for s in SAMPLES:
        n = 5 * BACKGROUND[s]       # the plan keeps those still within 1 to 5 after thinning
        for bc in bg[i:i + n]:
            out.append((bc, s, "background_candidate", "background"))
        i += n
    with open(os.path.join(a.work, "selection.tsv"), "w") as fh:
        fh.write("barcode\tsample\trole\tclass\n")
        for r in sorted(out, key=lambda r: (r[1], r[2], r[0])):
            fh.write("\t".join(r) + "\n")
    summary = collections.Counter(f"{r[1]}:{r[3]}" for r in out)
    print(json.dumps(dict(sorted(summary.items())), indent=1))
    print("called cells", len(rows), "classes", dict(collections.Counter(r[2] for r in rows)),
          "eligible", {k: len(v) for k, v in by_class.items()},
          "with haemoglobin", sum(1 for r in rows if r[3] > 0),
          "background pool", len(bg))


def load_table(path):
    with open(path) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        return [dict(zip(head, l.rstrip("\n").split("\t"))) for l in fh]


def molecule_class(contig, pos, spans):
    if contig == "chrM":
        return "mito"
    for s, e, c in spans.get(contig, ()):
        if s <= pos <= e:
            return c
    return "other"


def cmd_plan(a):
    sel = {r["barcode"]: r for r in load_table(os.path.join(a.work, "selection.tsv"))}
    slices = load_slices(a.slices)
    names, spans = gene_table(a.gtf)
    reads = alignments(a.sam, slices, want=set(sel))
    units = collections.defaultdict(list)
    dropped = collections.Counter()
    for name, r in reads.items():
        if not passes(r):
            dropped["spanning" if not r[1] else "mismatches"] += 1
            continue
        contig, pos, tags = r[0]
        gx = tags.get("GX", "-")
        locus = gx if gx != "-" else f"{contig}:{pos // 1000}"
        units[(tags["CR"], tags.get("UR", ""), locus)].append((name, molecule_class(contig, pos, spans), tags))
    keep = {}
    est = collections.defaultdict(set)
    n_mol = collections.Counter()
    for unit, rs in units.items():
        cr, ur, locus = unit
        if h("class", cr, ur, locus) >= CLASS_KEEP[rs[0][1]]:
            continue
        rs.sort(key=lambda x: h("read", x[0]))
        k = 2 if len(rs) > 1 and h("dup", cr, ur, locus) < DUP_SECOND_READ else 1
        for name, _, tags in rs[:k]:
            keep[name] = cr
            if tags.get("UB", "-") != "-" and tags.get("GX", "-") != "-":
                est[cr].add((tags["UB"], tags["GX"]))
        n_mol[cr] += 1
    final = {bc: r for bc, r in sel.items() if r["role"] == "cell"}
    for s in SAMPLES:
        cand = sorted((bc for bc, r in sel.items() if r["sample"] == s and r["role"] == "background_candidate"),
                      key=lambda b: h("background", b))
        ok = [bc for bc in cand if BACKGROUND_UMIS[0] <= len(est[bc]) <= BACKGROUND_UMIS[1]]
        if len(ok) < BACKGROUND[s]:
            sys.exit(f"{s}: {len(ok)} background barcodes, {BACKGROUND[s]} needed")
        for bc in ok[:BACKGROUND[s]]:
            final[bc] = {"barcode": bc, "sample": s, "role": "background", "class": "background"}
    keep = {n: bc for n, bc in keep.items() if bc in final}
    with open(os.path.join(a.work, "barcodes_final.tsv"), "w") as fh:
        fh.write("barcode\tsample\trole\tclass\testimated_umis\n")
        for bc, r in sorted(final.items(), key=lambda x: (x[1]["sample"], x[1]["role"] != "cell", x[0])):
            fh.write(f"{bc}\t{r['sample']}\t{r['role']}\t{r['class']}\t{len(est[bc])}\n")
    with open(os.path.join(a.work, "kept_reads.txt"), "w") as fh:
        for n in sorted(keep):
            fh.write(f"{n}\n")
    with open(os.path.join(a.work, "aligned_reads.txt"), "w") as fh:
        for n in sorted(reads):
            fh.write(n + "\n")
    pairs = collections.Counter(keep.values())
    stats = {"dropped_reads": dict(dropped)}
    for s in SAMPLES:
        cells = [bc for bc, r in final.items() if r["sample"] == s and r["role"] == "cell"]
        bgs = [bc for bc, r in final.items() if r["sample"] == s and r["role"] == "background"]
        stats[s] = {
            "cells": len(cells),
            "median_estimated_umis": statistics.median(len(est[b]) for b in cells),
            "min_estimated_umis": min(len(est[b]) for b in cells),
            "cell_pairs": sum(pairs[b] for b in cells),
            "cell_molecules": sum(n_mol[b] for b in cells),
            "background": len(bgs),
            "background_pairs": sum(pairs[b] for b in bgs),
        }
    with open(os.path.join(a.work, "plan_stats.json"), "w") as fh:
        json.dump(stats, fh, indent=1, sort_keys=True)
    print(json.dumps(stats, indent=1))


def fastq_records(path):
    with gzip.open(path, "rt") as fh:
        while True:
            rec = [fh.readline() for _ in range(4)]
            if not rec[0]:
                return
            yield rec


class GzOut:
    """Gzip writer with no file name and modification time 0, so the bytes are reproducible."""

    def __init__(self, path):
        self.raw = open(path, "wb")
        self.gz = gzip.GzipFile(filename="", mode="wb", fileobj=self.raw, mtime=0, compresslevel=9)

    def write(self, s):
        self.gz.write(s.encode())

    def close(self):
        self.gz.close()
        self.raw.close()


def spike_plan(s, final):
    """Cells of sample s that carry transgene molecules: (barcode, [(UMI, read pairs)])."""
    out = []
    for bc in sorted(bc for bc, r in final.items() if r["sample"] == s and r["role"] == "cell"):
        if h("spike", bc) >= SPIKE_CELL_SHARE:
            continue
        rng = random.Random(f"{SEED}:spike:{bc}")
        n = rng.randint(*SPIKE_UMIS)
        umis = sorted({"".join(rng.choice("ACGT") for _ in range(12)) for _ in range(n)})
        out.append((bc, [(u, 2 if h("spike_extra", bc, u) < SPIKE_EXTRA_READ else 1) for u in umis]))
    return out


def spike_records(s, lane, lanes, final, tg, quals):
    """Transgene read pairs of sample s that fall in this lane. Read 1: the cell's barcode
    and a UMI; read 2: a sense fragment near the 3' end of the contig. Base qualities are
    taken from delivered read pairs of the same sample."""
    recs = []
    for bc, umis in spike_plan(s, final):
        for u, n in umis:
            for j in range(n):
                if lanes[int(h("spike_lane", bc, u, j) * len(lanes))] != lane:
                    continue
                q1, q2 = quals[int(h("spike_qual", bc, u, j) * len(quals))]
                start = len(tg) - len(q2) - int(h("spike_start", bc, u, j) * SPIKE_WINDOW)
                frag = tg[start:start + len(q2)]
                name = f"SYNTHETIC:1:{TRANSGENE}:{lane}:1101:{bc}{u}:{j + 1}"
                recs.append((f"@{name} 1:N:0:NNNNNNNN\n{(bc + u)[:len(q1)]}\n+\n{q1}\n",
                             f"@{name} 2:N:0:NNNNNNNN\n{frag}\n+\n{q2}\n"))
    return recs


def cmd_write(a):
    final = {r["barcode"]: r for r in load_table(os.path.join(a.work, "barcodes_final.tsv"))}
    keep = set(read_barcodes(os.path.join(a.work, "kept_reads.txt")))
    aligned = set(read_barcodes(os.path.join(a.work, "aligned_reads.txt")))
    tg = "".join(l.strip() for l in open(a.transgene) if not l.startswith(">"))
    os.makedirs(a.out, exist_ok=True)
    counts = collections.Counter()
    lanes = sorted({f.split("_L00")[1][0] for f in os.listdir(a.fastq) if f.startswith(a.prefix) and "_R1_" in f})
    quals = {s: [] for s in SAMPLES}
    for lane in lanes:
        base = os.path.join(a.fastq, f"{a.prefix}_L00{lane}")
        outs = {}
        for i, s in enumerate(SAMPLES, 1):
            outs[s] = (GzOut(os.path.join(a.out, f"{s}_S{i}_L00{lane}_R1_001.fastq.gz")),
                       GzOut(os.path.join(a.out, f"{s}_S{i}_L00{lane}_R2_001.fastq.gz")))
        for r1, r2 in zip(fastq_records(base + "_R1_001.fastq.gz"), fastq_records(base + "_R2_001.fastq.gz")):
            name = r1[0][1:].split()[0]
            if name != r2[0][1:].split()[0]:
                sys.exit(f"read names differ in lane {lane}: {name}")
            bc = r1[1][:16]
            if bc not in final:
                continue
            if name in keep:
                kind = "mapped"
            elif name not in aligned and h("unmapped", name) < UNMAPPED_KEEP:
                kind = "unmapped"
            else:
                continue
            s = final[bc]["sample"]
            outs[s][0].write("".join(r1))
            outs[s][1].write("".join(r2))
            counts[(s, lane, final[bc]["role"], kind)] += 1
            if lane == lanes[0] and final[bc]["role"] == "cell" and kind == "mapped" \
                    and len(quals[s]) < 1000 and h("qual", name) < 0.02:
                quals[s].append((r1[3].rstrip("\n"), r2[3].rstrip("\n")))
        for s in SAMPLES:
            for rec in spike_records(s, lane, lanes, final, tg, quals[s]):
                outs[s][0].write(rec[0])
                outs[s][1].write(rec[1])
                counts[(s, lane, "cell", "transgene")] += 1
            outs[s][0].close()
            outs[s][1].close()
    with open(os.path.join(a.work, "write_counts.tsv"), "w") as fh:
        fh.write("sample\tlane\trole\tkind\tread_pairs\n")
        for k, v in sorted(counts.items()):
            fh.write("\t".join(k) + f"\t{v}\n")
    with open(os.path.join(a.work, "transgene_spikes.tsv"), "w") as fh:
        fh.write("barcode\tsample\ttransgene_umis\ttransgene_read_pairs\n")
        for s in SAMPLES:
            for bc, umis in spike_plan(s, final):
                fh.write(f"{bc}\t{s}\t{len(umis)}\t{sum(n for _, n in umis)}\n")
    for k, v in sorted(counts.items()):
        print("\t".join(k), v)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name in ("select", "plan"):
        p = sub.add_parser(name)
        p.add_argument("--work", required=True)
        p.add_argument("--sam", required=True)
        p.add_argument("--slices", required=True)
        p.add_argument("--gtf", required=True)
        if name == "select":
            p.add_argument("--solo", required=True)
    p = sub.add_parser("write")
    p.add_argument("--work", required=True)
    p.add_argument("--fastq", required=True)
    p.add_argument("--prefix", required=True)
    p.add_argument("--transgene", required=True)
    p.add_argument("--out", required=True)
    a = ap.parse_args()
    {"select": cmd_select, "plan": cmd_plan, "write": cmd_write}[a.cmd](a)


if __name__ == "__main__":
    main()
