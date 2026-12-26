#!/usr/bin/env python3
"""Build the mini genome of the pbmc_tiny fixture from GRCh38 and GENCODE.

Python standard library only.

Mini genome: every chosen gene is cut from GRCh38 with FLANK bases on each side. Slices
that overlap are merged. The slices of one chromosome are joined in genomic order with a
spacer of SPACER `N`, on one contig named after the chromosome. Every GENCODE gene that
lies wholly inside a slice is kept with all of its records, attributes unchanged and
coordinates shifted; a gene that is only partly inside a slice is left out whole.

Writes genome.fa.gz, genes.gtf.gz and slices.tsv into --outdir, and a listing of every
kept gene (with the reason it is there) on standard output.

Usage:
  derive_reference.py --fasta GRCh38.primary_assembly.genome.fa.gz \
      --gtf gencode.v50.primary_assembly.annotation.gtf.gz --outdir reference/
"""

import argparse
import gzip
import os
import re
import sys

FLANK = 2000
SPACER = 1000
LINE = 60

# Gene name -> why it is in the mini genome. chrM is taken whole.
GENES = {
    "MALAT1": "nuclear lncRNA (MALAT1 percentage)",
    "RPS12": "ribosomal protein (ribosomal percentage)",
    "RPS27": "ribosomal protein (ribosomal percentage)",
    "RPS29": "ribosomal protein (ribosomal percentage)",
    "RPL13": "ribosomal protein (ribosomal percentage)",
    "RPL32": "ribosomal protein (ribosomal percentage)",
    "RPL41": "ribosomal protein (ribosomal percentage)",
    "HBB": "haemoglobin beta (haemoglobin percentage)",
    "HBA1": "haemoglobin alpha 1 (haemoglobin percentage)",
    "HBA2": "haemoglobin alpha 2 (haemoglobin percentage)",
    "PCNA": "S-phase gene (cell-cycle scoring)",
    "NASP": "S-phase gene (cell-cycle scoring)",
    "SLBP": "S-phase gene (cell-cycle scoring)",
    "UNG": "S-phase gene (cell-cycle scoring)",
    "GMNN": "S-phase gene (cell-cycle scoring)",
    "TYMS": "S-phase gene (cell-cycle scoring)",
    "HMGB2": "G2M-phase gene (cell-cycle scoring)",
    "JPT1": "G2M-phase gene (cell-cycle scoring)",
    "ANP32E": "G2M-phase gene (cell-cycle scoring)",
    "TUBB4B": "G2M-phase gene (cell-cycle scoring)",
    "CKS1B": "G2M-phase gene (cell-cycle scoring)",
    "TMPO": "G2M-phase gene (cell-cycle scoring)",
    "CD3D": "T cell marker",
    "IL7R": "T cell marker",
    "MS4A1": "B cell marker",
    "CD79A": "B cell marker",
    "LYZ": "monocyte marker",
    "CD14": "monocyte marker",
    "NKG7": "NK cell marker",
    # Lineage genes added because NKG7 alone does not tell NK cells from cytotoxic T cells
    # and CD3D alone gives too few T-cell counts at this depth.
    "GNLY": "NK cell marker (added lineage gene)",
    "CD3E": "T cell marker (added lineage gene)",
}

# The 10x biotype allow-list (protein-coding, lncRNA, IG and TR genes); used here only to
# report which kept genes a biotype filter would remove.
ALLOW = {
    "protein_coding", "lncRNA",
    "IG_C_gene", "IG_D_gene", "IG_J_gene", "IG_LV_gene", "IG_V_gene",
    "IG_V_pseudogene", "IG_J_pseudogene", "IG_C_pseudogene",
    "TR_C_gene", "TR_D_gene", "TR_J_gene", "TR_V_gene",
    "TR_V_pseudogene", "TR_J_pseudogene",
}

ATTR = re.compile(r'(\S+) "([^"]*)"')


def chrom_key(c):
    s = c[3:] if c.startswith("chr") else c
    if s.isdigit():
        return (0, int(s), "")
    return (1, {"X": 0, "Y": 1, "M": 2}.get(s, 9), s)


def open_text(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def write_gz(path, text):
    with open(path, "wb") as raw:
        with gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0, compresslevel=9) as gz:
            gz.write(text.encode())


def wrap(seq):
    return "\n".join(seq[i:i + LINE] for i in range(0, len(seq), LINE))


def read_genes(gtf):
    genes = {}
    readthrough = set()
    with open_text(gtf) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if f[2] == "gene":
                a = dict(ATTR.findall(f[8]))
                genes[a["gene_id"]] = (f[0], int(f[3]), int(f[4]), a.get("gene_name", ""),
                                       a.get("gene_type", ""), f[6])
            elif f[2] == "transcript" and 'tag "readthrough_transcript"' in f[8]:
                readthrough.add(dict(ATTR.findall(f[8]))["gene_id"])
    return genes, readthrough


def contig_lengths(fasta):
    lengths, name, n = {}, None, 0
    with open_text(fasta) as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    lengths[name] = n
                name, n = line[1:].split()[0], 0
            else:
                n += len(line) - 1
    if name:
        lengths[name] = n
    return lengths


def make_slices(genes, chosen, readthrough):
    by_name = {}
    for gid, g in genes.items():
        if g[3] in chosen:
            by_name.setdefault(g[3], []).append((gid, g))
    raw = []
    for name in chosen:
        hits = [h for h in by_name.get(name, []) if not h[1][0].startswith(("chrUn", "KI", "GL"))]
        if len(hits) != 1:
            sys.exit(f"gene {name}: expected one record on a primary chromosome, found {len(hits)}")
        c, s, e = hits[0][1][:3]
        raw.append([c, max(1, s - FLANK), e + FLANK, [name]])
        # A readthrough gene that overlaps a chosen gene is taken in whole, so that a
        # biotype filter has a readthrough transcript to remove.
        for gid in sorted(readthrough):
            rc, rs, re_, rname = genes[gid][:4]
            if rc == c and rs <= e and re_ >= s:
                raw.append([c, max(1, rs - FLANK), re_ + FLANK, [rname]])
    raw.sort(key=lambda r: (chrom_key(r[0]), r[1]))
    merged = []
    for r in raw:
        if merged and merged[-1][0] == r[0] and r[1] <= merged[-1][2] + 1:
            merged[-1][2] = max(merged[-1][2], r[2])
            merged[-1][3] += r[3]
        else:
            merged.append(r)
    return merged


def extract(fasta, slices):
    """Return {slice index: sequence} for slices given as (chrom, start, end), 1-based."""
    want = {}
    for i, (c, s, e, _) in enumerate(slices):
        want.setdefault(c, []).append((i, s, e))
    out = {i: [] for i in range(len(slices))}
    name, pos = None, 0
    with open_text(fasta) as fh:
        for line in fh:
            if line.startswith(">"):
                name, pos = line[1:].split()[0], 0
                cur = want.get(name, [])
                continue
            if not cur:
                continue
            seq = line.rstrip("\n")
            lo, hi = pos + 1, pos + len(seq)
            for i, s, e in cur:
                if s <= hi and e >= lo:
                    out[i].append(seq[max(s, lo) - lo:min(e, hi) - lo + 1])
            pos = hi
    return {i: "".join(v) for i, v in out.items()}


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--gtf", required=True)
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()
    chosen = dict(GENES)
    os.makedirs(args.outdir, exist_ok=True)

    genes, readthrough = read_genes(args.gtf)
    lengths = contig_lengths(args.fasta)
    slices = make_slices(genes, chosen, readthrough)
    for sl in slices:
        sl[2] = min(sl[2], lengths[sl[0]])
    slices.append(["chrM", 1, lengths["chrM"], ["chrM"]])
    slices.sort(key=lambda r: (chrom_key(r[0]), r[1]))
    seqs = extract(args.fasta, slices)

    # Place slices on mini contigs.
    contigs, place = {}, []
    for i, (c, s, e, names) in enumerate(slices):
        parts = contigs.setdefault(c, [])
        offset = sum(len(p) for p in parts)
        if parts:
            parts.append("N" * SPACER)
            offset += SPACER
        if len(seqs[i]) != e - s + 1:
            sys.exit(f"slice {c}:{s}-{e}: extracted {len(seqs[i])} bases")
        parts.append(seqs[i])
        place.append((c, offset + 1, offset + len(seqs[i]), s, e, names))

    order = sorted(contigs, key=chrom_key)
    fasta_text = "".join(f">{c}\n{wrap(''.join(contigs[c]))}\n" for c in order)
    write_gz(os.path.join(args.outdir, "genome.fa.gz"), fasta_text)

    # slices.tsv
    rows = ["slice_id\tcontig\tcontig_start\tcontig_end\tsource_chrom\tsource_start\tsource_end\tlength\tanchor_genes"]
    for k, (c, cs, ce, s, e, names) in enumerate(place, 1):
        rows.append(f"slice{k:02d}\t{c}\t{cs}\t{ce}\t{c}\t{s}\t{e}\t{ce - cs + 1}\t{','.join(names)}")
    with open(os.path.join(args.outdir, "slices.tsv"), "w") as fh:
        fh.write("\n".join(rows) + "\n")

    # GTF: genes wholly inside a slice, every record, coordinates shifted.
    kept = {}
    for gid, (c, s, e, name, gtype, strand) in genes.items():
        for (pc, cs, ce, ss, se, _) in place:
            if pc == c and s >= ss and e <= se:
                kept[gid] = cs - ss
    out_lines, header = [], []
    with open_text(args.gtf) as fh:
        for line in fh:
            if line.startswith("#"):
                header.append(line)
                continue
            f = line.split("\t", 8)
            m = re.search(r'gene_id "([^"]+)"', f[8])
            gid = m.group(1)
            if gid in kept:
                d = kept[gid]
                f[3] = str(int(f[3]) + d)
                f[4] = str(int(f[4]) + d)
                out_lines.append((chrom_key(f[0]), "\t".join(f)))
    # Records stay in GENCODE order within each contig; contigs in natural order.
    out_lines.sort(key=lambda x: x[0])
    write_gz(os.path.join(args.outdir, "genes.gtf.gz"), "".join(header) + "".join(l for _, l in out_lines))

    # Gene listing (written to the work folder by the caller, not part of the fixture).
    listing = ["gene_id\tgene_name\tgene_type\tcontig\tstart\tend\tstrand\tchosen\tin_allow_list\treadthrough\treason"]
    for gid in sorted(kept, key=lambda g: (chrom_key(genes[g][0]), genes[g][1])):
        c, s, e, name, gtype, strand = genes[gid]
        d = kept[gid]
        listing.append("\t".join([gid, name, gtype, c, str(s + d), str(e + d), strand,
                                  "yes" if name in chosen or c == "chrM" else "no",
                                  "yes" if gtype in ALLOW else "no",
                                  "yes" if gid in readthrough else "no",
                                  chosen.get(name, "mitochondrial genome" if c == "chrM" else
                                             "readthrough gene over a chosen gene" if gid in readthrough else
                                             "inside a slice")]))
    sys.stdout.write("\n".join(listing) + "\n")


if __name__ == "__main__":
    main()
