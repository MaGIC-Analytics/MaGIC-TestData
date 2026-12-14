#!/usr/bin/env python3
"""Derive the DE module fixtures of magic-testdata/rnaseq/de/ (inputs/ and fixtures/).

Usage (from anywhere; paths are relative to this script):
    python3 make_de_fixtures.py            # (re)write inputs/ and fixtures/
    python3 make_de_fixtures.py --check    # regenerate into a temporary directory and compare

Options:
    --sources DIR   read the four public source files from DIR instead of downloading them
                    (their SHA-256 is still checked)

Standard library only. Deterministic: fixed seeds, fixed ordering, "\\n" line endings and no
timestamps, so two runs give byte-identical files. Writes nothing outside
rnaseq/de/inputs/ and rnaseq/de/fixtures/ (hand-written README.md files there are kept).

Public sources (SHA-256 checked; a mismatch stops the script, because it means upstream changed
and the derivation must be re-examined):
    SRP254919 counts and samplesheet  nf-core/test-datasets (modules branch), GEO GSE147920
    MSigDB v2026.1 Hallmark symbols GMT and the Human Ensembl chip (chip is never committed)

--check also asserts: the order in which DESEQ2 writes its warnings (sample removal, then the
per-contrast skip and low-replication warnings in contrast order, batch, the fit and VST
fallbacks, then the per-contrast apeglm and no-DEG warnings), C-locale order of every
replicate_correlation list, the QC threshold coverage and depth decoys of the MultiQC fixture,
and the input-table rules (ID and column-name patterns, contrasts header, sorted sample
columns, cohort gene counts).
"""

import argparse
import collections
import hashlib
import json
import math
import os
import random
import re
import shutil
import struct
import sys
import tempfile
import urllib.request
import zlib

HERE = os.path.dirname(os.path.abspath(__file__))
DE_ROOT = os.path.dirname(HERE)
USER_AGENT = "fixture-generator/1.0"
ID_RE = re.compile(r"^[A-Za-z0-9_.-]{1,64}\Z")
COLUMN_RE = re.compile(r"^[A-Za-z][A-Za-z0-9_]*\Z")

UPSTREAM = "https://raw.githubusercontent.com/nf-core/test-datasets/modules/data/genomics/mus_musculus/rnaseq_expression/"
SOURCES = {
    "counts": ("SRP254919.salmon.merged.gene_counts.top1000cov.tsv",
               UPSTREAM + "SRP254919.salmon.merged.gene_counts.top1000cov.tsv",
               "f470f5cdfdf2830bb911ad518995fa7ede0969929f4db7766c2a063ca56d36e9"),
    "samplesheet": ("SRP254919.samplesheet.csv",
                    UPSTREAM + "SRP254919.samplesheet.csv",
                    "6d04fc05a0806e609017f75c174b1c8f7dde24368867357b4b31ccef7005f01a"),
    "gmt": ("h.all.v2026.1.Hs.symbols.gmt",
            "https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2026.1.Hs/h.all.v2026.1.Hs.symbols.gmt",
            "eecaf6dad908334ae885406ec72bdc0646d8917588ed7c219fac92fc5363f596"),
    "chip": ("Human_Ensembl_Gene_ID_MSigDB.v2026.1.Hs.chip",
             "https://data.broadinstitute.org/gsea-msigdb/msigdb/annotations/human/Human_Ensembl_Gene_ID_MSigDB.v2026.1.Hs.chip",
             "b4cfa37ba9cf79f5acf973da0656347a72fccee28abdbfa4f5bd6a542a8d2fc1"),
}

CONTRASTS_HEADER = "contrast_id,variable,reference,target,formula,comparison"
TWO_FACTOR_ROWS = [
    "hND6_vs_mCherry,condition,mCherry,hND6,,",
    "hND6_vs_mCherry_adj,condition,mCherry,hND6,~ batch + condition,",
    "b2_vs_b1,batch,b1,b2,~ batch + condition,",
    "interaction_coef,condition,mCherry,hND6,~ batch * condition,batchb2.conditionhND6",
    "hND6_in_b2,condition,mCherry,hND6,~ batch * condition,conditionhND6 + batchb2.conditionhND6",
]
SYNTHETIC_BATCH = {"SRX8042381": "b1", "SRX8042382": "b1", "SRX8042383": "b2",
                   "SRX8042384": "b1", "SRX8042385": "b2", "SRX8042386": "b2"}

RESULTS_COLUMNS = ["gene_id", "gene_name", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue",
                   "padj", "log2FoldChange_shrunk"]
ALPHA = 0.05
LFC = 1.0

PREFIX = "PRJ042"
SAMPLES = ["PRJ042_S0%d" % i for i in range(1, 7)]
CONTRAST_A = "treatedA_vs_control"
CONTRAST_B = "treatedB_vs_control"
GENES = [("TOYG%011d" % i, "TOYGENE%d" % i) for i in range(1, 31)]
SIZE_FACTORS = {"PRJ042_S01": 1.0, "PRJ042_S02": 0.9, "PRJ042_S03": 1.1, "PRJ042_S04": 1.05,
                "PRJ042_S05": 0.95, "PRJ042_S06": 1.2}
OK_CONDITIONS = {"PRJ042_S01": "control", "PRJ042_S02": "control", "PRJ042_S03": "treatedA",
                 "PRJ042_S04": "treatedA", "PRJ042_S05": "treatedB", "PRJ042_S06": "treatedB"}
MSIGDB_RELEASE = "2026.1.Hs"
STRING_VERSION = "12.0"


# ============================================================================================
# Small helpers
# ============================================================================================

def fmt(value):
    """Number formatting for synthetic tables: NA for None, 6 significant digits for floats."""
    if value is None:
        return "NA"
    if isinstance(value, bool):
        return "TRUE" if value else "FALSE"
    if isinstance(value, int):
        return str(value)
    if isinstance(value, float):
        if value == 0:
            return "0"
        return format(value, ".6g")
    return str(value)


def tsv(header, rows):
    lines = ["\t".join(header)]
    for row in rows:
        lines.append("\t".join(fmt(v) for v in row))
    return ("\n".join(lines) + "\n").encode("utf-8")


def csv_text(lines):
    return ("\n".join(lines) + "\n").encode("utf-8")


def json_bytes(obj):
    return (json.dumps(obj, indent=2, ensure_ascii=False, allow_nan=False) + "\n").encode("utf-8")


def bh_adjust(pvalues):
    """Benjamini-Hochberg; None stays None."""
    indexed = [(p, i) for i, p in enumerate(pvalues) if p is not None]
    m = len(indexed)
    adjusted = [None] * len(pvalues)
    running = 1.0
    for rank, (p, i) in reversed(list(enumerate(sorted(indexed), start=1))):
        running = min(running, p * m / rank)
        adjusted[i] = min(running, 1.0)
    return adjusted


def two_sided_p(z):
    return math.erfc(abs(z) / math.sqrt(2.0))


def png_bytes(seed, size=16):
    """A real PNG image: RGB, 16 x 16, correct chunk CRCs, colour from the seed."""
    rng = random.Random(seed)
    base = [rng.randrange(40, 216) for _ in range(3)]

    def chunk(tag, data):
        body = tag + data
        return struct.pack(">I", len(data)) + body + struct.pack(">I", zlib.crc32(body) & 0xFFFFFFFF)

    rows = []
    for y in range(size):
        row = bytearray(b"\x00")
        for x in range(size):
            row += bytes(((base[0] + 4 * x) % 256, (base[1] + 4 * y) % 256, base[2]))
        rows.append(bytes(row))
    ihdr = struct.pack(">IIBBBBB", size, size, 8, 2, 0, 0, 0)
    return (b"\x89PNG\r\n\x1a\n" + chunk(b"IHDR", ihdr) + chunk(b"IDAT", zlib.compress(b"".join(rows), 9))
            + chunk(b"IEND", b""))


def pdf_bytes(label):
    """A real one-page PDF (header, objects, xref, trailer, %%EOF)."""
    safe = re.sub(r"[^A-Za-z0-9_.-]", "_", label)[:60]
    content = ("BT /F1 8 Tf 10 70 Td (%s) Tj ET\n0.6 g 10 10 124 50 re f\n" % safe).encode("ascii")
    objects = [
        b"<< /Type /Catalog /Pages 2 0 R >>",
        b"<< /Type /Pages /Kids [3 0 R] /Count 1 >>",
        b"<< /Type /Page /Parent 2 0 R /MediaBox [0 0 144 144] /Contents 4 0 R "
        b"/Resources << /Font << /F1 5 0 R >> >> >>",
        b"<< /Length " + str(len(content)).encode() + b" >>\nstream\n" + content + b"endstream",
        b"<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica >>",
    ]
    out = bytearray(b"%PDF-1.4\n%\xe2\xe3\xcf\xd3\n")
    offsets = []
    for number, body in enumerate(objects, start=1):
        offsets.append(len(out))
        out += b"%d 0 obj\n" % number + body + b"\nendobj\n"
    xref = len(out)
    out += b"xref\n0 %d\n" % (len(objects) + 1)
    out += b"0000000000 65535 f \n"
    for offset in offsets:
        out += b"%010d 00000 n \n" % offset
    out += b"trailer\n<< /Size %d /Root 1 0 R >>\nstartxref\n%d\n%%%%EOF\n" % (len(objects) + 1, xref)
    return bytes(out)


# ============================================================================================
# Sources
# ============================================================================================

def fetch_sources(directory, cached=None):
    paths = {}
    for key, (name, url, sha) in SOURCES.items():
        target = os.path.join(directory, name)
        if cached:
            shutil.copyfile(os.path.join(cached, name), target)
        else:
            request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
            try:
                with urllib.request.urlopen(request, timeout=120) as response, open(target, "wb") as handle:
                    shutil.copyfileobj(response, handle)
            except OSError as exc:
                sys.exit("make_de_fixtures: cannot download %s: %s" % (url, exc))
        digest = hashlib.sha256(open(target, "rb").read()).hexdigest()
        if digest != sha:
            sys.exit("make_de_fixtures: SHA-256 mismatch for %s\n  expected %s\n  got      %s\n"
                     "Upstream changed; re-examine the derivation instead of adjusting the hash."
                     % (name, sha, digest))
        paths[key] = target
    return paths


def read_counts(path):
    with open(path, encoding="utf-8") as handle:
        lines = handle.read().splitlines()
    header = lines[0].split("\t")
    rows = [line.split("\t") for line in lines[1:]]
    return header, rows


def read_samplesheet(path):
    import csv
    with open(path, encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


# ============================================================================================
# inputs/
# ============================================================================================

def build_inputs(src, files):
    header, rows = read_counts(src["counts"])
    assert header[:2] == ["gene_id", "gene_name"] and len(rows) == 1000, "unexpected SRP254919 matrix"
    samples = header[2:]
    sheet = {row["sample"]: row for row in read_samplesheet(src["samplesheet"])}
    assert sorted(sheet) == samples, "samplesheet samples differ from matrix columns"

    meta = ["sample,condition,sample_number"]
    for s in samples:
        meta.append("%s,%s,%s" % (s, sheet[s]["treatment"], sheet[s]["sample_number"]))
    files["inputs/SRP254919.metadata.csv"] = csv_text(meta)
    files["inputs/SRP254919.contrasts.csv"] = csv_text([CONTRASTS_HEADER, "hND6_vs_mCherry,condition,mCherry,hND6,,"])

    two = ["sample,condition,batch"]
    for s in samples:
        two.append("%s,%s,%s" % (s, sheet[s]["treatment"], SYNTHETIC_BATCH[s]))
    files["inputs/two_factor.metadata.csv"] = csv_text(two)
    files["inputs/two_factor.contrasts.csv"] = csv_text([CONTRASTS_HEADER] + TWO_FACTOR_ROWS)

    # cohort A: data rows 1..700, SRX8042381..6 -> PRJ042_S01..S06
    rename_a = {s: "PRJ042_S%02d" % (i + 1) for i, s in enumerate(samples)}
    files["inputs/two_cohort/cohort_A.counts.tsv"] = cohort_counts(header, rows[0:700], rename_a)
    files["inputs/two_cohort/cohort_A.metadata.csv"] = csv_text(
        ["sample,condition"] + ["PRJ042_S%02d,%s" % (i, "control" if i <= 3 else "treated") for i in range(1, 7)])
    files["inputs/two_cohort/cohort_A.contrasts.csv"] = csv_text(
        [CONTRASTS_HEADER, "treated_vs_control,condition,control,treated,,"])

    # cohort B: data rows 501..1000, SRX8042386 -> PRJ043_S01 ... SRX8042381 -> PRJ043_S06
    rename_b = {s: "PRJ043_S%02d" % (i + 1) for i, s in enumerate(reversed(samples))}
    files["inputs/two_cohort/cohort_B.counts.tsv"] = cohort_counts(header, rows[500:1000], rename_b)
    files["inputs/two_cohort/cohort_B.metadata.csv"] = csv_text(
        ["sample,condition"] + ["PRJ043_S%02d,%s" % (i, "vehicle" if i <= 3 else "drug") for i in range(1, 7)])
    files["inputs/two_cohort/cohort_B.contrasts.csv"] = csv_text(
        [CONTRASTS_HEADER, "drug_vs_vehicle,condition,vehicle,drug,,"])

    files["inputs/human_toy.treated_vs_control.deseq2.results.tsv"] = human_toy(src)


def cohort_counts(header, rows, rename):
    old = header[2:]
    new_order = sorted(old, key=lambda s: rename[s])
    index = {s: 2 + old.index(s) for s in old}
    lines = ["\t".join(["gene_id", "gene_name"] + [rename[s] for s in new_order])]
    for row in rows:
        lines.append("\t".join(row[:2] + [row[index[s]] for s in new_order]))
    return ("\n".join(lines) + "\n").encode("utf-8")


def human_toy(src):
    """Synthetic human DE table (rnaseq/de/README.md, "Human toy table")."""
    sym2ids = collections.defaultdict(set)
    id2syms = collections.defaultdict(set)
    with open(src["chip"], encoding="utf-8") as handle:
        next(handle)
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 2 and parts[0] and parts[1]:
                sym2ids[parts[1]].add(parts[0])
                id2syms[parts[0]].add(parts[1])

    def usable(symbol):
        # Strict form, satisfying both readings of the rule: the symbol's only chip ID starts
        # with ENSG, and that ID maps back to exactly one symbol.
        ids = sym2ids.get(symbol, set())
        if len(ids) != 1:
            return None
        (gid,) = ids
        return gid if gid.startswith("ENSG") and len(id2syms[gid]) == 1 else None

    sets = collections.OrderedDict()
    with open(src["gmt"], encoding="utf-8") as handle:
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            sets[parts[0]] = [g for g in parts[2:] if g]
    e2f, oxphos = sets["HALLMARK_E2F_TARGETS"], sets["HALLMARK_OXIDATIVE_PHOSPHORYLATION"]
    up = [s for s in e2f if usable(s)][:40]
    down = [s for s in oxphos if usable(s) and s not in up][:40]
    excluded = set(e2f) | set(oxphos)
    candidates = sorted({s for name, members in sets.items() if name not in
                         ("HALLMARK_E2F_TARGETS", "HALLMARK_OXIDATIVE_PHOSPHORYLATION")
                         for s in members if s not in excluded and usable(s)})
    assert len(up) == 40 and len(down) == 40 and len(candidates) >= 300
    background = [candidates[(i * len(candidates)) // 300] for i in range(300)]

    rng = random.Random(20261207)
    rows = []

    def stats(group):
        if group == "up":
            lfc = round(rng.uniform(2.0, 4.0), 4)
            se = round(rng.uniform(0.25, 0.45), 4)
        elif group == "down":
            lfc = -round(rng.uniform(2.0, 4.0), 4)
            se = round(rng.uniform(0.25, 0.45), 4)
        else:
            lfc = round(rng.uniform(-0.3, 0.3), 4)
            se = round(rng.uniform(0.3, 0.6), 4)
        base = round(rng.uniform(150.0, 5000.0) if group != "bg" else rng.uniform(20.0, 3000.0), 3)
        return {"baseMean": base, "lfc": lfc, "se": se}

    selected = [(s, "up") for s in up] + [(s, "down") for s in down] + [(s, "bg") for s in background]
    toyg_fallback = {10, 70, 130, 190, 250}        # background positions given a TOYG id, real symbol
    padj_na = {20, 50, 80, 110, 140, 170, 200, 230}  # background positions with padj NA
    all_na = {260, 290}                              # background positions with stat, pvalue, padj NA
    fallback_ids = iter("TOYG%011d" % n for n in range(7001, 7006))
    for k, (symbol, group) in enumerate(selected):
        record = stats(group)
        position = k - 80
        gid = usable(symbol)
        if group == "bg" and position in toyg_fallback:
            gid = next(fallback_ids)
        elif (k + 1) % 4 == 0:
            gid = "%s.%d" % (gid, 1 + (k // 4) % 20)   # version suffix on every fourth gene
        record.update(gene_id=gid, gene_name=symbol, group=group,
                      padj_na=(group == "bg" and position in padj_na),
                      all_na=(group == "bg" and position in all_na))
        rows.append(record)
    for n in range(1, 6):
        record = stats("bg")
        record.update(gene_id="TOYG%011d" % (9000 + n), gene_name="TOYGENE%d" % n, group="unmappable",
                      padj_na=False, all_na=False)
        rows.append(record)
    first_up = rows[0]
    rows.append({"baseMean": round(first_up["baseMean"] * 0.4, 3), "lfc": round(first_up["lfc"] * 0.6, 4),
                 "se": first_up["se"], "gene_id": "TOYG%011d" % 8001, "gene_name": first_up["gene_name"],
                 "group": "duplicate", "padj_na": False, "all_na": False})

    for r in rows:
        r["stat"] = None if r["all_na"] else r["lfc"] / r["se"]
        r["pvalue"] = None if r["all_na"] else two_sided_p(r["lfc"] / r["se"])
        r["shrunk"] = round(r["lfc"] / (1.0 + r["se"] ** 2), 4)
    adjusted = bh_adjust([None if (r["padj_na"] or r["all_na"]) else r["pvalue"] for r in rows])
    for r, p in zip(rows, adjusted):
        r["padj"] = p
    assert abs(rows[-1]["stat"]) < abs(first_up["stat"]) and rows[-1]["stat"] * first_up["stat"] > 0

    degs = {r["gene_id"] for r in rows if r["padj"] is not None and r["padj"] < ALPHA and abs(r["lfc"]) >= LFC}
    expected = {r["gene_id"] for r in rows if r["group"] in ("up", "down", "duplicate")}
    assert degs == expected, "human toy: DEG set is not exactly up + down + duplicate"

    rows.sort(key=lambda r: (r["padj"] is None, r["padj"] if r["padj"] is not None else 0.0, r["gene_id"]))
    out = [[r["gene_id"], r["gene_name"], r["baseMean"], r["lfc"], r["se"], r["stat"], r["pvalue"], r["padj"],
            r["shrunk"]] for r in rows]
    return tsv(RESULTS_COLUMNS, out)


# ============================================================================================
# fixtures/bundles_synthetic/
# ============================================================================================

class Bundle:
    def __init__(self, files, set_name, module, params, status="ok", status_reason=None):
        self.files = files
        self.root = "fixtures/bundles_synthetic/%s/%s.%s" % (set_name, PREFIX, module)
        self.module = module
        self.manifest = collections.OrderedDict([
            ("schema_version", "1.0"), ("module", module), ("analysis_id", PREFIX),
            ("status", status), ("status_reason", status_reason), ("params", params),
            ("artifacts", []), ("metrics", collections.OrderedDict()), ("warnings", [])])

    def table(self, rel, header, rows, section, kind, title, caption, contrast_id=None, aid=None):
        self.files["%s/%s" % (self.root, rel)] = tsv(header, rows)
        self._artifact(aid or "%s.%s" % (self.module, kind), "table", "tsv", rel, section, kind, contrast_id,
                       title, caption)

    def plot(self, stem, section, kind, title, caption, contrast_id=None, aid_stem=None):
        aid_stem = aid_stem or "%s.%s" % (self.module, kind)
        for fmt_ in ("png", "pdf"):
            rel = "%s.%s" % (stem, fmt_)
            data = png_bytes(rel) if fmt_ == "png" else pdf_bytes(rel)
            self.files["%s/%s" % (self.root, rel)] = data
            self._artifact("%s.%s" % (aid_stem, fmt_), "plot", fmt_, rel, section, kind, contrast_id, title, caption)

    def _artifact(self, aid, atype, fmt_, rel, section, kind, contrast_id, title, caption):
        self.manifest["artifacts"].append(collections.OrderedDict([
            ("id", aid), ("type", atype), ("format", fmt_), ("path", rel), ("section", section), ("kind", kind),
            ("contrast_id", contrast_id), ("title", title), ("caption", caption)]))

    def write(self):
        self.files["%s/manifest.json" % self.root] = json_bytes(self.manifest)


def matrix(samples, conditions):
    """Synthetic counts, normalized counts and log2 VST for the 30 toy genes."""
    effects = {
        "treatedA": {1: 6.0, 2: 6.0, 3: 6.0, 4: 6.0, 5: 0.15, 6: 0.15, 7: 0.15},
        "treatedB": {1: 3.0, 8: 5.0, 9: 5.0, 10: 5.0, 11: 0.2, 12: 0.2},
    }
    mu = [random.Random("mu:%d" % g).uniform(40.0, 2000.0) for g in range(1, 31)]
    normalized = {}
    for s in samples:
        column = []
        for g in range(1, 31):
            noise = random.Random("noise:%d:%s" % (g, s)).uniform(0.9, 1.1)
            effect = effects.get(conditions[s], {}).get(g, 1.0)
            count = round(mu[g - 1] * effect * SIZE_FACTORS[s] * noise)
            column.append(count / SIZE_FACTORS[s])
        normalized[s] = column
    return normalized


def de_table(samples, conditions, normalized, reference, target, contrast_id):
    rng = random.Random("se:" + contrast_id)
    rows = []
    for g, (gid, name) in enumerate(GENES):
        ref = [normalized[s][g] for s in samples if conditions[s] == reference]
        tgt = [normalized[s][g] for s in samples if conditions[s] == target]
        base = sum(normalized[s][g] for s in samples) / len(samples)
        lfc = round(math.log2((sum(tgt) / len(tgt) + 0.5) / (sum(ref) / len(ref) + 0.5)), 4)
        se = round(rng.uniform(0.3, 0.5), 4)
        stat = lfc / se
        rows.append([gid, name, round(base, 3), lfc, se, stat, two_sided_p(stat), None,
                     round(lfc / (1.0 + se * se), 4)])
    for row, p in zip(rows, bh_adjust([r[6] for r in rows])):
        row[7] = p
    rows.sort(key=lambda r: (r[7], r[0]))
    n_up = sum(1 for r in rows if r[7] < ALPHA and abs(r[3]) >= LFC and r[3] > 0)
    n_down = sum(1 for r in rows if r[7] < ALPHA and abs(r[3]) >= LFC and r[3] < 0)
    return rows, n_up, n_down


def deseq2_bundle(files, set_name, samples, conditions, contrast_rows, tested, removed, replicate, warnings,
                  status="ok", status_reason=None, min_samples=2, allow_missing=False):
    params = collections.OrderedDict([
        ("alpha", ALPHA), ("lfc_threshold", LFC), ("shrink", "ashr"), ("batch_col", None), ("min_count", 10),
        ("min_samples", min_samples), ("min_replicates", 2), ("allow_missing_samples", allow_missing),
        ("input_type", "counts")])
    b = Bundle(files, set_name, "deseq2", params, status, status_reason)
    normalized = matrix(samples, conditions)
    contrasts_metrics = []
    summary_rows = []
    for contrast_id, reference, target in contrast_rows:
        if contrast_id not in tested:
            continue
        rows, n_up, n_down = de_table(samples, conditions, normalized, reference, target, contrast_id)
        assert n_up + n_down > 0
        b.table("tables/%s.%s.deseq2.results.tsv" % (PREFIX, contrast_id), RESULTS_COLUMNS, rows, "contrast",
                "de_table", "Differential expression: %s" % contrast_id,
                "DESeq2 Wald test, %s against %s; log2FoldChange_shrunk by ashr. %d up, %d down at padj < %s "
                "and |log2FC| >= %s." % (target, reference, n_up, n_down, fmt(ALPHA), fmt(LFC)),
                contrast_id=contrast_id, aid="deseq2.de_table.%s" % contrast_id)
        contrasts_metrics.append(collections.OrderedDict([
            ("contrast_id", contrast_id), ("n_tested", len(rows)), ("n_up", n_up), ("n_down", n_down),
            ("alpha", ALPHA), ("lfc_threshold", LFC)]))
        summary_rows.append([contrast_id, len(rows), n_up, n_down, ALPHA, LFC])
    genes = [[gid, name] for gid, name in GENES]
    b.table("tables/%s.normalized_counts.tsv" % PREFIX, ["gene_id", "gene_name"] + samples,
            [genes[g] + [round(normalized[s][g], 4) for s in samples] for g in range(30)],
            "eda", "normalized_counts", "Normalized counts", "Counts divided by DESeq2 size factors.")
    b.table("tables/%s.vst.tsv" % PREFIX, ["gene_id", "gene_name"] + samples,
            [genes[g] + [round(math.log2(normalized[s][g] + 1.0), 4) for s in samples] for g in range(30)],
            "eda", "vst", "Variance-stabilised expression",
            "varianceStabilizingTransformation (fewer than 1000 genes), blind = FALSE.")
    b.table("tables/%s.sample_metadata.tsv" % PREFIX, ["sample", "condition"],
            [[s, conditions[s]] for s in samples], "eda", "sample_metadata", "Sample metadata",
            "Metadata rows used, in matrix column order.")
    b.table("tables/%s.size_factors.tsv" % PREFIX, ["sample", "size_factor"],
            [[s, SIZE_FACTORS[s]] for s in samples], "eda", "size_factors", "Size factors",
            "DESeq2 median-of-ratios size factors.")
    if removed:
        b.table("tables/%s.samples_removed.tsv" % PREFIX, ["sample"], [[s] for s in sorted(removed)], "eda",
                "samples_removed", "Samples removed",
                "Metadata samples without a column in the count matrix, removed before fitting.")
    resolved = []
    for contrast_id, reference, target in contrast_rows:
        if contrast_id in tested:
            resolved.append([contrast_id, "condition", reference, target, None, None, "~condition", "contrast",
                             "ashr", None])
        else:
            n_ref = sum(1 for s in samples if conditions[s] == reference)
            n_tgt = sum(1 for s in samples if conditions[s] == target)
            resolved.append([contrast_id, "condition", reference, target, None, None, "~condition", "skipped",
                             None, "skipped: %s has %d samples, %s has %d; min_replicates 2"
                             % (reference, n_ref, target, n_tgt)])
    b.table("tables/%s.contrasts.resolved.tsv" % PREFIX,
            ["contrast_id", "variable", "reference", "target", "formula", "comparison", "resolved_formula",
             "resolved_as", "shrinkage_used", "note"], resolved, "multi_contrast", "contrasts_resolved",
            "Resolved contrasts", "One row per input contrast row, in input order.")
    b.table("tables/%s.de_summary.tsv" % PREFIX,
            ["contrast_id", "n_tested", "n_up", "n_down", "alpha", "lfc_threshold"], summary_rows,
            "multi_contrast", "de_summary", "DE summary", "Tested contrasts only.")
    b.manifest["metrics"] = collections.OrderedDict([
        ("n_samples", len(samples)), ("n_genes", 30), ("contrasts", contrasts_metrics),
        ("replicate_correlation", [collections.OrderedDict([("group", g), ("n", n), ("min_spearman", r)])
                                   for g, n, r in replicate])])
    b.manifest["warnings"] = list(warnings)
    return b


def de_plots_bundle(files, set_name, n_samples, contrasts):
    params = collections.OrderedDict([("alpha", ALPHA), ("lfc_threshold", LFC), ("top_n", 20),
                                      ("color_by", "condition"), ("n_requested_genes", 0)])
    b = Bundle(files, set_name, "de_plots", params)
    b.plot("plots/%s.pca" % PREFIX, "eda", "pca", "PCA", "First two principal components of the VST matrix, "
           "coloured by condition.")
    b.plot("plots/%s.sample_distance" % PREFIX, "eda", "sample_distance", "Sample distances",
           "Euclidean distances between samples on the VST matrix.")
    for contrast_id in contrasts:
        b.plot("plots/%s.%s.volcano" % (PREFIX, contrast_id), "contrast", "volcano", "Volcano plot",
               "Unshrunk log2 fold change against -log10 padj for %s." % contrast_id, contrast_id=contrast_id,
               aid_stem="de_plots.volcano.%s" % contrast_id)
        b.plot("plots/%s.%s.top_deg_heatmap" % (PREFIX, contrast_id), "contrast", "top_deg_heatmap",
               "Top DEGs", "Row-scaled VST values of the top DEGs of %s." % contrast_id, contrast_id=contrast_id,
               aid_stem="de_plots.top_deg_heatmap.%s" % contrast_id)
        b.plot("plots/%s.%s.gene_expression.top.p1" % (PREFIX, contrast_id), "contrast", "gene_expression",
               "Top DEG expression", "Normalized counts of the top DEGs of %s, page 1." % contrast_id,
               contrast_id=contrast_id, aid_stem="de_plots.gene_expression.%s.top_p1" % contrast_id)
    if len(contrasts) >= 2:
        b.plot("plots/%s.venn" % PREFIX, "multi_contrast", "venn", "DEG overlap (Venn)",
               "Overlap of the DEG sets of all contrasts.")
        b.plot("plots/%s.upset" % PREFIX, "multi_contrast", "upset", "DEG overlap (UpSet)",
               "Intersections of the DEG sets of all contrasts.")
    b.manifest["metrics"] = collections.OrderedDict([("n_samples", n_samples), ("n_genes", 30)])
    return b


def pathway_params():
    return collections.OrderedDict([
        ("species", "human"), ("dbs", "hallmark,c2"), ("rank", "stat"), ("alpha", ALPHA), ("lfc_threshold", LFC),
        ("min_size", 10), ("max_size", 500), ("top_n", 20),
        # ora_min_degs 0: the synthetic ORA lists are smaller than the module's default 25;
        # at 0 every list is tested and no ora_skipped_few_degs warning is due
        ("ora_min_degs", 0), ("gmt_id_type", "symbol"),
        ("geneset_source", "bundled"), ("msigdb_release", MSIGDB_RELEASE)])


# GSEA rows: (db, gs_name, size, es, nes, pvalue, padj, leading_edge); ORA rows:
# (db, direction, gs_name, n_overlap, n_query, set_size, n_universe, pvalue, padj, genes)
PATHWAY_RESULTS = {
    CONTRAST_A: {
        "gsea": [
            ("hallmark", "HALLMARK_E2F_TARGETS", 12, 0.81, 2.31, 0.0001, 0.0008, "TOYGENE1,TOYGENE2,TOYGENE3"),
            ("hallmark", "HALLMARK_OXIDATIVE_PHOSPHORYLATION", 11, -0.74, -2.05, 0.0004, 0.0024,
             "TOYGENE5,TOYGENE6"),
            ("hallmark", "HALLMARK_HYPOXIA", 10, 0.32, 0.88, 0.61, 0.71, "TOYGENE20"),
            ("c2", "FISCHER_DREAM_TARGETS", 14, 0.69, 1.91, 0.0016, 0.0096, "TOYGENE1,TOYGENE4"),
            ("c2", "WP_ELECTRON_TRANSPORT_CHAIN", 10, -0.41, -1.02, 0.42, 0.63, "TOYGENE7"),
        ],
        "ora": [
            ("hallmark", "up", "HALLMARK_E2F_TARGETS", 3, 4, 12, 27, 0.0009, 0.0045, "TOYGENE1,TOYGENE2,TOYGENE3"),
            ("hallmark", "down", "HALLMARK_OXIDATIVE_PHOSPHORYLATION", 2, 3, 11, 27, 0.0063, 0.021,
             "TOYGENE5,TOYGENE6"),
            ("hallmark", "all", "HALLMARK_E2F_TARGETS", 3, 7, 12, 27, 0.012, 0.03, "TOYGENE1,TOYGENE2,TOYGENE3"),
            ("hallmark", "down", "HALLMARK_FATTY_ACID_METABOLISM", 2, 3, 10, 27, 0.0071, 0.028,
             "TOYGENE6,TOYGENE7"),
            ("c2", "up", "PID_E2F_PATHWAY", 2, 4, 10, 27, 0.0074, 0.037, "TOYGENE2,TOYGENE4"),
            ("c2", "down", "WP_ELECTRON_TRANSPORT_CHAIN", 1, 3, 10, 27, 0.31, 0.52, "TOYGENE7"),
        ],
    },
    CONTRAST_B: {
        "gsea": [
            ("hallmark", "HALLMARK_G2M_CHECKPOINT", 12, 0.77, 2.12, 0.0005, 0.004, "TOYGENE8,TOYGENE9,TOYGENE10"),
            ("hallmark", "HALLMARK_HYPOXIA", 10, 0.21, 0.6, 0.83, 0.88, "TOYGENE20"),
            ("c2", "WP_CELL_CYCLE", 13, 0.66, 1.84, 0.003, 0.012, "TOYGENE8,TOYGENE10"),
            ("c2", "FISCHER_DREAM_TARGETS", 14, 0.18, 0.51, 0.9, 0.93, "TOYGENE1"),
        ],
        "ora": [
            ("hallmark", "up", "HALLMARK_G2M_CHECKPOINT", 2, 4, 12, 27, 0.0091, 0.033, "TOYGENE8,TOYGENE9"),
            ("hallmark", "down", "HALLMARK_ADIPOGENESIS", 1, 2, 10, 27, 0.21, 0.42, "TOYGENE11"),
            ("c2", "up", "WP_CELL_CYCLE", 2, 4, 13, 27, 0.0105, 0.042, "TOYGENE8,TOYGENE10"),
            ("c2", "all", "WP_CELL_CYCLE", 2, 6, 13, 27, 0.026, 0.078, "TOYGENE8,TOYGENE10"),
        ],
    },
}


def top_pathways(results):
    """Significant GSEA rows and up/down ORA rows; per set the lowest padj (GSEA before ORA on a
    tie); the first five by padj, then database and set name."""
    best = {}
    for row in results["gsea"]:
        db, name, _, _, nes, _, padj, _ = row
        if padj < ALPHA:
            cand = (padj, 0, db, name, "gsea", "up" if nes > 0 else "down", nes)
            if (db, name) not in best or cand[:2] < best[(db, name)][:2]:
                best[(db, name)] = cand
    for row in results["ora"]:
        db, direction, name, _, _, _, _, _, padj, _ = row
        if padj < ALPHA and direction in ("up", "down"):
            cand = (padj, 1, db, name, "ora", direction, None)
            if (db, name) not in best or cand[:2] < best[(db, name)][:2]:
                best[(db, name)] = cand
    ordered = sorted(best.values(), key=lambda c: (c[0], c[2], c[3]))[:5]
    return [collections.OrderedDict([("db", c[2]), ("gs_name", c[3]), ("method", c[4]), ("direction", c[5]),
                                     ("nes", c[6]), ("padj", c[0])]) for c in ordered]


def nonsignificant(results):
    """The PATHWAY_RESULTS sets with weaker statistics: every padj >= alpha (empty/ set)."""
    out = collections.OrderedDict()
    for contrast_id, res in results.items():
        gsea = []
        for i, (db, name, size, es, nes, _, _, le) in enumerate(res["gsea"]):
            gsea.append((db, name, size, round(es * 0.4, 2), round(nes * 0.4, 2), round(0.03 + 0.04 * i, 4),
                         round(min(1.0, 0.12 + 0.08 * i), 4), le))
        ora = []
        for i, (db, direction, name, k, n, m, universe, _, _, genes) in enumerate(res["ora"]):
            ora.append((db, direction, name, k, n, m, universe, round(0.04 + 0.05 * i, 4),
                        round(min(1.0, 0.15 + 0.07 * i), 4), genes))
        assert all(r[6] >= ALPHA for r in gsea) and all(r[8] >= ALPHA for r in ora)
        out[contrast_id] = {"gsea": gsea, "ora": ora}
    return out


def pathway_bundle(files, set_name, results=PATHWAY_RESULTS, caption_extra="", status="ok", status_reason=None):
    """With status "ok", plots for every (contrast, db, method) with a significant set; with status
    "empty" (no significant set) only the GSEA and ORA tables, as PATHWAY writes them."""
    b = Bundle(files, set_name, "pathway", pathway_params(), status, status_reason)
    contrasts = []
    for contrast_id, res in results.items():
        gsea_rows = [[contrast_id, db, name, size, es, nes, p, q, "up" if nes > 0 else "down", le]
                     for db, name, size, es, nes, p, q, le in res["gsea"]]
        gsea_rows.sort(key=lambda r: (r[1], r[7], r[2]))
        b.table("tables/%s.%s.gsea.tsv" % (PREFIX, contrast_id),
                ["contrast_id", "db", "gs_name", "size", "es", "nes", "pvalue", "padj", "direction", "leading_edge"],
                gsea_rows, "pathway", "gsea_table", "GSEA results",
                "fgsea on the Wald statistic." + caption_extra, contrast_id=contrast_id,
                aid="pathway.gsea_table.%s" % contrast_id)
        ora_rows = []
        for db, direction, name, k, n, m, universe, p, q, genes in res["ora"]:
            fold = round((k / n) / (m / universe), 4)
            ora_rows.append([contrast_id, db, direction, name, k, n, m, universe, fold, p, q, genes])
        ora_rows.sort(key=lambda r: (r[1], r[2], r[10], r[3]))
        b.table("tables/%s.%s.ora.tsv" % (PREFIX, contrast_id),
                ["contrast_id", "db", "direction", "gs_name", "n_overlap", "n_query", "set_size", "n_universe",
                 "fold_enrichment", "pvalue", "padj", "genes"], ora_rows, "pathway", "ora_table", "ORA results",
                "clusterProfiler::enricher on up, down and all DEGs; the background is limited to universe genes "
                "found in at least one set.", contrast_id=contrast_id, aid="pathway.ora_table.%s" % contrast_id)
        contrasts.append(collections.OrderedDict([("contrast_id", contrast_id),
                                                  ("top_pathways", top_pathways(res))]))
        if status != "ok":
            assert top_pathways(res) == []
            continue
        b.plot("plots/%s.%s.gsea_curves" % (PREFIX, contrast_id), "pathway", "gsea_curve", "Enrichment curves",
               "Running enrichment score of the most significant GSEA sets of %s." % contrast_id,
               contrast_id=contrast_id, aid_stem="pathway.gsea_curve.%s" % contrast_id)
        for db in ("hallmark", "c2"):
            for kind, method in (("gsea_dotplot", "gsea"), ("ora_dotplot", "ora")):
                rows = res[method]
                significant = [r for r in rows if r[0] == db and r[6 if method == "gsea" else 8] < ALPHA
                               and (method == "gsea" or r[1] in ("up", "down", "all"))]
                assert significant, (contrast_id, db, method)
                b.plot("plots/%s.%s.%s.%s" % (PREFIX, contrast_id, db, kind), "pathway", kind,
                       "%s dot plot (%s)" % (method.upper(), db),
                       "Significant %s sets of %s in %s." % (method.upper(), contrast_id, db),
                       contrast_id=contrast_id, aid_stem="pathway.%s.%s.%s" % (kind, contrast_id, db))
    b.manifest["metrics"] = collections.OrderedDict([("mapped_fraction", 0.9), ("contrasts", contrasts)])
    return b


def gsva_bundle(files, set_name):
    params = collections.OrderedDict([
        ("species", "human"), ("dbs", "hallmark"), ("method", "gsva"), ("kcdf", "Gaussian"), ("min_size", 10),
        ("max_size", 500), ("gmt_id_type", "symbol"), ("geneset_source", "bundled"),
        ("msigdb_release", MSIGDB_RELEASE)])
    b = Bundle(files, set_name, "gsva", params)
    names = ["HALLMARK_E2F_TARGETS", "HALLMARK_G2M_CHECKPOINT", "HALLMARK_HYPOXIA",
             "HALLMARK_OXIDATIVE_PHOSPHORYLATION"]
    rows = []
    for name in names:
        rng = random.Random("gsva:" + name)
        rows.append([name] + [round(rng.uniform(-0.6, 0.6), 4) for _ in SAMPLES])
    b.table("tables/%s.hallmark.gsva_scores.tsv" % PREFIX, ["gs_name"] + SAMPLES, rows, "gsva", "gsva_table",
            "GSVA scores (hallmark)", "GSVA enrichment scores per sample, kcdf Gaussian on the VST matrix.",
            aid="gsva.gsva_table.hallmark")
    b.table("tables/%s.gsva_summary.tsv" % PREFIX, ["db_key", "n_sets_available", "n_sets_scored", "status"],
            [["hallmark", 50, 4, "ok"]], "gsva", "gsva_summary_table", "GSVA summary",
            "Gene-set databases requested and scored.", aid="gsva.gsva_summary_table")
    b.plot("plots/%s.hallmark.gsva_heatmap" % PREFIX, "gsva", "gsva_heatmap", "GSVA heatmap (hallmark)",
           "Row-scaled GSVA scores of the most variable sets.", aid_stem="gsva.gsva_heatmap.hallmark")
    b.manifest["metrics"] = collections.OrderedDict([("n_samples", 6), ("n_genes", 30), ("mapped_fraction", 0.9)])
    return b


def wgcna_params(min_samples):
    return collections.OrderedDict([
        ("min_samples", min_samples), ("top_var_genes", 5000), ("traits", None), ("network_type", "signed hybrid"),
        ("min_module_size", 30), ("merge_cut_height", 0.25), ("rsquared_cut", 0.85)])


def wgcna_bundle(files, set_name):
    b = Bundle(files, set_name, "wgcna", wgcna_params(6))
    powers = list(range(1, 11)) + [12, 14, 16, 18, 20]
    soft = []
    for p in powers:
        r2 = round(min(0.8, 0.05 * p), 4)
        soft.append([p, r2, round(-0.4 - 0.05 * p, 4), round(r2 + 0.05, 4), round(14.0 / p, 4),
                     round(12.0 / p, 4), round(20.0 / p, 4)])
    b.table("tables/%s.wgcna_soft_threshold.tsv" % PREFIX,
            ["power", "sft_r2", "slope", "truncated_r2", "mean_k", "median_k", "max_k"], soft, "wgcna",
            "soft_threshold_table", "Soft-threshold fit", "Signed scale-free topology fit per power.")
    eig = []
    for s in SAMPLES:
        rng = random.Random("me:" + s)
        eig.append([s, round(rng.uniform(-0.6, 0.6), 4), round(rng.uniform(-0.6, 0.6), 4)])
    b.table("tables/%s.wgcna_module_eigengenes.tsv" % PREFIX, ["sample", "MEblue", "MEturquoise"], eig, "wgcna",
            "module_eigengene_table", "Module eigengenes", "First principal component of each module.")
    member = []
    for g, (gid, name) in enumerate(GENES):
        module = "turquoise" if g < 14 else "blue" if g < 26 else "grey"
        rng = random.Random("kme:" + gid)
        kme = None if module == "grey" else round(rng.uniform(0.5, 0.99), 4)
        member.append([gid, name, module, kme, None if kme is None else round(rng.uniform(1e-5, 0.05), 6)])
    b.table("tables/%s.wgcna_module_membership.tsv" % PREFIX,
            ["gene_id", "gene_name", "module", "kme", "kme_pvalue"], member, "wgcna", "module_membership_table",
            "Module membership", "kME of every gene used; grey means unassigned.")
    trait = []
    for module in ("MEblue", "MEturquoise"):
        for t in ("condition_treatedA", "condition_treatedB"):
            rng = random.Random("trait:%s:%s" % (module, t))
            trait.append([module, t, round(rng.uniform(-0.9, 0.9), 4), round(rng.uniform(0.001, 0.5), 4), 6])
    b.table("tables/%s.wgcna_module_trait.tsv" % PREFIX, ["module", "trait", "cor", "pvalue", "n_obs"], trait,
            "wgcna", "module_trait_table", "Module-trait correlation", "Pearson correlation of eigengenes with "
            "0/1 trait indicators.")
    summary = [["n_samples", 6], ["n_genes_input", 30], ["n_genes_used", 30], ["power", 9],
               ["power_source", "fallback"], ["n_modules", 2], ["n_unassigned_genes", 4]]
    b.table("tables/%s.wgcna_summary.tsv" % PREFIX, ["metric", "value"], summary, "wgcna", "wgcna_summary_table",
            "WGCNA summary", "Network construction summary.")
    b.plot("plots/%s.wgcna_soft_threshold" % PREFIX, "wgcna", "soft_threshold", "Soft threshold",
           "Scale-free fit and mean connectivity per power; the chosen power is marked.")
    b.plot("plots/%s.wgcna_module_trait" % PREFIX, "wgcna", "module_trait_heatmap", "Module-trait heatmap",
           "Correlation and p-value of each module eigengene with each trait.")
    b.manifest["metrics"] = collections.OrderedDict([("n_samples", 6), ("n_genes", 30)])
    b.manifest["warnings"] = ["soft_threshold_fallback:9"]
    return b


def string_params():
    return collections.OrderedDict([
        ("species", "human"), ("score", 700), ("top_n", 100), ("alpha", ALPHA), ("lfc_threshold", LFC),
        ("string_source", "bundled"), ("string_version", STRING_VERSION)])


# Gene-level STRING mapping of the synthetic genes (a gene maps, or not, whatever the contrast)
STRING_MAP = collections.OrderedDict([
    ("TOYG00000000001", ("ENSG00000094804", "9606.ENSP00000313732", "ensembl")),
    ("TOYG00000000002", ("ENSG00000117399", "9606.ENSP00000361540", "ensembl")),
    ("TOYG00000000003", ("ENSG00000105011", "9606.ENSP00000222009", "symbol")),
    ("TOYG00000000005", ("ENSG00000168827", "9606.ENSP00000301587", "ensembl")),
    ("TOYG00000000008", ("ENSG00000101412", "9606.ENSP00000345571", "ensembl")),
    ("TOYG00000000011", ("ENSG00000165704", "9606.ENSP00000298556", "ensembl")),
])
STRING_EDGES = [("TOYG00000000001", "TOYG00000000002", 912), ("TOYG00000000001", "TOYG00000000003", 845),
                ("TOYG00000000001", "TOYG00000000005", 731), ("TOYG00000000002", "TOYG00000000003", 777)]


def string_bundle(files, set_name):
    """Tables derived from the ok/PRJ042.deseq2 results: DEGs (padj < alpha, |log2FC| >= lfc, all
    selected since top_n 100 exceeds them), the gene-level mapping above, edges at score >= 700
    between mapped selected genes; mapped_fraction over distinct selected gene_ids pooled across
    contrasts."""
    b = Bundle(files, set_name, "string_ppi", string_params())
    names = dict(GENES)
    normalized = matrix(SAMPLES, OK_CONDITIONS)
    selected_all, mapped_all, summary = set(), set(), []
    for contrast_id, reference, target in CONTRAST_ROWS:
        rows, _, _ = de_table(SAMPLES, OK_CONDITIONS, normalized, reference, target, contrast_id)
        degs = [r for r in rows if r[7] < ALPHA and abs(r[3]) >= LFC]
        degs.sort(key=lambda r: (r[7], -abs(r[3]), r[0]))
        selected = degs[:100]
        mapped = [r for r in selected if r[0] in STRING_MAP]
        ids = {r[0] for r in mapped}
        edges = sorted([a, c, names[a], names[c], score] for a, c, score in STRING_EDGES
                       if a in ids and c in ids and score >= 700)
        degree = collections.Counter([e[0] for e in edges] + [e[1] for e in edges])
        nodes = [[r[0], names[r[0]], STRING_MAP[r[0]][0], STRING_MAP[r[0]][1], STRING_MAP[r[0]][2], r[3], r[7],
                  "up" if r[3] > 0 else "down", degree[r[0]]] for r in mapped]
        nodes.sort(key=lambda n: (-n[8], n[0]))
        selected_all |= {r[0] for r in selected}
        mapped_all |= ids
        status = "ok" if edges else "no_mapped_genes" if not mapped else "no_edges"
        summary.append([contrast_id, len(degs), len(selected), len(mapped), sum(1 for n in nodes if n[8] > 0),
                        len(edges), status])
        if not mapped:
            continue
        b.table("tables/%s.%s.string_ppi.nodes.tsv" % (PREFIX, contrast_id),
                ["gene_id", "gene_name", "ensembl_gene", "string_id", "matched_by", "log2FoldChange", "padj",
                 "direction", "degree"], nodes, "string_ppi", "ppi_node_table", "PPI nodes",
                "Top DEGs mapped to STRING v12.0 (synthetic identifiers).", contrast_id=contrast_id,
                aid="string_ppi.ppi_node_table.%s" % contrast_id)
        b.table("tables/%s.%s.string_ppi.edges.tsv" % (PREFIX, contrast_id),
                ["gene_id_a", "gene_id_b", "gene_name_a", "gene_name_b", "combined_score"], edges, "string_ppi",
                "ppi_edge_table", "PPI edges", "STRING edges with combined score >= 700.",
                contrast_id=contrast_id, aid="string_ppi.ppi_edge_table.%s" % contrast_id)
        if edges:
            b.plot("plots/%s.%s.string_ppi.network" % (PREFIX, contrast_id), "string_ppi", "ppi_network",
                   "PPI network", "Connected top DEGs of %s, coloured by direction." % contrast_id,
                   contrast_id=contrast_id, aid_stem="string_ppi.ppi_network.%s" % contrast_id)
    assert [r[6] for r in summary] == ["ok", "no_edges"]
    b.table("tables/%s.string_ppi_summary.tsv" % PREFIX,
            ["contrast_id", "n_degs", "n_selected", "n_mapped", "n_nodes_connected", "n_edges", "status"],
            summary, "string_ppi", "ppi_summary_table", "PPI summary", "One row per contrast.",
            aid="string_ppi.ppi_summary_table")
    b.manifest["metrics"] = collections.OrderedDict([("mapped_fraction", len(mapped_all) / len(selected_all))])
    return b


OK_WARNINGS = ["low_replication:%s" % CONTRAST_A, "low_replication:%s" % CONTRAST_B, "vst_small_matrix_fallback"]
OK_REPLICATE = [("control", 2, 0.97), ("treatedA", 2, 0.93), ("treatedB", 2, 0.91)]
CONTRAST_ROWS = [(CONTRAST_A, "control", "treatedA"), (CONTRAST_B, "control", "treatedB")]


def build_bundles(files):
    def ok_deseq2(set_name):
        return deseq2_bundle(files, set_name, SAMPLES, OK_CONDITIONS, CONTRAST_ROWS, {CONTRAST_A, CONTRAST_B}, [],
                             OK_REPLICATE, OK_WARNINGS)

    # ok/: all six module keys
    for bundle in (ok_deseq2("ok"), de_plots_bundle(files, "ok", 6, [CONTRAST_A, CONTRAST_B]),
                   pathway_bundle(files, "ok"), gsva_bundle(files, "ok"), wgcna_bundle(files, "ok"),
                   string_bundle(files, "ok")):
        bundle.write()

    # skipped/: WGCNA below --min_samples (default 12)
    b = Bundle(files, "skipped", "wgcna", wgcna_params(12), "skipped", "too_few_samples")
    b.manifest["metrics"] = collections.OrderedDict([("n_samples", 6), ("n_genes", 30)])
    b.write()

    # empty/: PATHWAY with no enriched set: tables of the tested sets, no plots, as a real run writes it
    pathway_bundle(files, "empty", nonsignificant(PATHWAY_RESULTS), status="empty",
                   status_reason="no_enriched_sets").write()

    # de_warnings/: one tested, one skipped contrast, S07 removed, small-matrix fallbacks
    conditions = {"PRJ042_S01": "control", "PRJ042_S02": "control", "PRJ042_S03": "treatedA",
                  "PRJ042_S04": "treatedA", "PRJ042_S05": "treatedB", "PRJ042_S06": "control"}
    deseq2_bundle(files, "de_warnings", SAMPLES, conditions, CONTRAST_ROWS, {CONTRAST_A}, ["PRJ042_S07"],
                  [("control", 3, 0.88), ("treatedA", 2, 0.93), ("treatedB", 1, None)],
                  ["samples_missing_from_matrix:1", "low_replication:%s" % CONTRAST_A,
                   "contrast_skipped_low_replicates:%s" % CONTRAST_B, "dispersion_fit_fallback",
                   "vst_small_matrix_fallback", "vst_log2_fallback"],
                  min_samples=1, allow_missing=True).write()

    # no_contrasts/: S04 and S06 missing from the matrix, nothing testable
    kept = ["PRJ042_S01", "PRJ042_S02", "PRJ042_S03", "PRJ042_S05"]
    deseq2_bundle(files, "no_contrasts", kept, OK_CONDITIONS, CONTRAST_ROWS, set(), ["PRJ042_S04", "PRJ042_S06"],
                  [("control", 2, 0.72), ("treatedA", 1, None), ("treatedB", 1, None)],
                  ["samples_missing_from_matrix:2", "contrast_skipped_low_replicates:%s" % CONTRAST_A,
                   "contrast_skipped_low_replicates:%s" % CONTRAST_B, "vst_small_matrix_fallback"],
                  status="empty", status_reason="no_contrasts_testable", min_samples=1, allow_missing=True).write()
    de_plots_bundle(files, "no_contrasts", 4, []).write()
    b = Bundle(files, "no_contrasts", "pathway", pathway_params(), "skipped", "no_contrasts")
    b.manifest["metrics"] = collections.OrderedDict([("mapped_fraction", None), ("contrasts", [])])
    b.write()
    b = Bundle(files, "no_contrasts", "string_ppi", string_params(), "skipped", "no_contrasts")
    b.manifest["metrics"] = collections.OrderedDict([("mapped_fraction", None)])
    b.write()

    # hostile_valid/: valid, but consumers must escape or cap
    script_name = "<script>alert(1)</script>"
    long_name = ("C2_SYNTHETIC_LONG_NAME_" + "ABCDEFGHIJ" * 11)[:130]
    assert len(long_name) == 130
    hostile = json.loads(json.dumps(PATHWAY_RESULTS))
    hostile[CONTRAST_A]["gsea"] = [tuple(r) for r in hostile[CONTRAST_A]["gsea"]]
    hostile[CONTRAST_A]["ora"] = [tuple(r) for r in hostile[CONTRAST_A]["ora"]]
    renames = {"HALLMARK_E2F_TARGETS": script_name, "FISCHER_DREAM_TARGETS": long_name}
    for method, position in (("gsea", 1), ("ora", 2)):
        hostile[CONTRAST_A][method] = [r[:position] + (renames.get(r[position], r[position]),) + r[position + 1:]
                                       for r in hostile[CONTRAST_A][method]]
    b = pathway_bundle(files, "hostile_valid", hostile,
                       caption_extra=" <b>Bold</b> <a href=\"javascript:alert(2)\">link</a> <img src=x onerror=alert(3)>")
    names = {p["gs_name"] for c in b.manifest["metrics"]["contrasts"] for p in c["top_pathways"]}
    assert script_name in names and long_name in names
    b.manifest["warnings"] = ["note:it's a \"quoted\" `backtick` detail"]
    b.write()
    b = ok_deseq2("hostile_valid")
    groups = [("ctrl <b>grp</b>", 2, 0.95)] + [("g%02d" % i, 2, 0.95) for i in range(2, 52)]
    assert [g[0] for g in groups] == sorted(g[0] for g in groups) and len(groups) == 51
    b.manifest["metrics"]["replicate_correlation"] = [
        collections.OrderedDict([("group", g), ("n", n), ("min_spearman", r)]) for g, n, r in groups]
    b.write()

    # hostile_invalid/: invalid by design
    b = ok_deseq2("hostile_invalid")
    b.manifest["metrics"]["contrasts"][1]["contrast_id"] = "bad id;rm -rf"
    b.write()
    b = pathway_bundle(files, "hostile_invalid")
    b.manifest["metrics"]["contrasts"][0]["top_pathways"] = [
        collections.OrderedDict([("db", "hallmark"), ("gs_name", "HALLMARK_SET_%d" % i), ("method", "gsea"),
                                 ("direction", "up"), ("nes", round(2.0 - 0.1 * i, 2)), ("padj", round(0.001 * i, 4))])
        for i in range(1, 8)]
    b.write()


# ============================================================================================
# fixtures/multiqc_data*/ (synthetic MultiQC 1.35 output)
# ============================================================================================

STAR_INPUT = collections.OrderedDict([
    # sample: (uniquely_mapped_percent, uniquely_mapped, multimapped or None, total_reads)
    ("PRJ042_S01", (88.2, 35280000, 1600000, 40000000)),
    ("PRJ042_S02", (79.5, 28620000, 1080000, 36000000)),
    ("PRJ042_S03", (45.0, 4500000, 500000, 10000000)),
    ("PRJ042_S04", (85.0, 4675000, 220000, 5500000)),
    ("PRJ042_S05", (91.0, 29120000, None, 32000000)),
    ("PRJ042_S06", (80.0, 27200000, 2800000, 34000000)),
])
SALMON_PCT = {"PRJ042_S01": 81.4, "PRJ042_S02": 84.0, "PRJ042_S03": 50.0, "PRJ042_S04": 75.0, "PRJ042_S06": 45.0}
PICARD_DUP = {"PRJ042_S01": 0.42, "PRJ042_S02": 0.35, "PRJ042_S03": 0.50, "PRJ042_S04": 0.61, "PRJ042_S06": 0.28}
HOSTILE_SAMPLE = "PRJ042_S08; DROP TABLE"
HOSTILE_TAXON = "Escherichia coli <img src=x onerror=alert(1)>"

# species -> lineage (D, K, P, C, O, F, G); K only where Kraken's taxonomy has a kingdom
LINEAGE = {
    "Homo sapiens": ("Eukaryota", "Metazoa", "Chordata", "Mammalia", "Primates", "Hominidae", "Homo"),
    "Saccharomyces cerevisiae": ("Eukaryota", "Fungi", "Ascomycota", "Saccharomycetes", "Saccharomycetales",
                                 "Saccharomycetaceae", "Saccharomyces"),
    "Escherichia coli": ("Bacteria", None, "Pseudomonadota", "Gammaproteobacteria", "Enterobacterales",
                         "Enterobacteriaceae", "Escherichia"),
    HOSTILE_TAXON: ("Bacteria", None, "Pseudomonadota", "Gammaproteobacteria", "Enterobacterales",
                    "Enterobacteriaceae", "Escherichia"),
    "[Clostridium] scindens": ("Bacteria", None, "Bacillota", "Clostridia", "Eubacteriales", "Lachnospiraceae",
                               "Lachnoclostridium"),
    "Cutibacterium acnes": ("Bacteria", None, "Actinomycetota", "Actinomycetes", "Propionibacteriales",
                            "Propionibacteriaceae", "Cutibacterium"),
    "Staphylococcus epidermidis": ("Bacteria", None, "Bacillota", "Bacilli", "Bacillales", "Staphylococcaceae",
                                   "Staphylococcus"),
    "Bacteroides fragilis": ("Bacteria", None, "Bacteroidota", "Bacteroidia", "Bacteroidales", "Bacteroidaceae",
                             "Bacteroides"),
}
KRAKEN_INPUT = collections.OrderedDict([
    # sample: (unclassified or None for Bracken-style, root, {species: count})
    ("PRJ042_S01", (713000, 287000, {"Homo sapiens": 124000, "Escherichia coli": 40000, "Cutibacterium acnes": 25000,
                                     "Staphylococcus epidermidis": 12000, "Saccharomyces cerevisiae": 6000})),
    ("PRJ042_S02", (820000, 180000, {"Homo sapiens": 60000, HOSTILE_TAXON: 30000, "[Clostridium] scindens": 15000,
                                     "Cutibacterium acnes": 9000, "Staphylococcus epidermidis": 5000,
                                     "Bacteroides fragilis": 3000, "Saccharomyces cerevisiae": 1000})),
    ("PRJ042_S03", (None, 500000, {"Homo sapiens": 400000, "Escherichia coli": 50000,
                                   "Cutibacterium acnes": 20000})),
    ("PRJ042_S04", (650000, 350000, {"Homo sapiens": 210000, "Escherichia coli": 60000,
                                     "Staphylococcus epidermidis": 30000})),
    ("PRJ042_S05", (900000, 100000, {"Homo sapiens": 70000, "Cutibacterium acnes": 12000,
                                     "Escherichia coli": 8000})),
])
RANKS = ("D", "K", "P", "C", "O", "F", "G", "S")
SYN = "/synthetic/run"


def kraken_ranks(unclassified, root, species):
    """{rank_code: {taxon: clade count}} in report order (U, R, then top-down per lineage)."""
    clade = collections.OrderedDict()
    if unclassified is not None:
        clade["U"] = {"unclassified": unclassified}
    clade["R"] = {"root": root}
    counts = {}
    for name, count in species.items():
        lineage = LINEAGE[name] + (name,)
        for rank, taxon in zip(RANKS, lineage):
            if taxon is None:
                continue
            counts.setdefault(rank, collections.OrderedDict())
            counts[rank][taxon] = counts[rank].get(taxon, 0) + count + (0 if rank == "S" else 500)
    for rank in RANKS:
        if rank in counts:
            clade[rank] = dict(sorted(counts[rank].items(), key=lambda kv: (-kv[1], kv[0])))
    assert sum(clade.get("D", {}).values()) <= root
    return clade


def kraken_general_stats(raw):
    """MultiQC 1.35 kraken.py: general_stats_cols over all samples."""
    totals = {s: d.get("U", {}).get("unclassified", 0) + d["R"]["root"] for s, d in raw.items()}
    pct = collections.defaultdict(lambda: collections.defaultdict(float))
    for s, ranks in raw.items():
        for rank, taxa in ranks.items():
            for taxon, count in taxa.items():
                pct[rank][taxon] += count / totals[s]
    top_rank = next(r for r in ("S", "G", "F", "O", "C", "P", "K", "D", "R", "U") if r in pct)
    top_taxa = [t for t, _ in sorted(pct[top_rank].items(), key=lambda x: x[1], reverse=True)[:5]]
    table = collections.OrderedDict()
    for s, ranks in raw.items():
        counts = collections.OrderedDict([
            ("pct_top_one", ranks.get(top_rank, {}).get(top_taxa[0], 0)),
            ("pct_top_n", sum(ranks.get(top_rank, {}).get(t, 0) for t in top_taxa))])
        unclassified = ranks.get("U", {}).get("unclassified")
        if unclassified:
            counts["pct_unclassified"] = unclassified
        table[s] = collections.OrderedDict((k, v / totals[s] * 100) for k, v in counts.items())
    return table, top_taxa


def star_record(unique_pct, unique, multi, total):
    """Raw STAR values as MultiQC 1.35 star.py parses them (floats)."""
    rec = collections.OrderedDict()
    rec["total_reads"] = float(total)
    rec["avg_input_read_length"] = 202.0
    rec["uniquely_mapped"] = float(unique)
    rec["uniquely_mapped_percent"] = unique_pct
    rec["avg_mapped_read_length"] = 200.4
    rec["num_splices"] = float(round(unique * 0.31))
    rec["num_annotated_splices"] = float(round(unique * 0.3))
    rec["mismatch_rate"] = 0.27
    rec["deletion_rate"] = 0.01
    rec["insertion_rate"] = 0.01
    multi_pct = None
    if multi is not None:
        multi_pct = round(multi / total * 100, 2)
        rec["multimapped"] = float(multi)
        rec["multimapped_percent"] = multi_pct
        # S05 (multi is None) has no multimapped* key at all, so no prefix match can find one
        rec["multimapped_toomany"] = 0.0
        rec["multimapped_toomany_percent"] = 0.0
    unmapped_pct = round(100.0 - unique_pct - (multi_pct or 0.0), 2)
    rec["unmapped_mismatches_percent"] = 0.0
    rec["unmapped_tooshort_percent"] = round(unmapped_pct * 0.8, 2)
    rec["unmapped_other_percent"] = round(unmapped_pct - round(unmapped_pct * 0.8, 2), 2)
    if multi is not None:
        # star.py: unmapped counts from total minus mapped, split by the three percentages
        unmapped = rec["total_reads"] - (rec["uniquely_mapped"] + rec["multimapped"] + rec["multimapped_toomany"])
        share = (rec["unmapped_mismatches_percent"] + rec["unmapped_tooshort_percent"]
                 + rec["unmapped_other_percent"])
        for key in ("mismatches", "tooshort", "other"):
            rec["unmapped_" + key] = int(round(unmapped * (rec["unmapped_%s_percent" % key] / share), 0)) if share else 0
        # star.py lines 408-409
        rec["mapped_percent"] = rec["uniquely_mapped_percent"] + rec["multimapped_percent"]
        rec["mapped"] = rec["uniquely_mapped"] + rec["multimapped"]
    return rec


STAR_GENERAL_KEYS = ("total_reads", "mapped", "mapped_percent", "uniquely_mapped", "uniquely_mapped_percent",
                     "multimapped")


def multiqc_main(with_hostile=False):
    samples6 = list(STAR_INPUT)
    star_in = collections.OrderedDict(STAR_INPUT)
    salmon_pct, picard = dict(SALMON_PCT), dict(PICARD_DUP)
    kraken_in = collections.OrderedDict(KRAKEN_INPUT)
    if with_hostile:
        star_in[HOSTILE_SAMPLE] = (90.0, 27000000, 1500000, 30000000)
        salmon_pct[HOSTILE_SAMPLE] = 80.0
        picard[HOSTILE_SAMPLE] = 0.3
        kraken_in[HOSTILE_SAMPLE] = (700000, 300000, {"Homo sapiens": 150000, "Escherichia coli": 20000})
        samples6 = samples6 + [HOSTILE_SAMPLE]
    fastp_samples = samples6 + ["PRJ042_S07"]

    # fastp: passed-filter reads are 2 x STAR total_reads (reads against read pairs); S07 has none
    fastp_raw = collections.OrderedDict()
    for s in fastp_samples:
        if s == "PRJ042_S07":
            before, passed = 2400, 0
        else:
            passed = 2 * star_in[s][3]
            before = int(round(passed / 0.975))
        rec = collections.OrderedDict()
        rec["pct_duplication"] = 0.0 if passed == 0 else 18.5
        rec["after_filtering_q30_rate"] = 0.0 if passed == 0 else 0.931
        rec["after_filtering_q30_bases"] = 0.0 if passed == 0 else float(round(passed * 98 * 0.931))
        rec["filtering_result_passed_filter_reads"] = float(passed)
        rec["after_filtering_gc_content"] = 0.0 if passed == 0 else 0.482
        rec["pct_surviving_reads"] = passed / before * 100.0
        rec["pct_adapter"] = 4.2
        rec["before_filtering_total_reads"] = before
        rec["filtering_result_low_quality_reads"] = float(before - passed)
        rec["filtering_result_too_short_reads"] = 0.0
        rec["before_filtering_read1_mean_length"] = 101.0
        rec["before_filtering_read2_mean_length"] = 101.0
        fastp_raw[s] = rec
    fastp_gs = collections.OrderedDict(
        (s, collections.OrderedDict((k, r[k]) for k in ("pct_duplication", "after_filtering_q30_rate",
                                                        "after_filtering_q30_bases",
                                                        "filtering_result_passed_filter_reads",
                                                        "after_filtering_gc_content", "pct_surviving_reads",
                                                        "pct_adapter", "before_filtering_read1_mean_length",
                                                        "before_filtering_read2_mean_length")))
        for s, r in fastp_raw.items())

    def fastqc(samples, trimmed):
        out = collections.OrderedDict()
        for s in samples:
            reads = fastp_raw[s]["filtering_result_passed_filter_reads" if trimmed else "before_filtering_total_reads"]
            out[s] = collections.OrderedDict([
                ("percent_duplicates", 21.4 if reads else 0.0), ("percent_gc", 48.0 if reads else 0.0),
                ("avg_sequence_length", 98.2 if trimmed else 101.0), ("median_sequence_length", 101),
                ("percent_fails", 9.09), ("total_sequences", float(reads))])
        return out

    star_raw = collections.OrderedDict((s, star_record(*v)) for s, v in star_in.items())
    star_gs = collections.OrderedDict(
        (s, collections.OrderedDict((k, r[k]) for k in STAR_GENERAL_KEYS if k in r)) for s, r in star_raw.items())

    salmon_raw, salmon_gs = collections.OrderedDict(), collections.OrderedDict()
    for s in samples6:
        if s not in salmon_pct:
            continue
        processed = star_in[s][1] + (star_in[s][2] or 0)
        mapped = round(processed * salmon_pct[s] / 100)
        salmon_raw[s] = collections.OrderedDict([
            ("salmon_version", "2.11.0"), ("library_types", "ISR"), ("num_processed", processed),
            ("num_mapped", mapped), ("num_decoy_fragments", 0), ("percent_mapped", salmon_pct[s]),
            ("frag_length_mean", 251.3), ("frag_length_sd", 64.2)])
        salmon_gs[s] = collections.OrderedDict([("percent_mapped", salmon_pct[s]), ("num_mapped", mapped),
                                                ("library_types", "ISR")])

    samtools_gs = collections.OrderedDict()
    for s in samples6:
        total = star_in[s][3]
        mapped = star_in[s][1] + (star_in[s][2] or 0)
        samtools_gs[s] = collections.OrderedDict([
            ("error_rate", 0.0031), ("non-primary_alignments", float(round(mapped * 0.08))),
            ("reads_mapped", float(2 * mapped)), ("reads_mapped_percent", round(mapped / total * 100, 2)),
            ("reads_properly_paired_percent", round(mapped / total * 98, 2)), ("reads_MQ0_percent", 2.1),
            ("raw_total_sequences", float(2 * mapped)), ("flagstat_total", float(2 * mapped)),
            ("mapped_passed", float(2 * mapped))])

    picard_raw, picard_gs = collections.OrderedDict(), collections.OrderedDict()
    for s in samples6:
        if s not in picard:
            continue
        pairs = star_in[s][1] + (star_in[s][2] or 0)
        picard_raw[s] = collections.OrderedDict([
            ("LIBRARY", "Unknown Library"), ("UNPAIRED_READS_EXAMINED", 0.0), ("READ_PAIRS_EXAMINED", float(pairs)),
            ("SECONDARY_OR_SUPPLEMENTARY_RDS", float(round(pairs * 0.04))), ("UNMAPPED_READS", 0.0),
            ("UNPAIRED_READ_DUPLICATES", 0.0), ("READ_PAIR_DUPLICATES", float(round(pairs * picard[s]))),
            ("READ_PAIR_OPTICAL_DUPLICATES", 0.0), ("PERCENT_DUPLICATION", picard[s]),
            ("ESTIMATED_LIBRARY_SIZE", float(round(pairs * 1.7)))])
        picard_gs[s] = collections.OrderedDict([("PERCENT_DUPLICATION", picard[s])])

    qualimap_raw, qualimap_gs = collections.OrderedDict(), collections.OrderedDict()
    for s in samples6:
        aligned = star_in[s][1] + (star_in[s][2] or 0)
        qualimap_raw[s] = collections.OrderedDict([
            ("bam_file", "%s/work/5e/7a91/%s.markdup.sorted.bam" % (SYN, s)), ("reads_aligned", aligned),
            ("total_alignments", aligned + round(aligned * 0.08)), ("non_unique_alignments", round(aligned * 0.08)),
            ("reads_aligned_genes", round(aligned * 0.86)), ("ambiguous_alignments", round(aligned * 0.02)),
            ("not_aligned", 0), ("5_3_bias", 1.08), ("exonic", round(aligned * 0.78)),
            ("intronic", round(aligned * 0.15)), ("intergenic", round(aligned * 0.07))])
        qualimap_gs[s] = collections.OrderedDict([("5_3_bias", 1.08), ("reads_aligned", aligned)])

    rseqc_raw = collections.OrderedDict(
        (s, collections.OrderedDict([("pe_sense", 0.0213), ("pe_antisense", 0.9581), ("failed", 0.0206)]))
        for s in samples6)

    kraken_raw = collections.OrderedDict((s, kraken_ranks(*v)) for s, v in kraken_in.items())
    kraken_gs, top_taxa = kraken_general_stats(kraken_raw)

    general = collections.OrderedDict([
        ("fastqc_raw", fastqc(fastp_samples, False)), ("fastp", fastp_gs),
        ("fastqc_trimmed", fastqc(samples6, True)), ("star", star_gs), ("salmon", salmon_gs),
        ("samtools", samtools_gs), ("picard", picard_gs), ("qualimap", qualimap_gs), ("kraken", kraken_gs)])

    def header(title, description, namespace, suffix=None):
        h = collections.OrderedDict([("title", title), ("description", description), ("namespace", namespace)])
        if suffix:
            h["suffix"] = suffix
        return h

    headers = collections.OrderedDict([
        ("fastqc_raw", collections.OrderedDict([
            ("percent_duplicates", header("Dups", "% Duplicate Reads", "FastQC (raw)", "%")),
            ("percent_gc", header("GC", "Average % GC Content", "FastQC (raw)", "%")),
            ("total_sequences", header("Seqs", "Total Sequences", "FastQC (raw)"))])),
        ("fastp", collections.OrderedDict([
            ("pct_duplication", header("% Dup", "Duplication rate", "fastp", "%")),
            ("after_filtering_q30_rate", header("% Q30", "Q30 rate after filtering", "fastp")),
            ("filtering_result_passed_filter_reads", header("Reads After Filtering", "Total reads after filtering",
                                                            "fastp"))])),
        ("fastqc_trimmed", collections.OrderedDict([
            ("percent_duplicates", header("Dups", "% Duplicate Reads", "FastQC (trimmed)", "%")),
            ("total_sequences", header("Seqs", "Total Sequences", "FastQC (trimmed)"))])),
        ("star", collections.OrderedDict([
            ("total_reads", header("Total reads", "Number of input reads", "STAR")),
            ("mapped", header("Aligned", "Mapped reads", "STAR")),
            ("mapped_percent", header("Aligned", "% Mapped reads", "STAR", "%")),
            ("uniquely_mapped", header("Uniq aligned", "Uniquely mapped reads", "STAR")),
            ("uniquely_mapped_percent", header("Uniq aligned", "% Uniquely mapped reads", "STAR", "%")),
            ("multimapped", header("Multimapped", "Multiple mapped reads", "STAR"))])),
        ("salmon", collections.OrderedDict([
            ("percent_mapped", header("% Aligned", "% Mapped reads", "Salmon", "%")),
            ("num_mapped", header("M Aligned", "Mapped reads", "Salmon"))])),
        ("samtools", collections.OrderedDict([
            ("reads_mapped_percent", header("% Mapped", "% Mapped reads", "Samtools", "%")),
            ("error_rate", header("Error rate", "Error rate", "Samtools"))])),
        ("picard", collections.OrderedDict([
            ("PERCENT_DUPLICATION", header("% Dups", "MarkDuplicates - Percent Duplication", "Picard"))])),
        ("qualimap", collections.OrderedDict([
            ("5_3_bias", header("5'-3' bias", "5'-3' bias", "QualiMap")),
            ("reads_aligned", header("Aligned", "Reads aligned", "QualiMap"))])),
        ("kraken", collections.OrderedDict([
            ("pct_top_one", header(top_taxa[0], "Percentage of reads that were the top species over all samples "
                                   "(%s)" % top_taxa[0], "Kraken", "%")),
            ("pct_top_n", header("Top 5 species", "Percentage of reads that were classified by one of the top-5 "
                                 "species (%s)" % ", ".join(top_taxa), "Kraken", "%")),
            ("pct_unclassified", header("Unclassified", "Percentage of reads that were unclassified", "Kraken",
                                        "%"))])),
    ])

    def sources(module, section, samples, pattern):
        return {module: {section: collections.OrderedDict((s, pattern % s) for s in samples)}}

    data_sources = collections.OrderedDict()
    data_sources.update(sources("FastQC (raw)", "all_sections", samples6,
                                SYN + "/work/0a/11aa/%s_raw_fastqc.zip"))
    data_sources.update(sources("fastp", "all_sections", samples6, SYN + "/work/1b/22bb/%s.fastp.json"))
    data_sources.update(sources("FastQC (trimmed)", "all_sections", samples6,
                                SYN + "/work/2c/33cc/%s_trimmed_fastqc.zip"))
    data_sources.update(sources("STAR", "all_sections", samples6, SYN + "/work/3d/44dd/%s.Log.final.out"))
    data_sources.update(sources("Salmon", "meta", list(salmon_raw), SYN + "/work/4e/55ee/%s/aux_info/meta_info.json"))
    data_sources.update(sources("Samtools", "stats", samples6, SYN + "/work/5f/66ff/%s.sorted.bam.stats"))
    data_sources.update(sources("Picard", "markdups", list(picard_raw), SYN + "/work/6a/77aa/%s.MarkDuplicates.metrics.txt"))
    data_sources.update(sources("QualiMap", "rnaseq", samples6, SYN + "/work/7b/88bb/%s/rnaseq_qc_results.txt"))
    data_sources.update(sources("Kraken", "kraken", list(kraken_raw), SYN + "/work/8c/99cc/%s.kraken2.report.txt"))

    doc = collections.OrderedDict([
        ("report_multiqc_command", "multiqc --force --config multiqc_config.yml --filename multiqc_report.html ."),
        ("report_data_sources", data_sources),
        ("report_general_stats_data", general),
        ("report_general_stats_headers", headers),
        ("report_creation_date", "2026-12-07, 12:00 UTC"),
        ("report_plot_data", collections.OrderedDict()),
        ("config_analysis_dir", ["."]),
        ("config_git_hash", None),
        ("config_intro_text", "Synthetic MAGIC RNA-seq QC report (test fixture)."),
        ("config_report_comment", ""),
        ("config_report_header_info", None),
        ("config_script_path", SYN + "/opt/conda/lib/python3.12/site-packages/multiqc"),
        ("config_short_version", "1.35"),
        ("config_subtitle", "Synthetic fixture"),
        ("config_title", "MAGIC RNA-seq"),
        ("config_version", "1.35"),
        ("config_output_dir", SYN + "/work/9d/aadd/multiqc"),
        ("config_sample_names_rename", []),
        ("config_sample_names_rename_buttons", []),
        ("config_analysis_dir_abs", [SYN + "/work/9d/aadd"]),
        ("report_saved_raw_data", collections.OrderedDict([
            ("multiqc_fastp", fastp_raw), ("multiqc_star", star_raw), ("multiqc_salmon", salmon_raw),
            ("multiqc_picard_dups", picard_raw), ("multiqc_rseqc_infer_experiment", rseqc_raw),
            ("qualimap_rnaseq_genome_results", qualimap_raw), ("multiqc_kraken", kraken_raw)])),
    ])
    return doc


def multiqc_without_kraken(doc):
    doc = json.loads(json.dumps(doc))
    del doc["report_general_stats_data"]["kraken"]
    del doc["report_general_stats_headers"]["kraken"]
    del doc["report_data_sources"]["Kraken"]
    del doc["report_saved_raw_data"]["multiqc_kraken"]
    return doc


def build_multiqc(files):
    main = multiqc_main()
    files["fixtures/multiqc_data/multiqc_data.json"] = json_bytes(main)
    no_raw = json.loads(json.dumps(main))
    del no_raw["report_saved_raw_data"]
    files["fixtures/multiqc_data_no_raw/multiqc_data.json"] = json_bytes(no_raw)
    files["fixtures/multiqc_data_no_kraken/multiqc_data.json"] = json_bytes(multiqc_without_kraken(main))
    files["fixtures/multiqc_data_hostile_ids/multiqc_data.json"] = json_bytes(multiqc_main(with_hostile=True))


def build_sample_status(files):
    header = "sample\tstage\treason"
    files["fixtures/sample_status/one_dropped/failed_samples.tsv"] = csv_text([header, "PRJ042_S07\ttrimming\tno_reads"])
    files["fixtures/sample_status/none_dropped/failed_samples.tsv"] = csv_text([header])
    files["fixtures/sample_status/hostile_id/failed_samples.tsv"] = csv_text(
        [header, "PRJ042_S07\ttrimming\tno_reads", "%s\tfiltering\tno_reads" % HOSTILE_SAMPLE])


# ============================================================================================
# Checks (--check)
# ============================================================================================

def flag(value, passing, warning):
    if value is None:
        return "na"
    return "pass" if value >= passing else "warn" if value >= warning else "fail"


EXPECTED_FLAGS = {
    "PRJ042_S01": ("pass", "pass", "pass"), "PRJ042_S02": ("warn", "warn", "pass"),
    "PRJ042_S03": ("fail", "warn", "warn"), "PRJ042_S04": ("pass", "fail", "pass"),
    "PRJ042_S05": ("pass", "na", "na"), "PRJ042_S06": ("pass", "pass", "fail"),
}


def check_multiqc(root, problems):
    def load(name):
        with open(os.path.join(root, "fixtures", name, "multiqc_data.json"), encoding="utf-8") as handle:
            text = handle.read()
        doc = json.loads(text, parse_constant=lambda c: (_ for _ in ()).throw(ValueError(c)))
        return text, doc

    variants = {}
    for name in ("multiqc_data", "multiqc_data_no_raw", "multiqc_data_no_kraken", "multiqc_data_hostile_ids"):
        text, doc = load(name)
        variants[name] = (text, doc)
        expected_keys = 20 if name.endswith("no_raw") else 21
        if len(doc) != expected_keys:
            problems.append("%s: %d top-level keys, expected %d" % (name, len(doc), expected_keys))
        if "reads_after_trimming" in text or '"aligned_reads"' in text:
            problems.append("%s: contains reads_after_trimming or an aligned_reads key" % name)
        star = doc["report_general_stats_data"]["star"]
        n_expected = 7 if name.endswith("hostile_ids") else 6
        tables = [star] + ([doc["report_saved_raw_data"]["multiqc_star"]] if "report_saved_raw_data" in doc else [])
        for table in tables:
            if len(table) != n_expected:
                problems.append("%s: %d STAR samples" % (name, len(table)))
            for s, rec in table.items():
                if "uniquely_mapped" not in rec or "total_reads" not in rec:
                    problems.append("%s: %s lacks uniquely_mapped/total_reads" % (name, s))
                if ("multimapped" in rec) == (s == "PRJ042_S05"):
                    problems.append("%s: %s multimapped presence wrong" % (name, s))
        if '"PRJ042_S05"' in text and re.search(r'"PRJ042_S05": \{[^{}]*"multimapped', text):
            problems.append("%s: PRJ042_S05 has a multimapped key" % name)
        if name.endswith("no_kraken") and "kraken" in text.lower():
            problems.append("multiqc_data_no_kraken mentions kraken")
        if not name.endswith("no_kraken") and HOSTILE_TAXON not in text:
            problems.append("%s: hostile taxon missing" % name)
        # where S07 occurs
        places = []
        for section, data in doc["report_general_stats_data"].items():
            if "PRJ042_S07" in data:
                places.append(section)
        for table, data in doc.get("report_saved_raw_data", {}).items():
            if "PRJ042_S07" in data:
                places.append(table)
        if text.count('"PRJ042_S07"') != len(places):
            problems.append("%s: PRJ042_S07 occurs outside the expected sections" % name)
        expected_places = ["fastqc_raw", "fastp"] + ([] if name.endswith("no_raw") else ["multiqc_fastp"])
        if places != expected_places:
            problems.append("%s: PRJ042_S07 in %s" % (name, places))
        gs = doc["report_general_stats_data"]
        for section in ("salmon", "picard"):
            if "PRJ042_S05" in gs[section]:
                problems.append("%s: PRJ042_S05 in %s" % (name, section))
        if "kraken" in gs and "PRJ042_S06" in gs["kraken"]:
            problems.append("%s: PRJ042_S06 in kraken" % name)
        raw = doc.get("report_saved_raw_data", {})
        if "multiqc_kraken" in raw:
            if "U" in raw["multiqc_kraken"]["PRJ042_S03"]:
                problems.append("%s: PRJ042_S03 has a U entry" % name)
            if "pct_unclassified" in gs["kraken"]["PRJ042_S03"]:
                problems.append("%s: PRJ042_S03 has pct_unclassified" % name)

    # threshold coverage and decoys on the main fixture
    _, doc = variants["multiqc_data"]
    g = doc["report_general_stats_data"]
    seen = {"alignment": set(), "depth": set(), "quant": set()}
    for s in sorted(g["star"]):
        st = g["star"][s]
        u, m = st.get("uniquely_mapped"), st.get("multimapped")
        aligned = None if u is None or m is None else u + m
        flags = (flag(st.get("uniquely_mapped_percent"), 80, 50), flag(aligned, 30000000, 5000000),
                 flag(g["salmon"].get(s, {}).get("percent_mapped"), 75, 50))
        if flags != EXPECTED_FLAGS[s]:
            problems.append("flags of %s are %s, expected %s" % (s, flags, EXPECTED_FLAGS[s]))
        for key, value in zip(("alignment", "depth", "quant"), flags):
            seen[key].add(value)
        fastp = g["fastp"][s]["filtering_result_passed_filter_reads"]
        if fastp != 2 * st["total_reads"]:
            problems.append("%s: fastp count is not twice STAR total_reads" % s)
        if st["uniquely_mapped"] != round(st["total_reads"] * st["uniquely_mapped_percent"] / 100):
            problems.append("%s: uniquely_mapped inconsistent with total_reads and percent" % s)
        if m is not None and u + m > st["total_reads"]:
            problems.append("%s: aligned reads exceed total_reads" % s)
        if "mapped" in st and (st["mapped"] != u + m):
            problems.append("%s: STAR mapped is not uniquely_mapped + multimapped" % s)
        decoys = (flag(st["total_reads"], 30000000, 5000000), flag(fastp, 30000000, 5000000))
        if s in ("PRJ042_S02", "PRJ042_S04") and flags[1] in decoys:
            problems.append("%s: a decoy gives the same depth flag" % s)
        if s in ("PRJ042_S03", "PRJ042_S06") and flag(u, 30000000, 5000000) == flags[1]:
            problems.append("%s: uniquely_mapped alone gives the same depth flag" % s)
    for key, values in seen.items():
        if not {"pass", "warn", "fail"} <= values:
            problems.append("metric %s does not show pass, warn and fail: %s" % (key, sorted(values)))
    boundaries = {("PRJ042_S06", "uniquely_mapped_percent"): 80.0, ("PRJ042_S04", "percent_mapped"): 75.0,
                  ("PRJ042_S03", "percent_mapped"): 50.0}
    for (s, key), value in boundaries.items():
        section = "salmon" if key == "percent_mapped" else "star"
        if g[section][s][key] != value:
            problems.append("boundary value %s %s is not %s" % (s, key, value))


DESEQ2_ORDER = ["samples_missing_from_matrix", "design_unfittable_after_drop", "__rows__", "batch_",
                "dispersion_fit_fallback", "vst_small_matrix_fallback", "vst_log2_fallback", "__tail__"]


def warning_rank(warning, contrast_rows):
    code, _, detail = warning.partition(":")
    row = contrast_rows.index(detail) if detail in contrast_rows else -1
    if code in ("samples_missing_from_matrix", "design_unfittable_after_drop"):
        return (DESEQ2_ORDER.index(code),)
    if code.startswith("contrast_skipped_") or code == "low_replication":
        return (2, row)
    if code.startswith("batch_"):
        return (3,)
    if code in ("dispersion_fit_fallback", "vst_small_matrix_fallback", "vst_log2_fallback"):
        return (DESEQ2_ORDER.index(code),)
    if code in ("apeglm_fallback_ashr", "no_degs"):
        return (7, row, 0 if code == "apeglm_fallback_ashr" else 1)
    return (99,)


def check_bundles(root, problems):
    base = os.path.join(root, "fixtures", "bundles_synthetic")
    for manifest_path in sorted(_walk(base, "manifest.json")):
        with open(manifest_path, encoding="utf-8") as handle:
            m = json.load(handle)
        rel = os.path.relpath(manifest_path, base)
        groups = [g["group"] for g in m.get("metrics", {}).get("replicate_correlation", [])]
        if groups != sorted(groups):
            problems.append("%s: replicate_correlation not in C-locale order" % rel)
        if m["module"] == "deseq2":
            resolved = os.path.join(os.path.dirname(manifest_path), "tables", "PRJ042.contrasts.resolved.tsv")
            with open(resolved, encoding="utf-8") as handle:
                rows = [line.split("\t") for line in handle.read().splitlines()[1:]]
            ids = [r[0] for r in rows]
            ranks = [warning_rank(w, ids) for w in m["warnings"]]
            if ranks != sorted(ranks) or (99,) in ranks:
                problems.append("%s: warnings not in DESEQ2 order: %s" % (rel, m["warnings"]))
            for w in m["warnings"]:
                if w.startswith("contrast_skipped_"):
                    cid = w.split(":", 1)[1]
                    row = rows[ids.index(cid)]
                    tested = [c["contrast_id"] for c in m["metrics"]["contrasts"]]
                    results = os.path.join(os.path.dirname(manifest_path), "tables",
                                           "PRJ042.%s.deseq2.results.tsv" % cid)
                    if row[7] != "skipped" or cid in tested or os.path.exists(results):
                        problems.append("%s: skipped contrast %s is not carried consistently" % (rel, cid))


def _walk(base, name):
    for dirpath, _, filenames in os.walk(base):
        if name in filenames:
            yield os.path.join(dirpath, name)


def check_inputs(root, problems):
    inputs = os.path.join(root, "inputs")
    for dirpath, _, filenames in os.walk(inputs):
        for f in filenames:
            path = os.path.join(dirpath, f)
            sep = "," if f.endswith(".csv") else "\t"
            with open(path, encoding="utf-8") as handle:
                lines = handle.read().split("\n")
            header = lines[0].split(sep)
            rows = [line.split(sep) for line in lines[1:] if line]
            if f.endswith("metadata.csv"):
                for col in header:
                    if not COLUMN_RE.match(col):
                        problems.append("%s: bad column name %r" % (f, col))
                for row in rows:
                    if not ID_RE.match(row[0]):
                        problems.append("%s: bad sample ID %r" % (f, row[0]))
            if f.endswith("contrasts.csv"):
                if lines[0] != CONTRASTS_HEADER:
                    problems.append("%s: header differs" % f)
                for row in rows:
                    if not ID_RE.match(row[0]):
                        problems.append("%s: bad contrast ID %r" % (f, row[0]))
            if f.endswith("counts.tsv"):
                samples = header[2:]
                if samples != sorted(samples) or not all(ID_RE.match(s) for s in samples):
                    problems.append("%s: sample columns not sorted IDs" % f)
    with open(os.path.join(inputs, "two_factor.contrasts.csv"), encoding="utf-8") as handle:
        if handle.read().splitlines()[1:] != TWO_FACTOR_ROWS:
            problems.append("two_factor.contrasts.csv rows differ")
    genes = {}
    for cohort in ("A", "B"):
        with open(os.path.join(inputs, "two_cohort", "cohort_%s.counts.tsv" % cohort), encoding="utf-8") as handle:
            genes[cohort] = {line.split("\t")[0] for line in handle.read().splitlines()[1:]}
    if (len(genes["A"]), len(genes["B"]), len(genes["A"] & genes["B"])) != (700, 500, 200):
        problems.append("cohort gene counts are not 700 / 500 / 200 shared")
    toys = sorted(f for f in os.listdir(inputs) if f.startswith("human_toy"))
    if toys != ["human_toy.treated_vs_control.deseq2.results.tsv"]:
        problems.append("unexpected human_toy files: %s" % toys)


# ============================================================================================
# Main
# ============================================================================================

def generate(src):
    files = collections.OrderedDict()
    build_inputs(src, files)
    build_bundles(files)
    build_multiqc(files)
    build_sample_status(files)
    for rel, data in files.items():
        assert rel.startswith(("inputs/", "fixtures/")), rel
        assert len(data) < 10 * 1024 * 1024, rel
    return files


def write_tree(root, files):
    for rel, data in files.items():
        target = os.path.join(root, rel)
        os.makedirs(os.path.dirname(target), exist_ok=True)
        with open(target, "wb") as handle:
            handle.write(data)


def committed_files(root):
    found = set()
    for top in ("inputs", "fixtures"):
        for dirpath, _, filenames in os.walk(os.path.join(root, top)):
            for f in filenames:
                rel = os.path.relpath(os.path.join(dirpath, f), root).replace(os.sep, "/")
                if f != "README.md":
                    found.add(rel)
    return found


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--check", action="store_true", help="compare a fresh derivation with the committed files")
    parser.add_argument("--sources", help="directory holding the four source files (skips the download)")
    args = parser.parse_args(argv)
    with tempfile.TemporaryDirectory(prefix="make_de_fixtures_") as tmp:
        src_dir = os.path.join(tmp, "sources")
        os.makedirs(src_dir)
        src = fetch_sources(src_dir, args.sources)
        files = generate(src)
        if not args.check:
            write_tree(DE_ROOT, files)
            print("make_de_fixtures: wrote %d files under %s" % (len(files), DE_ROOT))
            return 0
        problems = []
        fresh = os.path.join(tmp, "fresh")
        write_tree(fresh, files)
        for rel, data in files.items():
            path = os.path.join(DE_ROOT, rel)
            if not os.path.isfile(path):
                problems.append("missing: %s" % rel)
            elif open(path, "rb").read() != data:
                problems.append("differs: %s" % rel)
        for rel in sorted(committed_files(DE_ROOT) - set(files)):
            problems.append("not produced by the generator: %s" % rel)
        check_inputs(fresh, problems)
        check_bundles(fresh, problems)
        check_multiqc(fresh, problems)
    for line in problems:
        print("make_de_fixtures --check: " + line)
    print("make_de_fixtures --check: %s (%d files compared)" % ("FAILED" if problems else "OK", len(files)))
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
