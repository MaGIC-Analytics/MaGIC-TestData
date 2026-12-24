"""Write every text fixture of scrnaseq/pipeline (Python standard library only).

Usage: python3 -B make_text_fixtures.py [OUTPUT_ROOT]

OUTPUT_ROOT defaults to the fixture folder (the parent of this script's folder). Writes
fastq/, reference/, the text targets in matrices/, and the tables in input/,
input_matrices/, design/ and invalid/. The HDF5 targets (.h5, .h5ad) are written by
make_hdf5_fixtures.py. Everything is synthetic; repeated runs give identical bytes (gzip
members carry no file name and modification time 0).

Paths inside the tables are relative to the fixture folder.
"""

import gzip
import math
import sys
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import fixture_data as fd  # noqa: E402

ROOT = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent.parent
WRITTEN = []


def write(rel, data):
    path = ROOT / rel
    path.parent.mkdir(parents=True, exist_ok=True)
    if isinstance(data, str):
        data = data.encode("utf-8")
    path.write_bytes(data)
    WRITTEN.append(rel)


def write_gz(rel, text):
    write(rel, gzip.compress(text.encode("utf-8"), compresslevel=9, mtime=0))


def csv(rows):
    return "".join(",".join(str(v) for v in row) + "\n" for row in rows)


# --- placeholder FASTQ ---------------------------------------------------------------------

# name, Illumina sample number, lanes, kind, read 1 length, read 2 length
#   10x:   read 1 = 16-nt cell barcode + 12-nt UMI, read 2 = cDNA (Flex: probe read)
#   parse: read 1 = cDNA, read 2 = barcodes and UMI (the reverse of 10x)
LIBRARIES = [
    ("PRJ042_S01", 1, ("L001", "L002"), "10x", 28, 90),
    ("PRJ042_S02", 2, ("L001", "L002"), "10x", 28, 90),
    ("PRJ042_S03_gex", 3, ("L001",), "10x", 28, 90),
    ("PRJ042_S03_csp", 4, ("L001",), "10x", 28, 90),
    ("PRJ042_S03_vdjt", 5, ("L001",), "10x", 28, 90),
    ("PRJ042_S03_vdjb", 6, ("L001",), "10x", 28, 90),
    ("PRJ042_P01_gex", 7, ("L001",), "10x", 28, 90),
    ("PRJ042_P01_hto", 8, ("L001",), "10x", 28, 90),
    ("PRJ042_S04_c1", 9, ("L001", "L002"), "10x", 28, 90),
    ("PRJ042_S04_c2", 10, ("L001",), "10x", 28, 90),
    ("PRJ042_P02", 11, ("L001",), "10x", 28, 50),
    ("PRJ042_P03", 12, ("L001",), "parse", 100, 86),
    ("PRJ042_S05_gex", 13, ("L001",), "10x", 28, 90),
    ("PRJ042_S05_csp", 14, ("L001", "L002"), "10x", 28, 90),
    ("PRJ042_S06_GEX", 15, ("L001",), "10x", 28, 90),
    ("PRJ042_S13", 16, ("L001",), "10x", 28, 90),
    ("PRJ042_S14", 17, ("L001",), "10x", 28, 90),
    ("PRJ042_S15", 18, ("L001",), "10x", 28, 90),
    ("PRJ042_S16", 19, ("L001",), "10x", 28, 90),
    ("PRJ042_S17", 20, ("L001",), "10x", 28, 90),
]
READS_PER_FILE = 8
CELLS_PER_LIBRARY = 4  # distinct cell barcodes in the reads of one 10x library


def fq(name, lane, read):
    """Fixture-relative path of one placeholder FASTQ file."""
    for lib, number, lanes, *_ in LIBRARIES:
        if lib == name:
            assert lane in lanes, (name, lane)
            return f"fastq/{name}_S{number}_{lane}_R{read}_001.fastq.gz"
    raise KeyError(name)


def fastq_text(label, lane_no, read_no, length, index, barcodes=None):
    """Eight reads; with barcodes, each read starts with one of them (10x read 1)."""
    r = fd.rng(f"fastq:{label}")
    lines = []
    for i in range(READS_PER_FILE):
        head = barcodes[i % len(barcodes)] if barcodes else ""
        seq = head + "".join(r.choice(fd.BASES) for _ in range(length - len(head)))
        lines.append(f"@A00000:1:HPLACEHLD:{lane_no}:1101:{1000 + 10 * i}:1000 {read_no}:N:0:{index}")
        lines.append(seq)
        lines.append("+")
        lines.append("F" * length)
    return "\n".join(lines) + "\n"


def library_barcodes(name):
    return fd.cell_barcodes(name, CELLS_PER_LIBRARY)


def write_fastq():
    for name, number, lanes, kind, len1, len2 in LIBRARIES:
        index = fd.sequence(f"index:{name}", 8)
        bcs = library_barcodes(name) if kind == "10x" else None
        for lane in lanes:
            lane_no = int(lane[1:])
            # read 1 and read 2 come from separate streams; both name the same clusters
            write_gz(fq(name, lane, 1),
                     fastq_text(f"{name}:{lane}:R1", lane_no, 1, len1, index, bcs))
            write_gz(fq(name, lane, 2), fastq_text(f"{name}:{lane}:R2", lane_no, 2, len2, index))


# --- placeholder reference -----------------------------------------------------------------

def fasta(records):
    out = []
    for name, seq in records:
        out.append(f">{name}")
        out.extend(seq[i:i + 60] for i in range(0, len(seq), 60))
    return "\n".join(out) + "\n"


def gtf(genes):
    rows = []
    for gene_id, name, contig, strand, exons in genes:
        tx = gene_id[:-4] + "T" + gene_id[-4:]  # PHG0001 -> PHGT0001, PHTG0001 -> PHTGT0001
        start, end = exons[0][0], exons[-1][1]
        gattr = f'gene_id "{gene_id}"; gene_name "{name}"; gene_biotype "protein_coding";'
        tattr = (f'gene_id "{gene_id}"; transcript_id "{tx}"; gene_name "{name}"; '
                 f'gene_biotype "protein_coding"; transcript_biotype "protein_coding";')
        rows.append([contig, "placeholder", "gene", start, end, ".", strand, ".", gattr])
        rows.append([contig, "placeholder", "transcript", start, end, ".", strand, ".", tattr])
        order = exons if strand == "+" else list(reversed(exons))
        for n, (s, e) in enumerate(order, 1):
            rows.append([contig, "placeholder", "exon", s, e, ".", strand, ".",
                         tattr + f' exon_number "{n}";'])
    return "".join("\t".join(str(v) for v in row) + "\n" for row in rows)


def write_reference():
    write("reference/placeholder_genome.fa", fasta(fd.genome_sequences()))
    write("reference/placeholder_genes.gtf", gtf(fd.GENES))
    tg_name, tg_seq = fd.transgene_sequence()
    write("reference/placeholder_transgene.fa", fasta([(tg_name, tg_seq)]))
    write("reference/placeholder_transgene.gtf", gtf([fd.TRANSGENE]))
    write("reference/placeholder_kraken_db/database100mers.kmer_distrib",
          "mapped_taxid\tgenome_taxids:kmers_mapped:total_genome_kmers\n")

    # Cell barcodes of the placeholder reads of every 10x library, one per line.
    whitelist = sorted({b for name, _, _, kind, _, _ in LIBRARIES if kind == "10x"
                        for b in library_barcodes(name)})
    write("reference/placeholder_whitelist.txt", "".join(b + "\n" for b in whitelist))

    head = [["id", "name", "read", "pattern", "sequence", "feature_type"]]
    write("reference/feature_reference.csv", csv(head + fd.FEATURE_REFERENCE))
    write("reference/feature_reference_override.csv", csv(head + fd.FEATURE_REFERENCE_OVERRIDE))

    # Three 50-nt probes on the transgene: uppercase bases, one probe length, and a header
    # naming the reference they belong to.
    head = ["#probe_set_file_format=3.0", "#panel_name=placeholder custom probes",
            "#panel_type=custom", f"#reference_genome={fd.REFERENCE_NAME}",
            f"#reference_version={fd.REFERENCE_VERSION}"]
    rows = [["gene_id", "probe_seq", "probe_id", "included", "region", "gene_name"]]
    gene_id, gene_name = fd.TRANSGENE[0], fd.TRANSGENE[1]
    for n, start in enumerate((60, 300, 560), 1):
        rows.append([gene_id, tg_seq[start:start + 50], f"{gene_id}|{gene_name}|p{n:02d}",
                     "TRUE", "unspliced", gene_name])
    write("reference/custom_probes.csv", "\n".join(head) + "\n" + csv(rows))


# --- text matrix targets -------------------------------------------------------------------

def mtx(n_rows, n_cols, entries, metadata_json=False):
    """MatrixMarket coordinate text; entries are (row, col, value), 1-based. With
    metadata_json, the comment line Cell Ranger 11 writes after the banner."""
    lines = ["%%MatrixMarket matrix coordinate integer general"]
    if metadata_json:
        lines.append('%metadata_json: {"software_version": "11.0.0", "format_version": 2}')
    lines.append(f"{n_rows} {n_cols} {len(entries)}")
    lines.extend(f"{r} {c} {v}" for r, c, v in entries)
    return "\n".join(lines) + "\n"


def features_by_cells(counts):
    """Feature-major entries (rows = features, columns = cells) of a cells x features list."""
    return [(f + 1, c + 1, v) for c, row in enumerate(counts) for f, v in enumerate(row) if v]


def write_tenx_mtx(folder, prefix, barcodes, features, counts, metadata_json=True,
                   gz=True, genes_tsv=False):
    """One MTX trio. genes_tsv: the older genes.tsv with two columns (id, name) in place of
    features.tsv with three (id, name, feature type)."""
    put, ext = (write_gz, ".gz") if gz else (write, "")
    put(f"{folder}/{prefix}barcodes.tsv{ext}", "".join(b + "\n" for b in barcodes))
    if genes_tsv:
        put(f"{folder}/{prefix}genes.tsv{ext}", "".join(f"{f[0]}\t{f[1]}\n" for f in features))
    else:
        put(f"{folder}/{prefix}features.tsv{ext}",
            "".join("\t".join(f) + "\n" for f in features))
    put(f"{folder}/{prefix}matrix.mtx{ext}",
        mtx(len(features), len(barcodes), features_by_cells(counts), metadata_json))


def feature_table(features, barcodes, counts, sep):
    """Feature-by-cell table: header "feature" and the barcodes; one row per feature (ID)."""
    lines = [sep.join(["feature"] + barcodes)]
    for f, feat in enumerate(features):
        lines.append(sep.join([feat[0]] + [str(row[f]) for row in counts]))
    return "\n".join(lines) + "\n"


# Posteriors (tag A, tag B, Multiplet, Blank) per call of the assignment table
ASSIGNMENT_POSTERIORS = {
    "HTO_A": (0.999, 0.0005, 0.0004, 0.0001),
    "HTO_B": (0.0005, 0.999, 0.0004, 0.0001),
    "Multiplet": (0.001, 0.001, 0.998, 0.0),
    "Blank": (0.0, 0.0, 0.0, 1.0),
    "Unassigned": (0.55, 0.0005, 0.4494, 0.0001),
}


def write_matrices():
    # 10x MTX folder, standard names, as Cell Ranger 11 writes it
    write_tenx_mtx("matrices/PRJ042_S02_filtered_feature_bc_matrix", "",
                   *fd.tenx_sample("PRJ042_S02", 12))
    # 10x MTX folder, GEO sample-prefixed names, without Cell Ranger's metadata line
    write_tenx_mtx("matrices/PRJ042_S03_geo", "GSM0000000_PRJ042_S03_",
                   *fd.tenx_sample("PRJ042_S03", 12), metadata_json=False)
    # 10x MTX folder in the older form: uncompressed files and genes.tsv
    write_tenx_mtx("matrices/PRJ042_S07_mtx_uncompressed", "",
                   *fd.tenx_sample("PRJ042_S07", 12), metadata_json=False, gz=False,
                   genes_tsv=True)
    # 10x MTX folder whose files carry a prefix that is not a GEO accession
    write_tenx_mtx("matrices/PRJ042_S08_prefixed", "PRJ042_S08_",
                   *fd.tenx_sample("PRJ042_S08", 12))
    # One folder holding the MTX trios of two samples (refused: one trio per folder)
    for label in ("PRJ042_S09", "PRJ042_S10"):
        write_tenx_mtx("matrices/geo_two_samples", f"GSM0000000_{label}_",
                       *fd.tenx_sample(label, 12), metadata_json=False)

    # Parse DGE_filtered: count_matrix.mtx is cells x genes (rows are cells).
    # Round-1 wells A1-A6: the wells of PRJ042_S21 in design/sample_map_parse.csv.
    cells = fd.parse_cells("PRJ042_S21", 12, list(range(1, 7)))
    counts = fd.count_matrix("PRJ042_S21", len(cells), fd.GEX_RATES)
    genes = fd.GEX_FEATURES
    entries = [(c + 1, g + 1, v) for c, row in enumerate(counts) for g, v in enumerate(row) if v]
    folder = "matrices/PRJ042_S21/DGE_filtered"
    write(f"{folder}/count_matrix.mtx", mtx(len(cells), len(genes), entries))
    write(f"{folder}/all_genes.csv",
          csv([["gene_id", "gene_name", "genome"]]
              + [[g[0], g[1], fd.REFERENCE_NAME] for g in genes]))
    meta = [["bc_wells", "sample", "species", "gene_count", "tscp_count", "mread_count",
             "bc1_wind", "bc2_wind", "bc3_wind", "bc1_well", "bc2_well", "bc3_well"]]
    for (bc, w1, w2, w3), row in zip(cells, counts):
        tscp = sum(row)
        meta.append([bc, "PRJ042_S21", fd.REFERENCE_NAME, sum(1 for v in row if v), tscp,
                     tscp + 1, w1, w2, w3, fd.well_name(w1), fd.well_name(w2), fd.well_name(w3)])
    write(f"{folder}/cell_metadata.csv", csv(meta))

    # Gene-by-cell counts table: first column gene symbols, one column per cell barcode.
    barcodes, features, counts = fd.tenx_sample("PRJ042_S05", 12)
    lines = ["\t".join(["gene"] + barcodes)]
    for f, feat in enumerate(features):
        lines.append("\t".join([feat[1]] + [str(row[f]) for row in counts]))
    write_gz("matrices/PRJ042_S05.counts.tsv.gz", "\n".join(lines) + "\n")

    # Hashed pool PRJ042_P01 (its .h5, with the hashtags inside, is written by the HDF5
    # generator): the gene-expression part as an MTX folder, the hashtag counts as a separate
    # MTX folder, and Cell Ranger's assignment table.
    barcodes, genes, gex = fd.tenx_sample("PRJ042_P01", 18)
    hto = fd.hto_counts("PRJ042_P01", barcodes)
    write_tenx_mtx("matrices/PRJ042_P01_filtered_feature_bc_matrix", "", barcodes, genes, gex)
    write_tenx_mtx("matrices/PRJ042_P01_hto_matrix", "", barcodes, fd.HTO_FEATURES,
                   [h[0] for h in hto])
    # The same surface-protein and hashtag counts as feature-by-cell tables
    write_gz("matrices/PRJ042_P01.adt_counts.tsv.gz",
             feature_table(fd.CSP_FEATURES, barcodes, fd.csp_counts("PRJ042_P01", 18), "\t"))
    write_gz("matrices/PRJ042_P01.hto_counts.csv.gz",
             feature_table(fd.HTO_FEATURES, barcodes, [h[0] for h in hto], ","))
    tags = fd.HTO_IDS
    rows = [["Row", *tags, "Barcode", "Multiplet", "Blank", "Assignment",
             "Assignment_Probability", *[f"{t}_cnts" for t in tags]]]
    for n, (bc, (umis, call)) in enumerate(zip(barcodes, hto)):
        a, b, multiplet, blank = ASSIGNMENT_POSTERIORS[call]
        rows.append([n, a, b, bc, multiplet, blank, call, max(a, b, multiplet, blank),
                     *[repr(math.log10(u + 1)) for u in umis]])
    write("matrices/PRJ042_P01.assignment_confidence_table.csv", csv(rows))


# --- tables --------------------------------------------------------------------------------

# Long IDs: <sample>__<capture> at exactly 64 characters, and at 65 with both parts valid.
SAMPLE_30 = "PRJ042_S04_0123456789012345678"
SAMPLE_31 = "PRJ042_S04_01234567890123456789"
CAPTURE_32 = "c1_01234567890123456789012345678"
SUBSET_60 = ("T_NK_subset_" + "0123456789" * 6)[:60]
assert len(SAMPLE_30) == 30 and len(SAMPLE_31) == 31 and len(CAPTURE_32) == 32
assert len(SUBSET_60) == 60


def write_input_tables():
    s01 = [("PRJ042_S01", lane) for lane in ("L001", "L002")]
    s02 = [("PRJ042_S02", lane) for lane in ("L001", "L002")]
    s03 = [("PRJ042_S03_gex", "gex"), ("PRJ042_S03_csp", "csp"),
           ("PRJ042_S03_vdjt", "vdj_t"), ("PRJ042_S03_vdjb", "vdj_b")]

    def row(name, lane, *rest):
        return [name, fq(name, lane, 1), fq(name, lane, 2), *rest]

    def row_as(sample, name, lane, *rest):
        """A row whose sample differs from the FASTQ name (capture libraries)."""
        return [sample, fq(name, lane, 1), fq(name, lane, 2), *rest]

    H3 = ["sample", "fastq_1", "fastq_2"]
    H5 = H3 + ["modality", "chemistry"]
    HC = H3 + ["capture"]
    HF = H5 + ["feature_ref"]
    override = "reference/feature_reference_override.csv"

    write("input/gex_two_samples.csv", csv([H3] + [row(n, l) for n, l in s01 + s02]))
    write("input/gex_10x_3p.csv",
          csv([H5] + [row(n, l, "gex", "10x_3p") for n, l in s01 + s02]))
    write("input/starsolo_10x_3p_v3.csv",
          csv([H5] + [row(n, l, "gex", "10x_3p_v3") for n, l in s01 + s02]))
    versioned = [("PRJ042_S13", "10x_3p_v2"), ("PRJ042_S14", "10x_3p_v3"),
                 ("PRJ042_S15", "10x_3p_v4"), ("PRJ042_S16", "10x_5p_v2"),
                 ("PRJ042_S17", "10x_5p_v3")]
    write("input/chemistry_10x_versioned.csv",
          csv([H5] + [row(n, "L001", "gex", c) for n, c in versioned]))
    write("input/suffix_auto.csv",
          csv([H5] + [row(n, "L001", "auto", "auto") for n, _ in s03]))
    write("input/suffix_explicit.csv",
          csv([H5] + [row(n, "L001", m, "auto") for n, m in s03]))
    write("input/suffix_uppercase.csv",
          csv([H5, row("PRJ042_S06_GEX", "L001", "auto", "auto")]))
    write("input/gex_vdj_auto.csv",
          csv([H5, row("PRJ042_S03_gex", "L001", "gex", "auto"),
               row("PRJ042_S03_vdjt", "L001", "vdj_t", "auto")]))
    write("input/hto_pool.csv",
          csv([H5] + [row(n, "L001", "auto", "auto") for n in ("PRJ042_P01_gex", "PRJ042_P01_hto")]))
    write("input/two_captures.csv",
          csv([HC,
               row_as("PRJ042_S04", "PRJ042_S04_c1", "L001", "c1"),
               row_as("PRJ042_S04", "PRJ042_S04_c1", "L002", "c1"),
               row_as("PRJ042_S04", "PRJ042_S04_c2", "L001", "c2")]))
    write("input/capture_id_64_characters.csv",
          csv([HC, row_as(SAMPLE_30, "PRJ042_S04_c1", "L001", CAPTURE_32)]))
    write("input/flex_pool.csv", csv([H5, row("PRJ042_P02", "L001", "gex", "10x_flex")]))
    write("input/parse_v3.csv", csv([H5, row("PRJ042_P03", "L001", "parse_wt", "parse_v3")]))
    write("input/parse_v4.csv", csv([H5, row("PRJ042_P03", "L001", "parse_wt", "parse_v4")]))
    # no modality column: auto resolves to parse_wt through the parse_* chemistry
    write("input/parse_v3_no_modality.csv",
          csv([H3 + ["chemistry"], row("PRJ042_P03", "L001", "parse_v3")]))
    write("input/feature_ref_override.csv",
          csv([HF,
               row("PRJ042_S05_gex", "L001", "auto", "auto", ""),
               row("PRJ042_S05_csp", "L001", "auto", "auto", override),
               row("PRJ042_S05_csp", "L002", "auto", "auto", override)]))

    # invalid: each breaks one rule
    write("invalid/input_suffix_contradicts_modality.csv",
          csv([H5, row("PRJ042_S03_csp", "L001", "gex", "auto")]))
    write("invalid/input_bad_sample_id.csv",
          csv([H3, row_as("PRJ042 S01", "PRJ042_S01", "L001")]))
    write("invalid/input_sample_double_underscore.csv",
          csv([H3, row_as("PRJ042__S01", "PRJ042_S01", "L001")]))
    write("invalid/input_fastq_1_twice.csv",
          csv([H3, row("PRJ042_S01", "L001"),
               ["PRJ042_S02", fq("PRJ042_S01", "L001", 1), fq("PRJ042_S02", "L001", 2)]]))
    write("invalid/input_fastq_2_twice.csv",
          csv([H3, row("PRJ042_S01", "L001"),
               ["PRJ042_S02", fq("PRJ042_S02", "L001", 1), fq("PRJ042_S01", "L001", 2)]]))
    write("invalid/input_fastq_1_equals_fastq_2.csv",
          csv([H3, ["PRJ042_S01", fq("PRJ042_S01", "L001", 1), fq("PRJ042_S01", "L001", 1)]]))
    write("invalid/input_feature_ref_on_gex_row.csv",
          csv([HF, row("PRJ042_S05_gex", "L001", "auto", "auto", override)]))
    write("invalid/input_feature_ref_on_vdj_row.csv",
          csv([HF, row("PRJ042_S03_gex", "L001", "gex", "auto", ""),
               row("PRJ042_S03_vdjt", "L001", "vdj_t", "auto", override)]))
    write("invalid/input_missing_fastq.csv",
          csv([H3, [*row("PRJ042_S01", "L001")[:2], "fastq/PRJ042_S01_S1_L003_R2_001.fastq.gz"]]))
    write("invalid/input_lanes_differ_in_chemistry.csv",
          csv([H5, row("PRJ042_S01", "L001", "gex", "10x_3p"),
               row("PRJ042_S01", "L002", "gex", "10x_5p")]))
    write("invalid/input_lanes_differ_in_feature_ref.csv",
          csv([HF,
               row("PRJ042_S05_gex", "L001", "auto", "auto", ""),
               row("PRJ042_S05_csp", "L001", "auto", "auto", "reference/feature_reference.csv"),
               row("PRJ042_S05_csp", "L002", "auto", "auto", override)]))
    write("invalid/input_vdj_with_3p_chemistry.csv",
          csv([H5, row("PRJ042_S03_gex", "L001", "gex", "10x_3p"),
               row("PRJ042_S03_vdjt", "L001", "vdj_t", "auto")]))
    write("invalid/input_parse_chemistry_written_gex.csv",
          csv([H5, row("PRJ042_P03", "L001", "gex", "parse_v3")]))
    write("invalid/input_parse_auto_chemistry.csv",
          csv([H5, row("PRJ042_P03", "L001", "parse_wt", "auto")]))
    write("invalid/input_capture_bad_pattern.csv",
          csv([HC, row_as("PRJ042_S04", "PRJ042_S04_c1", "L001", "c 1")]))
    write("invalid/input_capture_double_underscore.csv",
          csv([HC, row_as("PRJ042_S04", "PRJ042_S04_c1", "L001", "c__1")]))
    write("invalid/input_capture_id_65_characters.csv",
          csv([HC, row_as(SAMPLE_31, "PRJ042_S04_c1", "L001", CAPTURE_32)]))
    write("invalid/input_modality_not_in_enum.csv",
          csv([H5, row("PRJ042_S01", "L001", "rna", "auto")]))
    write("invalid/input_chemistry_not_in_enum.csv",
          csv([H5, row("PRJ042_S01", "L001", "gex", "10x_3p_v5")]))


def write_matrix_tables():
    h5 = "matrices/PRJ042_S01.filtered_feature_bc_matrix.h5"
    write("input_matrices/10x_h5.csv",
          csv([["sample", "format", "filtered_matrix", "raw_matrix", "chemistry"],
               ["PRJ042_S01", "10x_h5", h5, "matrices/PRJ042_S01.raw_feature_bc_matrix.h5",
                "10x_3p"]]))
    write("input_matrices/10x_mtx.csv",
          csv([["sample", "format", "filtered_matrix"],
               ["PRJ042_S02", "10x_mtx", "matrices/PRJ042_S02_filtered_feature_bc_matrix"],
               ["PRJ042_S03", "10x_mtx", "matrices/PRJ042_S03_geo"]]))
    write("input_matrices/10x_mtx_uncompressed_genes_tsv.csv",
          csv([["sample", "format", "filtered_matrix"],
               ["PRJ042_S07", "10x_mtx", "matrices/PRJ042_S07_mtx_uncompressed"]]))
    write("input_matrices/10x_mtx_custom_prefix.csv",
          csv([["sample", "format", "filtered_matrix"],
               ["PRJ042_S08", "10x_mtx", "matrices/PRJ042_S08_prefixed"]]))
    write("input_matrices/chemistry_values.csv",
          csv([["sample", "format", "filtered_matrix", "chemistry"],
               ["PRJ042_S01", "10x_h5", h5, "10x_3p_v3"],
               ["PRJ042_S02", "10x_mtx", "matrices/PRJ042_S02_filtered_feature_bc_matrix",
                "unknown"]]))
    write("input_matrices/parse_dge.csv",
          csv([["sample", "format", "filtered_matrix", "chemistry"],
               ["PRJ042_S21", "parse_dge", "matrices/PRJ042_S21/DGE_filtered", "parse_v3"]]))
    write("input_matrices/h5ad.csv",
          csv([["sample", "format", "filtered_matrix"],
               ["PRJ042_S04", "h5ad", "matrices/PRJ042_S04.h5ad"]]))
    write("input_matrices/counts_tsv.csv",
          csv([["sample", "format", "filtered_matrix"],
               ["PRJ042_S05", "counts_tsv", "matrices/PRJ042_S05.counts.tsv.gz"]]))

    pool_h5 = "matrices/PRJ042_P01.filtered_feature_bc_matrix.h5"
    pool_mtx = "matrices/PRJ042_P01_filtered_feature_bc_matrix"
    hto_mtx = "matrices/PRJ042_P01_hto_matrix"
    assignments = "matrices/PRJ042_P01.assignment_confidence_table.csv"
    write("input_matrices/hto_pool.csv",
          csv([["sample", "format", "filtered_matrix", "assignments", "chemistry"],
               ["PRJ042_P01", "10x_h5", pool_h5, assignments, "10x_3p"]]))
    HH = ["sample", "format", "filtered_matrix", "hto_matrix", "assignments", "chemistry"]
    separate = ["PRJ042_P01", "10x_mtx", pool_mtx, hto_mtx, assignments, "10x_3p"]
    write("input_matrices/hto_pool_hto_matrix.csv", csv([HH, separate]))
    write("input_matrices/hto_pool_feature_tables.csv",
          csv([["sample", "format", "filtered_matrix", "adt_matrix", "hto_matrix",
                "assignments", "chemistry"],
               ["PRJ042_P01", "10x_mtx", pool_mtx, "matrices/PRJ042_P01.adt_counts.tsv.gz",
                "matrices/PRJ042_P01.hto_counts.csv.gz", assignments, "10x_3p"]]))

    write("invalid/input_matrices_hto_sample_map_without_assignments.csv",
          csv([["sample", "format", "filtered_matrix", "chemistry"],
               ["PRJ042_P01", "10x_h5", pool_h5, "10x_3p"]]))
    write("invalid/input_matrices_hto_matrix_without_sample_map.csv", csv([HH, separate]))
    write("invalid/input_matrices_mtx_two_trios.csv",
          csv([["sample", "format", "filtered_matrix"],
               ["PRJ042_S09", "10x_mtx", "matrices/geo_two_samples"]]))
    write("invalid/input_matrices_parse_dge_with_well_map.csv",
          csv([["sample", "format", "filtered_matrix", "chemistry"],
               ["PRJ042_P03", "parse_dge", "matrices/PRJ042_S21/DGE_filtered", "parse_v3"]]))
    write("invalid/input_matrices_format_not_in_enum.csv",
          csv([["sample", "format", "filtered_matrix"], ["PRJ042_S01", "loom", h5]]))
    write("invalid/input_matrices_chemistry_auto.csv",
          csv([["sample", "format", "filtered_matrix", "chemistry"],
               ["PRJ042_S01", "10x_h5", h5, "auto"]]))
    write("invalid/input_matrices_chemistry_not_in_enum.csv",
          csv([["sample", "format", "filtered_matrix", "chemistry"],
               ["PRJ042_S01", "10x_h5", h5, "10x_3p_v5"]]))
    write("invalid/input_matrices_missing_matrix.csv",
          csv([["sample", "format", "filtered_matrix"],
               ["PRJ042_S01", "10x_h5", "matrices/PRJ042_S09.filtered_feature_bc_matrix.h5"]]))


def write_design_tables():
    SM = ["pool_id", "sample", "demux_type", "barcode_id"]
    flex = [["PRJ042_P02", "PRJ042_S01", "flex_probe", "BC001"],
            ["PRJ042_P02", "PRJ042_S01", "flex_probe", "BC002"],
            ["PRJ042_P02", "PRJ042_S02", "flex_probe", "BC003"]]
    hto = [["PRJ042_P01", "PRJ042_S11", "hto", "HTO_A"],
           ["PRJ042_P01", "PRJ042_S12", "hto", "HTO_B"]]
    # WT_mini: the sample-defining round has the 12 wells of row A
    parse = [["PRJ042_P03", "PRJ042_S21", "parse_well", "A1-A3"],
             ["PRJ042_P03", "PRJ042_S21", "parse_well", "A4-A6"],
             ["PRJ042_P03", "PRJ042_S22", "parse_well", "A7-A12"]]
    # Samples defined over two barcode rounds: round-1 wells, "__", round-2 wells
    parse_two_rounds = [["PRJ042_P03", "PRJ042_S21", "parse_well", "A1-A6__A1:H6"],
                        ["PRJ042_P03", "PRJ042_S22", "parse_well", "A1-A6__A7:H12"]]
    write("design/sample_map_flex.csv", csv([SM] + flex))
    write("design/sample_map_hto.csv", csv([SM] + hto))
    write("design/sample_map_parse.csv", csv([SM] + parse))
    write("design/sample_map_parse_two_rounds.csv", csv([SM] + parse_two_rounds))

    MD = ["sample", "condition", "batch"]
    write("design/metadata.csv",
          csv([MD, ["PRJ042_S01", "control", "b1"], ["PRJ042_S02", "treated", "b1"]]))
    write("design/metadata_hto_pool.csv",
          csv([MD, ["PRJ042_S11", "control", "b1"], ["PRJ042_S12", "treated", "b1"]]))
    write("design/metadata_parse_pool.csv",
          csv([MD, ["PRJ042_S21", "control", "b1"], ["PRJ042_S22", "treated", "b1"]]))
    write("design/metadata_suffix.csv", csv([MD, ["PRJ042_S03", "control", "b1"]]))

    CT = ["contrast_id", "variable", "reference", "target", "formula", "comparison"]
    write("design/contrasts.csv", csv([CT, ["treated_vs_control", "condition", "control",
                                            "treated", "", ""]]))
    SU = ["subset_id", "obs_col", "include_values", "reintegrate", "run_pseudobulk",
          "run_trajectory"]
    t_nk = ["cell_type_consensus", "T cell;NK cell", "true", "true", "false"]
    write("design/subsets.csv",
          csv([SU, ["T_NK"] + t_nk,
               ["clusters_0_1", "leiden_0.5", "0;1", "false", "false", "false"]]))

    write("invalid/sample_map_duplicate_pair.csv",
          csv([SM, flex[0], ["PRJ042_P02", "PRJ042_S02", "flex_probe", "BC001"], flex[2]]))
    write("invalid/sample_map_unknown_pool.csv",
          csv([SM] + [["PRJ042_P09"] + r[1:] for r in hto]))
    write("invalid/sample_map_demux_type_not_in_enum.csv",
          csv([SM] + [r[:2] + ["genotype"] + r[3:] for r in hto]))
    write("invalid/sample_map_pool_double_underscore.csv",
          csv([SM] + [["PRJ042__P01"] + r[1:] for r in hto]))
    write("invalid/sample_map_sample_double_underscore.csv",
          csv([SM, [hto[0][0], "PRJ042__S11", *hto[0][2:]], hto[1]]))
    write("invalid/metadata_pool_ids.csv", csv([MD, ["PRJ042_P01", "control", "b1"]]))
    write("invalid/metadata_suffixed_ids.csv", csv([MD, ["PRJ042_S03_gex", "control", "b1"]]))
    write("invalid/metadata_sample_double_underscore.csv",
          csv([MD, ["PRJ042__S01", "control", "b1"], ["PRJ042_S02", "treated", "b1"]]))
    write("invalid/contrasts_level_missing.csv",
          csv([CT, ["stimulated_vs_control", "condition", "control", "stimulated", "", ""]]))
    write("invalid/contrasts_unknown_variable.csv",
          csv([CT, ["mutant_vs_wildtype", "genotype", "wildtype", "mutant", "", ""]]))
    write("invalid/subsets_bad_id.csv", csv([SU, ["T NK"] + t_nk]))
    write("invalid/subsets_double_underscore.csv", csv([SU, ["T__NK"] + t_nk]))
    write("invalid/subsets_id_60_characters.csv", csv([SU, [SUBSET_60] + t_nk]))
    write("invalid/subsets_bad_boolean.csv",
          csv([SU, ["T_NK", "cell_type_consensus", "T cell;NK cell", "yes", "true", "false"]]))


def main():
    write_fastq()
    write_reference()
    write_matrices()
    write_input_tables()
    write_matrix_tables()
    write_design_tables()
    for rel in sorted(WRITTEN):
        print(rel)


if __name__ == "__main__":
    main()
