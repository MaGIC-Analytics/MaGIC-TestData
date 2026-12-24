"""Shared synthetic content of the scrnaseq/pipeline fixtures (Python standard library only).

Imported by make_text_fixtures.py (host Python) and make_hdf5_fixtures.py (Python tier
image), so that the placeholder reference, the gene list and every count matrix are the
same in the text and in the HDF5 files.

Every random stream is a random.Random seeded with the string "42:<label>": the seed is 42
and the label names the artifact, so adding an artifact never shifts the content of another.
"""

import math
import random

SEED = 42

# Placeholder reference: two contigs, one of them mitochondrial, and one transgene contig.
GENOME_CONTIGS = [("chrP1", 3000), ("chrM", 800)]
TRANSGENE_CONTIG = ("placeholder_transgene", 720)

# gene_id, gene_name, contig, strand, exons (1-based, inclusive)
GENES = [
    ("PHG0001", "GENE1", "chrP1", "+", [(101, 300), (401, 600)]),
    ("PHG0002", "GENE2", "chrP1", "-", [(701, 1000)]),
    ("PHG0003", "GENE3", "chrP1", "+", [(1101, 1250), (1351, 1500)]),
    ("PHG0004", "GENE4", "chrP1", "-", [(1601, 1800), (1901, 2100)]),
    ("PHG0005", "GENE5", "chrP1", "+", [(2201, 2500)]),
    ("PHG0006", "GENE6", "chrP1", "-", [(2601, 2900)]),
    ("PHG0007", "MT-GENE7", "chrM", "+", [(51, 350)]),
    ("PHG0008", "MT-GENE8", "chrM", "-", [(451, 750)]),
]
TRANSGENE = ("PHTG0001", "TRANSGENE1", "placeholder_transgene", "+", [(1, 720)])

# Features of every synthetic matrix: the genome genes, then the transgene.
GEX_FEATURES = [(g[0], g[1], "Gene Expression") for g in GENES + [TRANSGENE]]
# Mean count per cell of each feature (the mitochondrial genes low, the transgene medium).
GEX_RATES = [3.0, 2.0, 1.5, 1.0, 0.8, 0.5, 0.4, 0.3, 1.2]

BASES = "ACGT"

# Name and version of the placeholder reference: the genome value of every matrix here and
# the header of the custom probe set.
REFERENCE_NAME = "placeholder"
REFERENCE_VERSION = "placeholder"


def rng(label):
    """Random stream for one artifact."""
    return random.Random(f"{SEED}:{label}")


def sequence(label, length):
    r = rng(label)
    return "".join(r.choice(BASES) for _ in range(length))


# Feature reference: surface proteins and hashtags are both "Antibody Capture", as Cell
# Ranger declares hashtags. Columns id, name, read, pattern, sequence, feature_type.
FEATURE_READ = "R2"
FEATURE_PATTERN = "5PNNNNNNNNNN(BC)"
CSP_IDS = ["CSP_A", "CSP_B", "CSP_C"]
HTO_IDS = ["HTO_A", "HTO_B"]


def feature_reference(ids, label):
    return [(fid, fid, FEATURE_READ, FEATURE_PATTERN, sequence(f"{label}:{fid}", 15),
             "Antibody Capture") for fid in ids]


FEATURE_REFERENCE = feature_reference(CSP_IDS + HTO_IDS, "feature_ref")
FEATURE_REFERENCE_OVERRIDE = feature_reference(["CSP_D", "CSP_E"], "feature_ref_override")

CSP_FEATURES = [(f, f, "Antibody Capture") for f in CSP_IDS]
HTO_FEATURES = [(f, f, "Antibody Capture") for f in HTO_IDS]
# Mean count per cell of each surface protein
CSP_RATES = [20.0, 8.0, 3.0]


def genome_sequences():
    return [(name, sequence(f"genome:{name}", length)) for name, length in GENOME_CONTIGS]


def transgene_sequence():
    name, length = TRANSGENE_CONTIG
    return name, sequence(f"transgene:{name}", length)


def poisson(r, lam):
    """Knuth's method; enough for the small means used here."""
    limit = math.exp(-lam)
    k, p = 0, 1.0
    while True:
        p *= r.random()
        if p <= limit:
            return k
        k += 1


def barcodes_10x(label, n):
    """n distinct 16-nt barcodes with the gem-group suffix -1, sorted."""
    r = rng(f"barcodes:{label}")
    seen = set()
    while len(seen) < n:
        seen.add("".join(r.choice(BASES) for _ in range(16)))
    return [f"{b}-1" for b in sorted(seen)]


def count_matrix(label, n_cells, rates, scale=1.0):
    """Cells x features list of integer lists; every cell has at least one count."""
    r = rng(f"counts:{label}")
    rows = []
    for _ in range(n_cells):
        while True:
            row = [poisson(r, lam * scale) for lam in rates]
            if sum(row) > 0:
                break
        rows.append(row)
    return rows


def empty_droplets(label, n_cells, n_features):
    """Background barcodes of a raw matrix: at most one count each, some none."""
    r = rng(f"empty:{label}")
    rows = []
    for _ in range(n_cells):
        row = [0] * n_features
        if r.random() < 0.5:
            row[r.randrange(n_features)] = 1
        rows.append(row)
    return rows


# --- the matrices every generator agrees on -------------------------------------------------

def tenx_sample(label, n_cells):
    """(barcodes, features, cells x features counts) of one 10x-style filtered matrix."""
    return barcodes_10x(label, n_cells), GEX_FEATURES, count_matrix(label, n_cells, GEX_RATES)


def tenx_raw(label, n_cells, n_empty):
    """Raw matrix: the filtered cells of tenx_sample(label, n_cells) plus background barcodes."""
    cells, features, counts = tenx_sample(label, n_cells)
    empty_bc = [b for b in barcodes_10x(f"{label}:raw", n_cells + n_empty) if b not in cells]
    empty_bc = empty_bc[:n_empty]
    empty = empty_droplets(label, len(empty_bc), len(features))
    pairs = sorted(zip(cells + empty_bc, counts + empty))
    return [p[0] for p in pairs], features, [p[1] for p in pairs]


def cell_barcodes(label, n):
    """n distinct 16-nt cell barcodes (no gem-group suffix), sorted: the barcodes of the
    placeholder reads of one 10x library."""
    r = rng(f"cell_barcodes:{label}")
    seen = set()
    while len(seen) < n:
        seen.add("".join(r.choice(BASES) for _ in range(16)))
    return sorted(seen)


# Calls of Cell Ranger's hashtag assignment table: a tag name, Multiplet, Blank, Unassigned.
HTO_CALLS = ("HTO_A", "HTO_B", "HTO_A", "HTO_B", "HTO_A", "HTO_B",
             "Multiplet", "Blank", "Unassigned")
# Mean hashtag counts (HTO_A, HTO_B) per call
HTO_MEANS = {"HTO_A": (40.0, 2.0), "HTO_B": (2.0, 40.0), "Multiplet": (40.0, 40.0),
             "Blank": (1.0, 1.0), "Unassigned": (12.0, 8.0)}


def hto_counts(label, barcodes):
    """Hashtag counts [HTO_A, HTO_B] per cell and its call (cycling through HTO_CALLS)."""
    r = rng(f"hto:{label}")
    out = []
    for i, _ in enumerate(barcodes):
        kind = HTO_CALLS[i % len(HTO_CALLS)]
        out.append(([poisson(r, m) for m in HTO_MEANS[kind]], kind))
    return out


def csp_counts(label, n_cells):
    """Surface-protein counts [CSP_A, CSP_B, CSP_C] per cell of tenx_sample(label, n_cells)."""
    return count_matrix(f"{label}:csp", n_cells, CSP_RATES)


def hashed_pool(label, n_cells):
    """(barcodes, features, counts) of a hashed pool as Cell Ranger writes it: the genes, then
    surface proteins and hashtags together, all of them "Antibody Capture"."""
    barcodes, genes, gex = tenx_sample(label, n_cells)
    csp = csp_counts(label, n_cells)
    hto = [h[0] for h in hto_counts(label, barcodes)]
    counts = [g + c + h for g, c, h in zip(gex, csp, hto)]
    return barcodes, genes + CSP_FEATURES + HTO_FEATURES, counts


# Parse plates: 96 wells per round, row-major (A1 = 1, A12 = 12, B1 = 13).
def well_name(index):
    row, col = divmod(index - 1, 12)
    return f"{'ABCDEFGH'[row]}{col + 1}"


def parse_cells(label, n_cells, round1_wells):
    """Parse cells: (bc_wells, round-1 well, round-2 well, round-3 well), sorted, distinct."""
    r = rng(f"parse:{label}")
    seen = set()
    while len(seen) < n_cells:
        w1 = r.choice(round1_wells)
        seen.add((w1, r.randrange(1, 97), r.randrange(1, 97)))
    return [(f"{a:02d}_{b:02d}_{c:02d}", a, b, c) for a, b, c in sorted(seen)]
