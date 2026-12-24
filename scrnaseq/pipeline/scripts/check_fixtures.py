"""Check the scrnaseq/pipeline fixtures (Python standard library only).

Usage: python3 -B check_fixtures.py [--scratch DIR] [--hdf5]

1. Inventory: every file under the fixture folder (README.md aside) is listed in the
   "Inventory" table of README.md with its exact size in bytes, and every listed file exists.
2. Table paths: every path in a table of input/ and input_matrices/ exists (relative to the
   fixture folder). In invalid/, every path exists except in the tables whose name contains
   "_missing_", which must name at least one path that does not exist.
3. Rules that hold without the pipeline: the --input chemistry enum and the
   --input_matrices one differ in exactly "auto" and "unknown"; in every valid table (input/,
   input_matrices/, design/) each ID matches its pattern and holds no "__", each chemistry
   is inside the enum of its table, <sample>__<capture> is at most 64 characters,
   <analysis_id>__<subset_id> is at most 64 with the default analysis ID, no FASTQ path
   appears twice, a feature_ref cell sits only on a csp or hto row, a parse_* chemistry
   sits only on a parse_wt row (written or resolved from auto) and every parse_wt row has
   one, every MTX folder holds exactly one trio, an adt_matrix or hto_matrix file is a .h5
   or a .tsv/.csv table, and sample (matrices) and subset_id (subsets) are unique.
   The tables in invalid/ that stand for one of these rules break it, and only in the named
   column; every other table in invalid/ breaks none of them.
   input/capture_id_64_characters.csv reaches exactly 64; the parse_dge table of invalid/
   names the pool of a parse_well sample map.
4. Reproducibility (with --scratch): make_text_fixtures.py writes into DIR/text, and with
   --hdf5 make_hdf5_fixtures.sh (Docker and the Python tier image) into DIR/hdf5; every file
   written must equal the committed file byte for byte, and every committed data file must be
   written by one of them. DIR must exist; it is not cleaned.

Exits 1 on any failure.
"""

import argparse
import csv
import filecmp
import re
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
FIXTURE = HERE.parent
PATH_COLUMNS = {"fastq_1", "fastq_2", "feature_ref", "filtered_matrix", "raw_matrix",
                "adt_matrix", "hto_matrix", "vdj_dir", "velocity_matrix", "assignments"}
HDF5_SUFFIXES = (".h5", ".h5ad")

# The two chemistry enums: --input (default auto) and --input_matrices (default unknown).
CHEMISTRY_INPUT = {"auto", "10x_3p", "10x_5p", "10x_3p_v2", "10x_3p_v3", "10x_3p_v4",
                   "10x_5p_v2", "10x_5p_v3", "10x_flex",
                   "parse_v1", "parse_v2", "parse_v3", "parse_v4"}
CHEMISTRY_MATRICES = (CHEMISTRY_INPUT - {"auto"}) | {"unknown"}
ID_PATTERN = re.compile(r"^[A-Za-z0-9_.-]{1,64}$")
CAPTURE_PATTERN = re.compile(r"^[A-Za-z0-9_.-]{1,32}$")
JOINED_MAX = 64
DEFAULT_ANALYSIS_ID = "magic_scrnaseq"

# Tables in invalid/ that stand for a rule checked here: (column, rule).
INVALID_RULES = {
    "input_sample_double_underscore.csv": ("sample", "double_underscore"),
    "input_capture_double_underscore.csv": ("capture", "double_underscore"),
    "sample_map_pool_double_underscore.csv": ("pool_id", "double_underscore"),
    "sample_map_sample_double_underscore.csv": ("sample", "double_underscore"),
    "metadata_sample_double_underscore.csv": ("sample", "double_underscore"),
    "subsets_double_underscore.csv": ("subset_id", "double_underscore"),
    "input_chemistry_not_in_enum.csv": ("chemistry", "input_enum"),
    "input_matrices_chemistry_not_in_enum.csv": ("chemistry", "matrices_enum"),
    "input_matrices_chemistry_auto.csv": ("chemistry", "matrices_enum"),
    "input_capture_id_65_characters.csv": ("capture", "capture_id_length"),
    "input_bad_sample_id.csv": ("sample", "pattern"),
    "input_capture_bad_pattern.csv": ("capture", "pattern"),
    "subsets_bad_id.csv": ("subset_id", "pattern"),
    "input_fastq_1_twice.csv": ("fastq_1", "fastq_1_twice"),
    "input_fastq_2_twice.csv": ("fastq_2", "fastq_2_twice"),
    "input_fastq_1_equals_fastq_2.csv": ("fastq_2", "fastq_1_equals_fastq_2"),
    "input_feature_ref_on_gex_row.csv": ("feature_ref", "feature_ref_modality"),
    "input_feature_ref_on_vdj_row.csv": ("feature_ref", "feature_ref_modality"),
    "input_matrices_mtx_two_trios.csv": ("filtered_matrix", "mtx_trios"),
    "input_parse_auto_chemistry.csv": ("chemistry", "parse_chemistry"),
    "input_parse_chemistry_written_gex.csv": ("modality", "parse_modality"),
    "subsets_id_60_characters.csv": ("subset_id", "subset_id_length"),
}


def files_on_disk():
    out = {}
    for p in sorted(FIXTURE.rglob("*")):
        if p.is_file() and "__pycache__" not in p.parts and p.name != "README.md":
            out[p.relative_to(FIXTURE).as_posix()] = p.stat().st_size
    return out


def inventory():
    """{path: bytes} from the rows of the Inventory table: | `path` | bytes | ... |"""
    rows, inside = {}, False
    for line in (FIXTURE / "README.md").read_text(encoding="utf-8").splitlines():
        if line.startswith("## "):
            inside = line.strip() == "## Inventory"
            continue
        if inside and line.startswith("| `"):
            cells = [c.strip() for c in line.strip().strip("|").split("|")]
            rows[cells[0].strip("`")] = int(cells[1].replace(",", ""))
    return rows


def check_inventory(errors):
    disk, listed = files_on_disk(), inventory()
    for path in sorted(set(disk) - set(listed)):
        errors.append(f"inventory: {path} is not listed in README.md")
    for path in sorted(set(listed) - set(disk)):
        errors.append(f"inventory: {path} is listed but does not exist")
    for path in sorted(set(disk) & set(listed)):
        if disk[path] != listed[path]:
            errors.append(f"inventory: {path} has {disk[path]} bytes, README.md says {listed[path]}")
    print(f"inventory: {len(disk)} files on disk, {len(listed)} listed")


def table_paths(table):
    with open(table, newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            for col, value in row.items():
                if col in PATH_COLUMNS and value:
                    yield value


def check_tables(errors):
    n = 0
    for folder in ("input", "input_matrices", "invalid"):
        for table in sorted((FIXTURE / folder).glob("*.csv")):
            n += 1
            rel = table.relative_to(FIXTURE).as_posix()
            missing = [p for p in table_paths(table) if not (FIXTURE / p).exists()]
            if folder == "invalid" and "_missing_" in table.name:
                if not missing:
                    errors.append(f"tables: {rel} should name a path that does not exist")
            elif missing:
                errors.append(f"tables: {rel} names paths that do not exist: {missing}")
    print(f"tables: {n} tables checked")


def table_kind(rel):
    """input, input_matrices, sample_map, metadata, subsets, contrasts (by folder or name)."""
    folder, name = rel.split("/", 1)
    if folder == "input_matrices" or name.startswith("input_matrices_"):
        return "input_matrices"
    if folder == "input" or name.startswith("input_"):
        return "input"
    for kind in ("sample_map", "metadata", "subsets", "contrasts"):
        if name.startswith(kind):
            return kind
    raise ValueError(rel)


SUFFIXES = {"_gex": "gex", "_csp": "csp", "_hto": "hto", "_vdjt": "vdj_t", "_vdjb": "vdj_b"}
FEATURE_REF_MODALITIES = {"csp", "hto"}
MTX_FILE = re.compile(r"^(.*)(matrix\.mtx|barcodes\.tsv|features\.tsv|genes\.tsv)(\.gz)?$")
FEATURE_MATRIX_FILE = re.compile(r"\.(h5|tsv|csv|tsv\.gz|csv\.gz)$")


def is_parse(chemistry):
    return (chemistry or "").startswith("parse_")


def modality(row):
    """Resolved modality of an --input row: the written value, else the name suffix, else
    parse_wt for a parse_* chemistry, else gex (an aligner given as a run option is not
    known here)."""
    written = row.get("modality") or "auto"
    if written != "auto":
        return written
    for suffix, mod in SUFFIXES.items():
        if row["sample"].endswith(suffix):
            return mod
    return "parse_wt" if is_parse(row.get("chemistry")) else "gex"


def mtx_trios(folder):
    """Number of MTX trios (matrix, barcodes, features or genes) in a folder, by prefix."""
    parts = {}
    for f in folder.iterdir():
        m = MTX_FILE.match(f.name)
        if m:
            parts.setdefault(m.group(1), set()).add(m.group(2).replace("genes", "features"))
    return sum(1 for v in parts.values() if v == {"matrix.mtx", "barcodes.tsv", "features.tsv"})


def matrix_problems(row):
    out = []
    folders = ["adt_matrix", "hto_matrix"]
    if row.get("format") == "10x_mtx":
        folders += ["filtered_matrix", "raw_matrix"]
    for col in folders:
        value = row.get(col) or ""
        path = FIXTURE / value
        if not value or not path.exists():
            continue
        if path.is_dir():
            if mtx_trios(path) != 1:
                out.append((col, "mtx_trios", value))
        elif col in ("adt_matrix", "hto_matrix") and not FEATURE_MATRIX_FILE.search(value):
            out.append((col, "feature_matrix_format", value))
    return out


def fastq_problems(rows):
    out, seen1, seen2 = [], set(), set()
    for row in rows:
        r1, r2 = row.get("fastq_1") or "", row.get("fastq_2") or ""
        if r1 and r1 in seen1:
            out.append(("fastq_1", "fastq_1_twice", r1))
        if r2 and r2 in seen2:
            out.append(("fastq_2", "fastq_2_twice", r2))
        if r1 and r1 == r2:
            out.append(("fastq_2", "fastq_1_equals_fastq_2", r2))
        seen1.add(r1)
        seen2.add(r2)
    for path in sorted(seen1 & seen2 - {""}):
        if not any(r.get("fastq_1") == r.get("fastq_2") == path for r in rows):
            out.append(("fastq_2", "fastq_path_twice", path))
    return out


ID_COLUMNS = {"input": ("sample", "capture"), "input_matrices": ("sample",),
              "sample_map": ("pool_id", "sample"), "metadata": ("sample",),
              "subsets": ("subset_id",), "contrasts": ()}


def read_rows(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def rule_problems(kind, rows):
    """Problems of the rules checked here, as (column, rule, value) tuples."""
    out = []
    enum = CHEMISTRY_MATRICES if kind == "input_matrices" else CHEMISTRY_INPUT
    if kind == "input":
        out += fastq_problems(rows)
    unique_col = {"input_matrices": "sample", "subsets": "subset_id"}.get(kind)
    if unique_col:
        values = [row.get(unique_col) for row in rows]
        for value in sorted({v for v in values if values.count(v) > 1}):
            out.append((unique_col, f"{unique_col}_unique", value))
    for row in rows:
        if kind == "input":
            written = row.get("modality") or "auto"
            if written not in ("auto", "parse_wt") and is_parse(row.get("chemistry")):
                out.append(("modality", "parse_modality", row["sample"]))
            if modality(row) == "parse_wt" and not is_parse(row.get("chemistry")):
                out.append(("chemistry", "parse_chemistry", row["sample"]))
        if kind == "input" and row.get("feature_ref") and \
                modality(row) not in FEATURE_REF_MODALITIES:
            out.append(("feature_ref", "feature_ref_modality", row["sample"]))
        if kind == "input_matrices":
            out += matrix_problems(row)
        for col in ID_COLUMNS[kind]:
            value = row.get(col) or ""
            if col == "capture" and not value:
                continue
            pattern = CAPTURE_PATTERN if col == "capture" else ID_PATTERN
            if not pattern.match(value):
                out.append((col, "pattern", value))
            if "__" in value:
                out.append((col, "double_underscore", value))
        if kind in ("input", "input_matrices") and row.get("chemistry"):
            if row["chemistry"] not in enum:
                rule = "matrices_enum" if kind == "input_matrices" else "input_enum"
                out.append(("chemistry", rule, row["chemistry"]))
        if kind == "input" and row.get("capture"):
            joined = f"{row['sample']}__{row['capture']}"
            if len(joined) > JOINED_MAX:
                out.append(("capture", "capture_id_length", joined))
        if kind == "subsets":
            joined = f"{DEFAULT_ANALYSIS_ID}__{row['subset_id']}"
            if len(joined) > JOINED_MAX:
                out.append(("subset_id", "subset_id_length", joined))
    return out


def check_rules(errors):
    if CHEMISTRY_INPUT - CHEMISTRY_MATRICES != {"auto"} or \
            CHEMISTRY_MATRICES - CHEMISTRY_INPUT != {"unknown"}:
        errors.append("rules: the two chemistry enums must differ in exactly auto and unknown")
    n = 0
    for folder in ("input", "input_matrices", "design"):
        for table in sorted((FIXTURE / folder).glob("*.csv")):
            n += 1
            rel = table.relative_to(FIXTURE).as_posix()
            for col, rule, value in rule_problems(table_kind(rel), read_rows(table)):
                errors.append(f"rules: valid table {rel}: {col} {value!r} breaks {rule}")
    for table in sorted((FIXTURE / "invalid").glob("*.csv")):
        if table.name in INVALID_RULES:
            continue
        found = rule_problems(table_kind(f"invalid/{table.name}"), read_rows(table))
        if found:
            errors.append(f"rules: invalid/{table.name} breaks a rule checked here: {found}")
    for name, (col, rule) in sorted(INVALID_RULES.items()):
        table = FIXTURE / "invalid" / name
        if not table.is_file():
            errors.append(f"rules: invalid/{name} does not exist")
            continue
        n += 1
        kind = table_kind(f"invalid/{name}")
        rows = read_rows(table)
        found = rule_problems(kind, rows)
        if not any(c == col and r == rule for c, r, _ in found):
            errors.append(f"rules: invalid/{name} should break {rule} in {col}")
        others = [f for f in found if f[0] != col]
        if others:
            errors.append(f"rules: invalid/{name} breaks more than its rule: {others}")
        if rule in ("capture_id_length", "subset_id_length") and \
                any(r != rule for _, r, _ in found):
            errors.append(f"rules: invalid/{name}: a part is invalid on its own: {found}")
    rows = read_rows(FIXTURE / "input" / "capture_id_64_characters.csv")
    if [len(f"{r['sample']}__{r['capture']}") for r in rows] != [JOINED_MAX]:
        errors.append("rules: input/capture_id_64_characters.csv must join to exactly 64")
    pools = {r["pool_id"] for r in read_rows(FIXTURE / "design" / "sample_map_parse.csv")
             if r["demux_type"] == "parse_well"}
    rows = read_rows(FIXTURE / "invalid" / "input_matrices_parse_dge_with_well_map.csv")
    if not rows or any(r["format"] != "parse_dge" or r["sample"] not in pools for r in rows):
        errors.append("rules: invalid/input_matrices_parse_dge_with_well_map.csv must name "
                      "the pool of design/sample_map_parse.csv in parse_dge rows")
    rows = read_rows(FIXTURE / "invalid" / "subsets_id_60_characters.csv")
    if [len(r["subset_id"]) for r in rows] != [60]:
        errors.append("rules: invalid/subsets_id_60_characters.csv must hold a 60-character ID")
    print(f"rules: {n} tables checked")


def compare_tree(out_dir, label, errors):
    produced = sorted(p.relative_to(out_dir).as_posix() for p in out_dir.rglob("*") if p.is_file())
    for rel in produced:
        committed = FIXTURE / rel
        if not committed.is_file():
            errors.append(f"{label}: {rel} is written but not committed")
        elif not filecmp.cmp(committed, out_dir / rel, shallow=False):
            errors.append(f"{label}: {rel} differs from the committed file")
    print(f"{label}: {len(produced)} files regenerated and compared")
    return set(produced)


def check_reproducible(scratch, hdf5, errors):
    text_dir = scratch / "text"
    text_dir.mkdir(parents=True, exist_ok=True)
    subprocess.run([sys.executable, "-B", str(HERE / "make_text_fixtures.py"), str(text_dir)],
                   check=True, stdout=subprocess.DEVNULL)
    produced = compare_tree(text_dir, "reproducible (text)", errors)
    if hdf5:
        hdf5_dir = scratch / "hdf5"
        hdf5_dir.mkdir(parents=True, exist_ok=True)
        subprocess.run(["bash", str(HERE / "make_hdf5_fixtures.sh"), str(hdf5_dir)],
                       check=True, stdout=subprocess.DEVNULL)
        produced |= compare_tree(hdf5_dir, "reproducible (hdf5)", errors)
    for rel in files_on_disk():
        if rel.startswith("scripts/"):
            continue
        if not hdf5 and rel.endswith(HDF5_SUFFIXES):
            continue
        if rel not in produced:
            errors.append(f"reproducible: {rel} is committed but no generator writes it")


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--scratch", type=Path, help="existing directory for regenerated copies")
    ap.add_argument("--hdf5", action="store_true", help="also regenerate the HDF5 files (Docker)")
    args = ap.parse_args()
    errors = []
    check_inventory(errors)
    check_tables(errors)
    check_rules(errors)
    if args.scratch:
        if not args.scratch.is_dir():
            ap.error(f"--scratch {args.scratch} is not an existing directory")
        check_reproducible(args.scratch.resolve(), args.hdf5, errors)
    elif args.hdf5:
        ap.error("--hdf5 needs --scratch")
    for e in errors:
        print("FAIL", e)
    print("OK" if not errors else f"{len(errors)} problem(s)")
    return 1 if errors else 0


if __name__ == "__main__":
    sys.exit(main())
