"""Check the scrnaseq/annotation fixtures (Python standard library only).

Usage: python3 -B check_annotation_fixtures.py [--scratch DIR]

1. Inventory: every file under the fixture folder (README.md aside) is listed in the
   "Inventory" table of README.md with its exact size in bytes, and every listed file exists.
   A generated file that is not on disk must be marked "not yet generated" in README.md.
2. Reproducibility (with --scratch; Docker): make_singler_reference.sh writes into DIR/rds
   and make_celltypist_model.sh into DIR/pkl; each file written must equal the committed
   file byte for byte (both generators write byte-identical files). A generator whose image
   is not local is reported as skipped, with the image named, and its committed file is not
   compared; that is not a failure. DIR must exist; it is not cleaned.

Exits 1 on any failure.
"""

import argparse
import filecmp
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
FIXTURE = HERE.parent
GENERATORS = [("make_singler_reference.sh", "rds", "synthetic_singler_reference.rds"),
              ("make_celltypist_model.sh", "pkl", "synthetic_celltypist_model.pkl")]
NOT_LOCAL = 3  # exit status of a generator whose image is not local


def files_on_disk():
    out = {}
    for p in sorted(FIXTURE.rglob("*")):
        if p.is_file() and "__pycache__" not in p.parts and p.name != "README.md":
            out[p.relative_to(FIXTURE).as_posix()] = p.stat().st_size
    return out


def inventory(readme):
    """{path: bytes} from the rows of the Inventory table: | `path` | bytes | ... |"""
    rows, inside = {}, False
    for line in readme.splitlines():
        if line.startswith("## "):
            inside = line.strip() == "## Inventory"
            continue
        if inside and line.startswith("| `"):
            cells = [c.strip() for c in line.strip().strip("|").split("|")]
            rows[cells[0].strip("`")] = int(cells[1].replace(",", ""))
    return rows


def check_inventory(errors):
    readme = (FIXTURE / "README.md").read_text(encoding="utf-8")
    disk, listed = files_on_disk(), inventory(readme)
    for path in sorted(set(disk) - set(listed)):
        errors.append(f"inventory: {path} is not listed in README.md")
    for path in sorted(set(listed) - set(disk)):
        errors.append(f"inventory: {path} is listed but does not exist")
    for path in sorted(set(disk) & set(listed)):
        if disk[path] != listed[path]:
            errors.append(f"inventory: {path} has {disk[path]} bytes, README.md says {listed[path]}")
    for _, _, name in GENERATORS:
        if name not in disk and f"`{name}`" not in readme.split("## Inventory")[0]:
            errors.append(f"inventory: {name} is absent and not described in README.md")
        if name not in disk and "not yet generated" not in readme:
            errors.append(f"inventory: {name} is absent and README.md does not say so")
    print(f"inventory: {len(disk)} files on disk, {len(listed)} listed")


def check_reproducible(scratch, errors):
    for script, sub, name in GENERATORS:
        out_dir = scratch / sub
        out_dir.mkdir(parents=True, exist_ok=True)
        run = subprocess.run(["bash", str(HERE / script), str(out_dir)],
                             stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True)
        if run.returncode == NOT_LOCAL:
            print(f"reproducible: {name} skipped, committed file not compared "
                  f"({run.stderr.strip()})")
            continue
        if run.returncode != 0:
            errors.append(f"reproducible: {script} failed: {run.stderr.strip()[-500:]}")
            continue
        committed = FIXTURE / name
        if not committed.is_file():
            errors.append(f"reproducible: {name} is written but not committed")
        elif not filecmp.cmp(committed, out_dir / name, shallow=False):
            errors.append(f"reproducible: {name} differs from the committed file")
        else:
            print(f"reproducible: {name} regenerated, byte-identical")


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--scratch", type=Path, help="existing directory for regenerated copies")
    args = ap.parse_args()
    errors = []
    check_inventory(errors)
    if args.scratch:
        if not args.scratch.is_dir():
            ap.error(f"--scratch {args.scratch} is not an existing directory")
        check_reproducible(args.scratch.resolve(), errors)
    for e in errors:
        print("FAIL", e)
    print("OK" if not errors else f"{len(errors)} problem(s)")
    return 1 if errors else 0


if __name__ == "__main__":
    sys.exit(main())
