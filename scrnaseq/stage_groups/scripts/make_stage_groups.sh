#!/usr/bin/env bash
# Regenerate the synthetic bundle groups and the invalid entries of ../ (everything except
# README.md and scripts/). Plain bash and coreutils; no container, no network. Repeated runs give
# byte-identical files; the script ends by printing the md5 of every file it wrote.
#
#   pseudobulk/PRJ042__<cell type>.<module key>/   3 cell types x deseq2, de_plots, pathway
#   subsets/PRJ042__<subset>.annotation/           2 subsets
#   invalid/                                       entries a group must refuse
#
# Usage: bash make_stage_groups.sh
set -euo pipefail

here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
root="$(cd "$here/.." && pwd)"

rm -rf "$root/pseudobulk" "$root/subsets" "$root/invalid"

# One bundle: manifest.json (schema 1.1, status ok) and one table artifact,
# tables/<prefix>.summary.tsv: a header and one row (label, genes tested, significant genes).
bundle() { # <dir> <prefix> <module key> <label> <n_tested> <n_significant>
    local dir="$1" prefix="$2" key="$3" label="$4" tested="$5" significant="$6"
    mkdir -p "$dir/tables"
    printf 'label\tn_genes_tested\tn_significant\n%s\t%s\t%s\n' "$label" "$tested" "$significant" \
        > "$dir/tables/$prefix.summary.tsv"
    cat > "$dir/manifest.json" <<EOF
{
  "schema_version": "1.1",
  "module": "$key",
  "analysis_id": "$prefix",
  "status": "ok",
  "status_reason": null,
  "params": {
    "seed": 42
  },
  "artifacts": [
    {
      "id": "$key.summary",
      "type": "table",
      "format": "tsv",
      "path": "tables/$prefix.summary.tsv",
      "section": "single_cell",
      "kind": "summary",
      "contrast_id": null,
      "title": "Summary of $label",
      "caption": "Synthetic values."
    }
  ],
  "metrics": {
    "n_genes_tested": $tested
  },
  "warnings": []
}
EOF
}

# pseudobulk: the cell-type slugs sort as PRJ042__NK_cell < PRJ042__b_cell < PRJ042__t_cell in
# the C locale (upper case before lower case), unlike a dictionary order.
n=0
for ct in b_cell NK_cell t_cell; do
    for key in deseq2 de_plots pathway; do
        n=$((n + 1))
        bundle "$root/pseudobulk/PRJ042__$ct.$key" "PRJ042__$ct" "$key" "$ct" 1200 $((n * 7))
    done
done

# subsets
bundle "$root/subsets/PRJ042__myeloid.annotation" PRJ042__myeloid annotation myeloid 800 0
bundle "$root/subsets/PRJ042__lymphoid.annotation" PRJ042__lymphoid annotation lymphoid 900 0

# invalid entries
#   not_a_bundle/               a directory whose name has no module key (holds a manifest)
#   no_manifest/PRJ042__x_cell.deseq2/   a bundle directory without manifest.json
#   duplicate/PRJ042__b_cell.deseq2/     a second bundle with the name of a pseudobulk bundle
#   manifest_in_group/manifest.json      a manifest.json given as an entry of a group
bundle "$root/invalid/not_a_bundle" PRJ042__z_cell deseq2 z_cell 1200 1
rm -f "$root/invalid/not_a_bundle/tables/PRJ042__z_cell.summary.tsv"
rmdir "$root/invalid/not_a_bundle/tables"
bundle "$root/invalid/no_manifest/PRJ042__x_cell.deseq2" PRJ042__x_cell deseq2 x_cell 1200 2
rm -f "$root/invalid/no_manifest/PRJ042__x_cell.deseq2/manifest.json"
bundle "$root/invalid/duplicate/PRJ042__b_cell.deseq2" PRJ042__b_cell deseq2 b_cell_duplicate 1200 3
mkdir -p "$root/invalid/manifest_in_group"
cp "$root/pseudobulk/PRJ042__b_cell.deseq2/manifest.json" "$root/invalid/manifest_in_group/manifest.json"

find "$root/pseudobulk" "$root/subsets" "$root/invalid" -type f | LC_ALL=C sort | while read -r f; do
    printf '%s  %s\n' "$(md5sum "$f" | cut -d' ' -f1)" "${f#"$root"/}"
done
