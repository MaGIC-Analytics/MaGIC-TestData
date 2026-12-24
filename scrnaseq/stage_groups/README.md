# scrnaseq/stage_groups: bundle groups for the stage-notebook module

**Everything here is synthetic**: written by a script from fixed values, no public or private
sample is involved. Analysis `PRJ042`; cell types `b_cell`, `NK_cell`, `t_cell`; subsets
`lymphoid`, `myeloid`.

Used by the `magic-modules` tests of `QUARTO_STAGE` (bundle groups: a stage that reads
`secondary/<group>/<prefix>.<module_key>/` through the `"bundle_groups"` key of its params file),
read through `params.magic_testdata_base` (`MAGIC_TESTDATA_BASE`), e.g.
`params.magic_testdata_base + '/scrnaseq/stage_groups/pseudobulk/PRJ042__b_cell.deseq2'`. The
ordinary bundles those tests read beside a group are the skeleton bundles (`scrna/skeleton/`).

```text
scrnaseq/stage_groups/
  README.md                                     this file
  pseudobulk/PRJ042__<cell type>.<module key>/  9 bundles: b_cell, NK_cell, t_cell x deseq2, de_plots, pathway
  subsets/PRJ042__<subset>.annotation/          2 bundles: lymphoid, myeloid
  invalid/                                      entries a group must refuse
  scripts/make_stage_groups.sh                  the generator
```

## Bundles

Manifest schema 1.1, `status: ok`, section `single_cell`, one table artifact each:
`<module key>.summary`, `tables/<prefix>.summary.tsv` with the columns `label`,
`n_genes_tested` and `n_significant` and one row. The module name `annotation` is outside the
default allow-list of `magic-modules/tests/schemas/validate_manifest.py`, so validate them with
the names allowed:

```bash
python3 tests/schemas/validate_manifest.py --modules deseq2,de_plots,pathway,annotation --sections single_cell \
  "$MAGIC_TESTDATA_BASE"/scrnaseq/stage_groups/pseudobulk/* "$MAGIC_TESTDATA_BASE"/scrnaseq/stage_groups/subsets/*
```

| Bundle | `n_genes_tested` | `n_significant` |
|---|---|---|
| `pseudobulk/PRJ042__b_cell.deseq2`, `.de_plots`, `.pathway` | 1200 | 7, 14, 21 |
| `pseudobulk/PRJ042__NK_cell.deseq2`, `.de_plots`, `.pathway` | 1200 | 28, 35, 42 |
| `pseudobulk/PRJ042__t_cell.deseq2`, `.de_plots`, `.pathway` | 1200 | 49, 56, 63 |
| `subsets/PRJ042__lymphoid.annotation` | 900 | 0 |
| `subsets/PRJ042__myeloid.annotation` | 800 | 0 |

The `n_significant` values are distinct within the pseudobulk group, so a test can tell which
bundle a notebook read. The cell-type names sort as `PRJ042__NK_cell`, `PRJ042__b_cell`,
`PRJ042__t_cell` in the C locale (upper case before lower case), which differs from a dictionary
order: a test of the order the module writes sees the difference.

## Invalid entries

| Entry | What it is |
|---|---|
| `invalid/not_a_bundle/` | a directory whose name has no module key (it holds a `manifest.json`) |
| `invalid/no_manifest/PRJ042__x_cell.deseq2/` | a bundle directory without `manifest.json` (it holds its table) |
| `invalid/duplicate/PRJ042__b_cell.deseq2/` | a valid bundle with the name of a pseudobulk bundle (label `b_cell_duplicate`) |
| `invalid/manifest_in_group/manifest.json` | a copy of the manifest of `pseudobulk/PRJ042__b_cell.deseq2`, to be given as an entry of a group |

## Generating command

Run from `scrnaseq/stage_groups/`. Plain bash and coreutils, no container and no network. The
script replaces `pseudobulk/`, `subsets/` and `invalid/` and prints the md5 of every file it
wrote; repeated runs give byte-identical files.

```bash
bash scripts/make_stage_groups.sh
```
