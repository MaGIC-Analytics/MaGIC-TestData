# scrnaseq/report_menus: thirteen frozen stages of a single-cell report

**Everything here is synthetic**: notebooks with fixed text written by a script, no public or
private sample is involved. Analysis `PRJ042`; cell types `b_cell`, `NK_cell`, `t_cell` (and
four more on one page); contrasts `A_vs_B`, `C_vs_B`.

Used by the `magic-modules` tests of `QUARTO_ASSEMBLE` (navbar menus, the menu script and the
carried query keys), read through `params.magic_testdata_base` (`MAGIC_TESTDATA_BASE`), e.g.
`params.magic_testdata_base + '/scrnaseq/report_menus/frozen/50_pseudobulk_de.qmd'`.

```text
scrnaseq/report_menus/
  README.md                       this file
  frozen/                         13 stage notebooks, their params files and _freeze/ entries
  scripts/make_report_menus.sh    the generator
```

## Frozen stages

`frozen/` is a stage-notebook folder as the stage module publishes it
(`secondary/notebooks/`), without the project files. Every notebook is a knitr notebook with
one code cell that prints `MAGIC-PAGE <stage>`; its params file is in the stage module's
format with no bundle (`"bundles": {}`, `"primary": []`); its freeze entry
`_freeze/<stage>/execute-results/html.json` has the md5 of the `.qmd` as `hash`. Page titles
are placeholders.

| Stage | Title | Navigations and links (raw HTML in the notebook) |
|---|---|---|
| `00_summary` | Summary | a contrast navigation; the test links |
| `10_qc_doublets` | QC and doublets | the test links |
| `20_integration` | Integration | none |
| `30_annotation` | Annotation | a cell-type navigation (3 cell types); the test links |
| `40_composition` | Composition | a contrast navigation |
| `50_pseudobulk_de` | Pseudobulk DE | two cell-type navigations: the first holds a contrast navigation in each pane (`NK_cell` has `A_vs_B` only), the second does not; the test links |
| `55_pseudobulk_pathways` | Pseudobulk pathways | a cell-type navigation of 7 entries (shown as a dropdown by the page script) and a contrast navigation |
| `60_programs_tfs` | Programs and TFs | none |
| `70_communication` | Communication | none |
| `80_trajectory_velocity` | Trajectory and velocity | none |
| `85_cnv` | CNV | none |
| `90_vdj` | Immune repertoire | none |
| `95_subsets` | Subsets | none |

Navigations have the markup of the notebook helpers: `.magic-tabs[data-magic-nav="<kind>"]`
holding `ul.nav.magic-nav` (links with `data-magic-key`, `data-bs-toggle="tab"`) and Bootstrap
tab panes, with `data-magic-dropdown-above="6"`.

The test links (`data-magic-test="<name>"`): `query-fragment`
(`./50_pseudobulk_de.html?view=table#results`), `plain` (`./40_composition.html`), `bare`
(`55_pseudobulk_pathways.html`), `fragment` (`./30_annotation.html#markers`), `external`
(`https://example.org/guide.html`), `folder` (`../tables/summary.html`) and `self` (`#top`).

## Regenerating

```bash
bash scripts/make_report_menus.sh <existing scratch directory>
```

It writes the notebooks and params files into `frozen/`, renders each notebook once in
`ghcr.io/magic-analytics/magic-r-sc-base:1.0.0` (offline, as the calling user, `R_IMG`
overrides the image), checks that each freeze `hash` equals the notebook's md5 and that the
cell ran, copies the freeze entries into `frozen/_freeze/` and prints the md5 of every file.
Run it after any edit: the freeze hash covers every byte of a notebook.
