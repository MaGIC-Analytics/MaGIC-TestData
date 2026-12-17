# scrna/skeleton: fixtures for the stage-notebook modules

**Everything here is synthetic**: generated from a fixed random seed, no public or private
sample is involved. Analysis `PRJ042`, cells `PRJ042_S01_C01` to `PRJ042_S01_C60`, genes
`GENE01` to `GENE12`, clusters `c1`, `c2`, `c3`.

Used by the `magic-modules` tests of `QUARTO_STAGE` (the bundles) and `QUARTO_ASSEMBLE` (the
frozen stages and the bundles), read through `params.magic_testdata_base`
(`MAGIC_TESTDATA_BASE`), e.g. `params.magic_testdata_base + '/scrna/skeleton/frozen/02_mock_r.qmd'`.

```text
scrna/skeleton/
  README.md                         this file
  bundles/PRJ042.mock_py_gpu/       manifest.json, data/PRJ042.h5ad, tables/PRJ042.cluster_sizes.tsv
  bundles/PRJ042.mock_r_anndata/    manifest.json, tables/PRJ042.cluster_means.tsv
  frozen/                           two stage notebooks, their params files and _freeze/ entries
  scripts/                          the generators
```

## Bundles

Manifest schema 1.1, `status: ok`, section `single_cell`. Their module names are outside the
default allow-list of `magic-modules/tests/schemas/validate_manifest.py`, so validate them with
the names allowed:

```bash
python3 tests/schemas/validate_manifest.py --modules mock_py_gpu,mock_r_anndata --sections single_cell \
  "$MAGIC_TESTDATA_BASE"/scrna/skeleton/bundles/*
```

| Bundle | Artifacts | Written by |
|---|---|---|
| `PRJ042.mock_py_gpu` | `mock_py_gpu.checkpoint` (`data/PRJ042.h5ad`, `h5ad`: 60 x 12, CSR `float32` Poisson counts with a higher rate in each cluster's own block of four genes, `obs` `cluster` (categorical) and `n_counts` (int64), `var` `gene_symbol`, `obsm` `X_umap` 60 x 2), `mock_py_gpu.cluster_sizes` (`tsv`) | `scripts/make_py_bundle.py` (`anndata` 0.14.0) |
| `PRJ042.mock_r_anndata` | `mock_r_anndata.cluster_means` (`tsv`: mean count of every gene in every cluster) | `scripts/make_r_bundle.R`, which reads the checkpoint above with `anndataR` (no Python) |

## Frozen stages

`frozen/` is a stage-notebook folder as the stage module publishes it
(`secondary/notebooks/`), without the project files:

| Stage | Engine | Reads |
|---|---|---|
| `01_mock_py.qmd` | Jupyter, kernel `magic-py-gpu-base` | `../PRJ042.mock_py_gpu` (the `.h5ad`); one cell returns `adata.obs.head()`, an HTML table |
| `02_mock_r.qmd` | knitr | `../PRJ042.mock_r_anndata` (the table) and `../PRJ042.mock_py_gpu` (the `.h5ad`, with `anndataR`) |

Each has its params file (`<stage>.params.yml`, in the stage module's format: every key and
string value double-quoted, the reserved keys `stage`, `analysis_id`, `bundles`, `primary`) and
its freeze entry `_freeze/<stage>/` (`execute-results/html.json`, whose `hash` is the md5 of
the `.qmd`, and `figure-html/`). Both notebooks print `MAGIC-STAGE-CELLS 60`, draw one figure
from the data and end with an "Extend this analysis" section. Each starts with a chunk labelled
`execution-marker` (hidden from the page) that writes `EXECUTED_<stage>` into the notebook
folder as soon as the notebook runs, before anything that could fail: an assembly that executes
nothing leaves no such file.

Because of its HTML table, the freeze entry of `01_mock_py` holds, as Quarto 1.11.9 writes it,
an `include-in-header` with two CDN script tags (`require.min.js` of RequireJS 2.3.6 and
`jquery.min.js` of jQuery 3.5.1 from `cdn.jsdelivr.net`, with `integrity` and `crossorigin`):
the input that the report assembly replaces with vendored copies. `make_frozen.sh` checks that
the tags are there.

The notebooks are in the Jupytext-stable normal form; the `kernelspec` `display_name` values are
`MaGIC Python GPU (magic-py-gpu-base)` and `MaGIC R single-cell (magic-r-sc-base)`. After any
edit of a notebook (even whitespace: the hash covers every byte), regenerate the freeze entries.

## Generating commands

Run from `scrna/skeleton/`. Both scripts run their generators in the local tier images, offline
(`--network none`) and as the calling user. Repeated runs give byte-identical files.

```bash
bash scripts/make_bundles.sh              # bundles/ (magic-py-gpu-base:1.0.0, then magic-r-sc-base:1.0.0)
bash scripts/make_frozen.sh "$SCRATCH"    # frozen/_freeze/ ; SCRATCH: an existing directory, not under /tmp
```

`make_frozen.sh` copies the bundles and the stage files into `$SCRATCH/frozen_render/` in the
published layout, renders each notebook alone in its tier image (`quarto render <stage>.qmd`
from `secondary/notebooks/`, with `execute: freeze: true` and `HOME`, `TMPDIR` and the XDG folders
under hidden names), checks that the marker file was written and that `hash` equals the md5 of
the notebook, and replaces `frozen/_freeze/`.

| File | md5 |
|---|---|
| `bundles/PRJ042.mock_py_gpu/data/PRJ042.h5ad` | `ae53db350c9059affe2bf312b674b84a` |
| `bundles/PRJ042.mock_py_gpu/manifest.json` | `879e3d684076ebee6b7281ca314d926f` |
| `bundles/PRJ042.mock_py_gpu/tables/PRJ042.cluster_sizes.tsv` | `5044e89c379369ba35560d46dbb38c5a` |
| `bundles/PRJ042.mock_r_anndata/manifest.json` | `5eb1d3f950193cc73feae1ec38504b71` |
| `bundles/PRJ042.mock_r_anndata/tables/PRJ042.cluster_means.tsv` | `548ee0a6408706be5424c2d5f108826d` |
| `frozen/_freeze/01_mock_py/execute-results/html.json` | `6475ec084d9316f78a086aac98803716` |
| `frozen/_freeze/01_mock_py/figure-html/fig-embedding-output-1.png` | `5ab914d19f27084173ee37be08dc25b2` |
| `frozen/_freeze/02_mock_r/execute-results/html.json` | `8f7b8b3cb0477d84fcde0c9a6b8ad8bb` |
| `frozen/_freeze/02_mock_r/figure-html/fig-means-1.png` | `2a5bd24e91171a3cb9ae48838b8ef78b` |
