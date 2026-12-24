# scrnaseq/annotation: annotation stand-ins for the magic-scrnaseq tests

Tiny stand-ins for the two annotation assets that `magic-scrnaseq` reads from a staged path
in a real run: a SingleR reference (`--singler_ref`) and a CellTypist model
(`--celltypist_model`). Tests pass them as explicit paths. **Both are synthetic**, generated
by the committed scripts from the fixed seed 42; no reference atlas, no public model and no
sample went into them, and they carry no licence of a third party. Their labels look like
cell types so that label handling can be tested; the values behind them mean nothing.

```text
scrnaseq/annotation/
  README.md                          this file
  synthetic_singler_reference.rds    SingleR reference (SummarizedExperiment)
  synthetic_celltypist_model.pkl     CellTypist model (pickle)
  scripts/                           the generators and the check
```

## Genes

Both use the same 33 gene IDs: the nine features of the placeholder reference in
`scrnaseq/pipeline/reference/` (`PHG0001` to `PHG0008`, symbols `GENE1` to `GENE6`,
`MT-GENE7`, `MT-GENE8`, and the transgene `PHTG0001`), then 24 synthetic marker genes
`PHS0001` to `PHS0024` that exist in no reference. Gene IDs, not symbols, name the rows of
the SingleR reference and the features of the CellTypist model. A query whose genes are
named by symbol (`GENE1`, `MT-GENE7`, `TRANSGENE1`) shares only the 24 synthetic genes with
either file, since those have no separate symbol.

## Labels

| `label.main` | `label.fine` | Marker genes |
|---|---|---|
| `B cells` | `Naive B cells` | `PHG0001`, `PHS0001` to `PHS0003`; main: `PHS0019`, `PHS0020` |
| `B cells` | `Memory B cells` | `PHG0002`, `PHS0004` to `PHS0006`; main: `PHS0019`, `PHS0020` |
| `Monocytes` | `Classical monocytes` | `PHG0003`, `PHS0007` to `PHS0009`; main: `PHS0021`, `PHS0022` |
| `Monocytes` | `Non-classical monocytes` | `PHG0004`, `PHS0010` to `PHS0012`; main: `PHS0021`, `PHS0022` |
| `T cells` | `CD4+ T cells` | `PHG0005`, `PHS0013` to `PHS0015`; main: `PHS0023`, `PHS0024` |
| `T cells` | `CD8+ T cells` | `PHG0006`, `PHS0016` to `PHS0018`; main: `PHS0023`, `PHS0024` |

The mitochondrial genes and the transgene mark no label. The SingleR reference carries both
columns; the CellTypist model predicts the three `label.main` values.

## `synthetic_singler_reference.rds`

A `SummarizedExperiment` saved with `saveRDS`: 33 genes x 24 reference profiles (`ref01` to
`ref24`, four per fine label), one assay `logcounts` (values drawn around 2 with SD 0.3,
markers raised by 3 or 4, rounded to three decimals, no value below 0), and the `colData`
columns `label.main` (three labels) and `label.fine` (six). No `rowData`, no metadata.
Written in `ghcr.io/magic-analytics/magic-r-de:1.0.2` (R 4.5.3, SummarizedExperiment
1.40.0); `ghcr.io/magic-analytics/magic-r-sc-base:1.0.0` does not have SummarizedExperiment.
Two runs give byte-identical files (the gzip header carries modification time 0).

## `synthetic_celltypist_model.pkl`

A CellTypist model trained with `celltypist.train()` (logistic regression, solver `lbfgs`,
no feature selection, no SGD, no GPU, one job, at most 200 iterations) on 180 synthetic
cells over the 33 genes: six groups of 30 cells, one per row of the table above, with
Poisson counts around 2 and the markers of that row at 15 to 30, normalised to 10,000
counts per cell and log1p-transformed. Each cell is labelled with its `label.main` value, so
the model's labels are `B cells`, `Monocytes` and `T cells`, two profiles each. Its features
are the 33 gene IDs (`PHG0001` to `PHG0008`, `PHTG0001`, `PHS0001` to `PHS0024`).

- 3,171 bytes, sha256
  `31887530afd18cc8c54d1df48da028678e362842f5763dc9b7995cbbe34084e2`.
- Trained in `ghcr.io/magic-analytics/magic-py-sc-core:1.0.0` with Python 3.13.18,
  celltypist 1.7.1, scikit-learn 1.7.2 and numpy 2.4.6.
- Description fields: `date` is the fixed text `undated (synthetic)` (by default
  `celltypist.train()` writes the time of training there, the only field that would differ
  between two runs), `details` is `synthetic test model`, `url`, `source` and `version` are
  empty, `number_celltypes` is 3.
- Two runs give byte-identical files.
- `celltypist.models.Model.load()` reads it, and `celltypist.annotate()` with the model given
  as a path labels synthetic cells of the six groups with the three labels, with the network
  off.

**The model is a pickle** (protocol 4) of a scikit-learn `LogisticRegression` and
`StandardScaler`. The pickle records the scikit-learn version it was written with
(`_sklearn_version` 1.7.2), and scikit-learn raises an `InconsistentVersionWarning` when it
loads an estimator written by another version; loaded with other scikit-learn or numpy
versions, the model may warn or fail. Load it with the versions above, or regenerate it in
the environment that reads it. Like any pickle, it runs code when loaded: load only this committed
file.

## Generating commands

Run from `scrnaseq/annotation/`. Each script writes into this folder by default, or into the
folder given as its argument. Neither pulls an image; both run offline, as the calling user.

```bash
bash scripts/make_singler_reference.sh   # magic-r-de:1.0.2
bash scripts/make_celltypist_model.sh    # magic-py-sc-core:1.0.0, no GPU; exits 3 if the image is not local
```

The CellTypist image needs writable cache folders (`NUMBA_CACHE_DIR`, `CELLTYPIST_FOLDER`,
`MPLCONFIGDIR`, `CUPY_CACHE_DIR`); the script points them at a throw-away `tmpfs`.

## Check

```bash
python3 -B scripts/check_annotation_fixtures.py --scratch "$SCRATCH"
```

It checks that the inventory below matches the folder (paths and sizes), regenerates both
files into `$SCRATCH` (an existing directory, not under `/tmp`) and compares them byte for
byte with the committed files. A generator whose image is not local is reported as skipped,
with the image named, and its committed file is then not compared; that is not a failure.

## Inventory

Every file but this README, with its size in bytes.

| File | Bytes | Content |
|---|---|---|
| `scripts/check_annotation_fixtures.py` | 4,702 | inventory and reproducibility check |
| `scripts/make_celltypist_model.py` | 3,252 | trains the CellTypist model |
| `scripts/make_celltypist_model.sh` | 1,525 | runs the above in the single-cell Python image |
| `scripts/make_singler_reference.R` | 2,494 | writes the SingleR reference |
| `scripts/make_singler_reference.sh` | 872 | runs the above in the R image |
| `synthetic_celltypist_model.pkl` | 3,171 | CellTypist model, 33 genes, 3 labels |
| `synthetic_singler_reference.rds` | 3,354 | SingleR reference, 33 genes x 24 profiles |
