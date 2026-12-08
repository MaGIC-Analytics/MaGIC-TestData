# rnaseq/de/golden: real DESEQ2 bundle (task 03)

`SRP254919.deseq2/` is the unmodified bundle written by the `magic-modules` `DESEQ2` module
(`modules/magic/deseq2/`) on public mouse data. Tasks 04 to 07 (`DE_PLOTS`, `PATHWAY`, `GSVA`,
`WGCNA`, `STRING_PPI`, `QUARTO_REPORT`, `SUMMARY_JSON`) test against it with
`meta.id = 'SRP254919'` (PLAN.md 14.4 item 3, 14.6 item 7).

## Source

- Study: GEO GSE147920, SRA SRP254919, *Mus musculus*.
- Count matrix (not copied here; read from upstream at run time):
  `https://raw.githubusercontent.com/nf-core/test-datasets/modules/data/genomics/mus_musculus/rnaseq_expression/SRP254919.salmon.merged.gene_counts.top1000cov.tsv`
  (nf-core/test-datasets; 6 samples `SRX8042381` to `SRX8042386`, 1000 genes, estimated counts,
  rounded by the module on this counts-only branch).
- Metadata: `../inputs/two_factor.metadata.csv` (task 02): `condition` is the upstream
  `treatment` (`mCherry` for `SRX8042381` to `SRX8042383`, `hND6` for `SRX8042384` to
  `SRX8042386`). **The `batch` column is synthetic** (`b1`: `SRX8042381`, `SRX8042382`,
  `SRX8042384`; `b2`: `SRX8042383`, `SRX8042385`, `SRX8042386`); it is not a property of the study.
- Contrasts: `inputs/golden.contrasts.csv` (this directory), three rows:

  | contrast_id | variable | reference | target | formula |
  |---|---|---|---|---|
  | `hND6_vs_mCherry` | condition | mCherry | hND6 | (none: default design `~ batch + condition` because of `--batch_col batch`) |
  | `hND6_vs_mCherry_unadjusted` | condition | mCherry | hND6 | `~ condition` |
  | `batch_effect` | batch | b1 | b2 | `~ batch + condition` |

- Options: `ext.args = '--batch_col batch'`; every other option at its default (`--alpha 0.05`,
  `--lfc_threshold 1.0`, `--shrink ashr`, `--min_count 10`, `--min_samples` = smallest group = 3,
  `--min_replicates 2`, no `--allow_missing_samples`). No `txi` input.

## Regeneration

`regenerate/main.nf` includes `DESEQ2` by the relative path
`../../../../../magic-modules/modules/magic/deseq2/main.nf`, so it assumes the sibling-checkout
layout of the workspace (`<workspace>/magic-testdata` beside `<workspace>/magic-modules`). It
reads both input tables relative to `projectDir` and publishes only the bundle directory, in
copy mode, to `--outdir`. Docker runs with `-u $(id -u):$(id -g)`.

```bash
WS=/path/to/workspace     # the directory that holds magic-testdata, magic-modules and magic-containers
NFX="$WS/magic-containers/containers/magic-devtools/nfx"
rm -rf "$WS/magic-testdata/rnaseq/de/golden/SRP254919.deseq2"
mkdir -p "$WS/.nfx-home/task_03_golden_run" && cd "$WS/.nfx-home/task_03_golden_run"
"$NFX" nextflow run "$WS/magic-testdata/rnaseq/de/golden/regenerate/main.nf" \
    -c "$WS/magic-testdata/rnaseq/de/golden/regenerate/nextflow.config" \
    --outdir "$WS/magic-testdata/rnaseq/de/golden"
python3 "$WS/magic-modules/tests/schemas/validate_manifest.py" "$WS/magic-testdata/rnaseq/de/golden/SRP254919.deseq2"
```

## Run record

- Date: 2026-12-08. Nextflow 26.10.5 through `nfx` (magic-devtools 4.2.2-1).
- Image: `ghcr.io/magic-analytics/magic-r-de:1.0.0`, local build, image ID
  `sha256:1315a5fd999a38d3ec99b63279d5ce4821dcd982af7b49d73618f62daa3e88f0`.
- `versions.yml` of the run:

  ```yaml
  "DESEQ2":
      r-base: 4.5.3
      bioconductor-deseq2: 1.50.2
      bioconductor-limma: 3.68.5
      bioconductor-apeglm: 1.32.0
      r-ashr: 2.2.63
  ```

- Fits: `[deseq2] fit 1/2: ~batch + condition` (primary design; rows 1 and 3) and
  `[deseq2] fit 2/2: ~condition` (row 2). 691 of 1000 genes pass the filter (count >= 10 in
  >= 3 samples).

## Files (`SRP254919.deseq2/`)

| File | Content |
|---|---|
| `manifest.json` | bundle manifest, schema 1.0 (`magic-modules/tests/schemas/manifest.schema.json`); status `ok` |
| `SRP254919.dds.rds` | DESeqDataSet of the primary fit (`~batch + condition`) |
| `tables/SRP254919.hND6_vs_mCherry.deseq2.results.tsv` | DE table, hND6 against mCherry adjusted for batch |
| `tables/SRP254919.hND6_vs_mCherry_unadjusted.deseq2.results.tsv` | DE table, hND6 against mCherry under `~condition` |
| `tables/SRP254919.batch_effect.deseq2.results.tsv` | DE table, synthetic batch b2 against b1 (a real low-signal contrast) |
| `tables/SRP254919.normalized_counts.tsv` | normalized counts (primary fit), 691 genes |
| `tables/SRP254919.vst.tsv` | `varianceStabilizingTransformation(blind = FALSE)` of the primary fit (fewer than 1000 genes) |
| `tables/SRP254919.vst_batch_corrected.tsv` | `limma::removeBatchEffect(vst, batch, design = model.matrix(~condition))`; exploration only |
| `tables/SRP254919.sample_metadata.tsv` | the six metadata rows used (`sample, condition, batch`) |
| `tables/SRP254919.contrasts.resolved.tsv` | one row per contrast: resolved formula, `contrast`, `ashr` |
| `tables/SRP254919.de_summary.tsv` | `n_tested`, `n_up`, `n_down`, `alpha`, `lfc_threshold` per contrast |
| `tables/SRP254919.size_factors.tsv` | DESeq2 median-of-ratios size factors |

No `samples_removed.tsv` (no sample was removed).

## Results

| contrast_id | resolved_formula | resolved_as | shrinkage_used | n_tested | n_up | n_down |
|---|---|---|---|---|---|---|
| `hND6_vs_mCherry` | `~batch + condition` | contrast | ashr | 691 | 4 | 0 |
| `hND6_vs_mCherry_unadjusted` | `~condition` | contrast | ashr | 691 | 4 | 0 |
| `batch_effect` | `~batch + condition` | contrast | ashr | 691 | 0 | 1 |

DEG rule: `padj < 0.05` and `|log2FoldChange| >= 1` (unshrunk estimate); `up` is higher in the target.

- Manifest `warnings`: `["vst_small_matrix_fallback"]` (691 genes have a mean normalized count
  above 5; `vst()` needs 1000). No skipped contrast, no `low_replication` (every group has three
  samples), no fallback of the dispersion fit.
- `metrics.replicate_correlation` (first contrast's variable, `condition`; lowest pairwise
  Spearman correlation on `normalized_counts.tsv`):
  `hND6` n 3, `min_spearman` 0.704045875375741; `mCherry` n 3, `min_spearman` 0.66005598164592.
  (Both are below the 0.8 warn bar of PLAN.md 14.10 item 4, so a summary built from this bundle
  flags the replicate correlation `fail`. This is real data, only 1000 high-variance genes.)
- `metrics`: `n_samples` 6, `n_genes` 1000.

## Conventions for consumers

- Tables are tab-separated with a header, no quoting, no row names; missing values are the text
  `NA` (for example `padj` of genes removed by independent filtering).
- Matrix tables (`normalized_counts`, `vst`, `vst_batch_corrected`) have `gene_id`, `gene_name`,
  then the samples in sorted order `SRX8042381` ... `SRX8042386`; rows sorted by `gene_id`.
- DE tables have the columns `gene_id, gene_name, baseMean, log2FoldChange, lfcSE, stat, pvalue,
  padj, log2FoldChange_shrunk`, sorted by `padj` (NA last) then `gene_id`.
- `resolved_formula` is R's deparse of the formula: no space after `~` (`~batch + condition`).
- The contrast ID is recovered from a DE table name by removing `.deseq2.results.tsv` and then
  `SRP254919.` (PLAN.md 14.6 item 7).
- **Numbers change slightly between image builds** (BLAS, package rebuilds). Consumers must not
  snapshot md5 sums of these files; assert on structure (headers, row counts, gene ID sets,
  manifest fields) instead.
