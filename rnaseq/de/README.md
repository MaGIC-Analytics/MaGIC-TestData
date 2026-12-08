# rnaseq/de: fixtures for the downstream DE modules

Inputs, synthetic bundles, synthetic MultiQC data and sample-status files for the
`magic-modules` tests of `TXIMPORT`, `DESEQ2`, `DE_PLOTS`, `PATHWAY`, `GSVA`, `WGCNA`,
`STRING_PPI`, `QUARTO_REPORT` and the `DIFFERENTIAL_ANALYSIS` subworkflow, and for the tests of
`SUMMARY_JSON`, which is a local module of `magic-rnaseq` (`modules/local/summary_json`, schema
`assets/summary.schema.json`; PLAN.md 14.14 item 1)
(magic-rnaseq v1.0 build, PLAN.md sections 6, 9 and 14). Tests read them through
`params.magic_testdata_base` (`MAGIC_TESTDATA_BASE`), e.g.
`params.magic_testdata_base + '/rnaseq/de/inputs/SRP254919.metadata.csv'`. How tests use them:
`magic-modules/tests/README.md`.

```text
rnaseq/de/
  README.md                      this file (task 02)
  scripts/make_de_fixtures.py    derivation of everything under inputs/ and fixtures/ (task 02)
  inputs/                        metadata, contrasts, cohort matrices, human toy DE table (task 02)
  fixtures/bundles_synthetic/    synthetic module bundles, seven sets (task 02)
  fixtures/multiqc_data*/        synthetic MultiQC 1.35 data, four variants (task 02; own README)
  fixtures/sample_status/        failed_samples.tsv variants (task 02)
  golden/                        real DESEQ2 bundle (task 03; documented in golden/README.md)
```

## Derivation

Every file under `inputs/` and `fixtures/` (except the README files) is written by one
standard-library script:

```bash
python3 rnaseq/de/scripts/make_de_fixtures.py            # downloads the sources, writes the files
python3 rnaseq/de/scripts/make_de_fixtures.py --check    # regenerates into a temporary directory and compares
python3 rnaseq/de/scripts/make_de_fixtures.py --sources DIR   # use already downloaded sources (SHA-256 still checked)
```

It downloads the four public sources below into a temporary directory (generic User-Agent),
stops on any SHA-256 mismatch (a mismatch means upstream changed and the derivation must be
re-examined), and is deterministic (fixed seeds, fixed order, `\n` line endings, no
timestamps). `--check` exits non-zero if any committed file differs from a fresh derivation or
is not produced by the script, and also asserts the `deseq2` warning order, the C-locale order
of every `replicate_correlation` list, the input-table rules, and the threshold coverage and
depth decoys of the MultiQC fixture. It writes nothing outside `inputs/` and `fixtures/`.

| Source | URL | SHA-256 |
|---|---|---|
| SRP254919 counts (mouse; GEO GSE147920, SRA SRP254919; 6 samples, 1000 genes) | `https://raw.githubusercontent.com/nf-core/test-datasets/modules/data/genomics/mus_musculus/rnaseq_expression/SRP254919.salmon.merged.gene_counts.top1000cov.tsv` | `f470f5cdfdf2830bb911ad518995fa7ede0969929f4db7766c2a063ca56d36e9` |
| SRP254919 samplesheet | same directory, `SRP254919.samplesheet.csv` | `6d04fc05a0806e609017f75c174b1c8f7dde24368867357b4b31ccef7005f01a` |
| MSigDB v2026.1 Hallmark gene sets, symbols | `https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2026.1.Hs/h.all.v2026.1.Hs.symbols.gmt` | `eecaf6dad908334ae885406ec72bdc0646d8917588ed7c219fac92fc5363f596` |
| MSigDB v2026.1 Human Ensembl chip (4.6 MB; read during derivation only, never committed) | `https://data.broadinstitute.org/gsea-msigdb/msigdb/annotations/human/Human_Ensembl_Gene_ID_MSigDB.v2026.1.Hs.chip` | `b4cfa37ba9cf79f5acf973da0656347a72fccee28abdbfa4f5bd6a542a8d2fc1` |

**The SRP254919 count matrix is not copied here** (prefer upstream). Tests read it as

```groovy
file(params.modules_testdata_base_path + 'genomics/mus_musculus/rnaseq_expression/SRP254919.salmon.merged.gene_counts.top1000cov.tsv', checkIfExists: true)
```

Its header is `gene_id gene_name SRX8042381 ... SRX8042386` (tab-separated); 1000 rows; unique,
unversioned `ENSMUSG` IDs; fractional counts; rows ordered by decreasing coefficient of
variation. In the upstream samplesheet `SRX8042381` to `SRX8042383` have `treatment = mCherry`
and `SRX8042384` to `SRX8042386` `treatment = hND6`, each with `sample_number` `sample1` to
`sample3`.

Licences and attribution: the SRP254919 files come from nf-core/test-datasets (see that
repository's licence; data from the public GEO series GSE147920). The gene symbols in the human toy table come from the MSigDB
v2026.1 Hallmark collection and the MSigDB Human Ensembl chip (Broad Institute); licence wording
**to be confirmed against `ATTRIBUTION.md` from task 01** (the `magic-r-enrich` image). Everything
else here is synthetic.

## inputs/

Metadata and contrasts tables are comma-separated with a header (PLAN.md 5.2); count matrices
follow PLAN.md 6.1.

| File | Source | Derivation | Serves |
|---|---|---|---|
| `SRP254919.metadata.csv` | SRP254919 samplesheet | columns `sample,condition,sample_number`; `condition` is the upstream `treatment`, `sample_number` copied; other columns dropped | `DESEQ2` counts branch, `DE_PLOTS`, `PATHWAY`, `GSVA`, `WGCNA`, `STRING_PPI` (PLAN.md 9) |
| `SRP254919.contrasts.csv` | synthetic | one row `hND6_vs_mCherry,condition,mCherry,hND6,,` | same |
| `two_factor.metadata.csv` | SRP254919 samplesheet plus a **synthetic** `batch` | `sample,condition,batch`; batch `SRX8042381 b1`, `SRX8042382 b1`, `SRX8042383 b2`, `SRX8042384 b1`, `SRX8042385 b2`, `SRX8042386 b2` | multi-factor and interaction designs, PLAN.md 6.4 rules 1 to 6 and 9; the golden bundle (task 03) |
| `two_factor.contrasts.csv` | synthetic | the five rows below | same |
| `two_cohort/cohort_A.counts.tsv` | SRP254919 counts | data rows 1 to 700; columns `SRX8042381..6` renamed `PRJ042_S01..S06` in that order; values unchanged | two-cohort meta-isolation test (task 11) |
| `two_cohort/cohort_A.metadata.csv` | synthetic | `PRJ042_S01..S03` `control`, `PRJ042_S04..S06` `treated` | same |
| `two_cohort/cohort_A.contrasts.csv` | synthetic | `treated_vs_control,condition,control,treated,,` | same |
| `two_cohort/cohort_B.counts.tsv` | SRP254919 counts | data rows 501 to 1000 (500 genes, 200 shared with cohort A); columns renamed in **reverse** order (`SRX8042386` to `PRJ043_S01` ... `SRX8042381` to `PRJ043_S06`), then sorted by sample ID | same |
| `two_cohort/cohort_B.metadata.csv` | synthetic | `PRJ043_S01..S03` `vehicle`, `PRJ043_S04..S06` `drug` | same |
| `two_cohort/cohort_B.contrasts.csv` | synthetic | `drug_vs_vehicle,condition,vehicle,drug,,` | same |
| `human_toy.treated_vs_control.deseq2.results.tsv` | synthetic, with MSigDB v2026.1 symbols | see below | human tables through `PATHWAY` and `STRING_PPI` (PLAN.md 9) |

Rows of `two_factor.contrasts.csv`, in order:

```text
hND6_vs_mCherry,condition,mCherry,hND6,,
hND6_vs_mCherry_adj,condition,mCherry,hND6,~ batch + condition,
b2_vs_b1,batch,b1,b2,~ batch + condition,
interaction_coef,condition,mCherry,hND6,~ batch * condition,batchb2.conditionhND6
hND6_in_b2,condition,mCherry,hND6,~ batch * condition,conditionhND6 + batchb2.conditionhND6
```

The batch cells are 2, 1, 1, 2, so `~ batch + condition` and `~ batch * condition` are both
full rank with residual degrees of freedom, and batch is not confounded with condition (rule 9).
Row 1 exercises the default design (rule 1); rows 2 and 3 share one explicit formula (rule 2:
fitted once); row 4 names a coefficient (rules 5 and 8); row 5 is a limma-style string (rule 5,
and rule 6 because it is not a single coefficient).

Why cohort B is reversed and relabelled: the cohorts differ in sample IDs, level names,
contrast ID, gene set (700 against 500 genes) and, for the 200 shared genes, the sign of the
fold change (cohort B's `drug` samples are the upstream `mCherry` samples), which gives several
independent ways to prove meta isolation. That DESeq2 fits the 500-gene cohort B matrix is
**unverified** until task 11 runs it.

### Watch items for task 03

- Row 5 (`hND6_in_b2`) is deliberately spelled with the
  `make.names(colnames(model.matrix(~ batch * condition)))` names, in which the main effect is
  `conditionhND6`. `DESeq2::resultsNames(dds)` calls the same main effect
  `condition_hND6_vs_mCherry`, so row 5 is not a sum of `resultsNames` entries and must not be
  resolved against them: PLAN.md 6.4 rule 5 (and 14.6 item 1) says a `comparison` that is not
  itself a `resultsNames` entry is evaluated by `limma::makeContrasts` over the `make.names`
  model-matrix columns. Expected `resolved_as`: `numeric_contrast`.
- Row 4 (`interaction_coef`): the interaction term is spelled `batchb2.conditionhND6` in both
  naming schemes, which is why it takes the coefficient branch. Expected `resolved_as`:
  `coefficient`.
- Both `comparison` strings follow these conventions but are **unverified until task 03 runs
  DESeq2**; task 03 reports the outcome (its completion report, item 4) for the user to record
  here.

### Human toy table

`human_toy.treated_vs_control.deseq2.results.tsv` (this name only; there is no unsuffixed
`human_toy.deseq2.results.tsv`). A consumer run with `meta.id = 'human_toy'` recovers the
contrast ID `treated_vs_control` by PLAN.md 14.6 item 7. Tab-separated, columns exactly
`gene_id, gene_name, baseMean, log2FoldChange, lfcSE, stat, pvalue, padj, log2FoldChange_shrunk`
(PLAN.md 6.5), `NA` as `NA`, sorted by `padj` then `gene_id` with `NA` last. 386 rows.

A symbol is *usable* when its only ID in the chip file starts with `ENSG` and that ID maps back
to exactly one symbol. (This is the stricter of the two readings of "maps it to exactly one ID
starting with ENSG"; every selected gene satisfies both readings.)

| Group | Rows | Selection | Statistics |
|---|---|---|---|
| up | 40 | the first 40 usable symbols of `HALLMARK_E2F_TARGETS`, in GMT order (first: `AK2`) | log2FC uniform 2 to 4, lfcSE 0.25 to 0.45 |
| down | 40 | the first 40 usable symbols of `HALLMARK_OXIDATIVE_PHOSPHORYLATION` not already chosen | log2FC uniform -4 to -2, lfcSE 0.25 to 0.45 |
| background | 300 | usable symbols in any other Hallmark set and in neither set above, sorted by symbol, evenly spaced (index `floor(i * N / 300)`) | log2FC uniform -0.3 to 0.3, lfcSE 0.3 to 0.6 |
| unmappable | 5 | `TOYG00000009001` to `TOYG00000009005`, names `TOYGENE1` to `TOYGENE5` | background-like |
| duplicate | 1 | `TOYG00000008001` with the symbol `AK2` of the first up gene | 0.6 times that gene's log2FC, same lfcSE (same sign, smaller absolute `stat`) |

Modifications (deterministic): every fourth selected gene (positions 4, 8, ... of up, down,
background in that order; 95 genes) gets a version suffix on `gene_id` (`.1` to `.20`), for
version stripping; five background genes get a `TOYG0000000700<k>` `gene_id` while keeping their
real symbol (`AGFG1`, `CYLD`, `ICAM5`, `OPRK1`, `SLC29A2`), for the symbol fallback; eight
background rows have `padj = NA` (`PFN2`, `RGS11`, `ARAF`, `CDK6`, `DPYSL4`, `GHRL`, `MTA1`,
`IRS2`); two more have `stat`, `pvalue` and `padj` all `NA` (`UPF1`, `SPRED2`). Statistics come
from `random.Random(20261207)`; `stat = log2FoldChange / lfcSE`; `pvalue` is the two-sided normal
p-value of `stat`; `padj` is Benjamini-Hochberg over the rows whose `padj` is not forced to `NA`;
`log2FoldChange_shrunk = log2FoldChange / (1 + lfcSE^2)`. The DEGs at the defaults
(`padj < 0.05`, `|log2FoldChange| >= 1`) are exactly the up and down groups plus the duplicate
row (81 rows); the script asserts this.

That this table produces the intended enrichment (E2F targets up, oxidative phosphorylation
down) with the bundled gene sets is **unverified until task 05 runs it**.

## fixtures/bundles_synthetic/

Bundle directories `PRJ042.<module_key>/`, grouped into sets by parent directory so two
variants of one bundle never share a path. Shared story: `analysis_id` and prefix `PRJ042`;
samples `PRJ042_S01` to `PRJ042_S06`; conditions `control` (S01, S02), `treatedA` (S03, S04),
`treatedB` (S05, S06); contrasts `treatedA_vs_control` and `treatedB_vs_control`; 30 synthetic
genes `TOYG00000000001` to `TOYG00000000030` named `TOYGENE1` to `TOYGENE30`. Tables are tiny
(at most 31 lines); PNG files are real 16 x 16 images and PDF files real one-page documents.

Kinds, file names and artifact ids follow the module briefs (tasks 03 to 06) and PLAN.md 14.7
(items 4, 8 and 9) and 14.11 (items 2 and 4): pathway dot plots are two separate figures,
`gsea_dotplot` and `ora_dotplot`, per contrast and database; `de_plots` gene-expression pages
use ids `de_plots.gene_expression.<contrast_id>.top_p1.png|pdf` and files
`plots/PRJ042.<contrast_id>.gene_expression.top.p1.png|pdf`. Every `deseq2` bundle's `warnings`
follow the order of PLAN.md 14.11 item 13. `metrics.replicate_correlation` groups are in
C-locale order.

| Set | Bundles | Validator verdict | Purpose |
|---|---|---|---|
| `ok/` | all six module keys, `status: ok` | valid | report and summary happy path |
| `skipped/` | `PRJ042.wgcna`: `skipped` / `too_few_samples`, no artifacts, `n_samples` 6, `n_genes` 30, `params.min_samples` 12 | valid | skipped path |
| `empty/` | `PRJ042.pathway`: `empty` / `no_enriched_sets`; per contrast the GSEA and ORA tables of the tested sets (none significant), no plots; `top_pathways: []` for both contrasts | valid | empty path |
| `de_warnings/` | `PRJ042.deseq2`: `ok`; `treatedA_vs_control` tested, `treatedB_vs_control` skipped; `PRJ042_S07` removed; small-matrix fallbacks | valid | PLAN.md 14.10 items 2, 3, 5; 14.11 items 2, 13 |
| `no_contrasts/` | `PRJ042.deseq2` `empty` / `no_contrasts_testable`; `PRJ042.de_plots` `ok`, EDA figures only; `PRJ042.pathway` and `PRJ042.string_ppi` `skipped` / `no_contrasts` | valid | PLAN.md 14.10 item 2, last bullets |
| `hostile_valid/` | `PRJ042.pathway`, `PRJ042.deseq2` (below) | valid | consumers must escape, cap and sanitise |
| `hostile_invalid/` | `PRJ042.deseq2`, `PRJ042.pathway` (below) | **invalid, by design** | `SUMMARY_JSON` drop-and-count tests; validator negative cases |

**Staging rule.** A test stages the bundles of one set; it may add bundles of other module keys
from `ok/`, but never two bundles with the same module key (the consumers treat that as an
error). Examples: the six bundles of `ok/`; `ok/PRJ042.deseq2` + `skipped/PRJ042.wgcna` +
`empty/PRJ042.pathway`; the four bundles of `no_contrasts/`.

### ok/

| Bundle | Content |
|---|---|
| `PRJ042.deseq2` | two results tables (30 rows each; `treatedA_vs_control` 4 up / 3 down, `treatedB_vs_control` 4 up / 2 down), `normalized_counts`, `vst`, `sample_metadata`, `size_factors`, `contrasts_resolved` (both rows `contrast`, `~condition`, `ashr`), `de_summary`; no `samples_removed`, no `.rds` (the Python standard library cannot write one; the golden bundle has it). `n_samples` 6, `n_genes` 30. `replicate_correlation`: `control` n 2 0.97, `treatedA` n 2 0.93, `treatedB` n 2 0.91. `warnings`: `low_replication:treatedA_vs_control`, `low_replication:treatedB_vs_control`, `vst_small_matrix_fallback`. `params`: `alpha`, `lfc_threshold`, `shrink`, `batch_col` (null), `min_count`, `min_samples`, `min_replicates`, `allow_missing_samples`, `input_type` (task 03 brief 4.3) |
| `PRJ042.de_plots` | PNG + PDF of `pca`, `sample_distance`, per contrast `volcano`, `top_deg_heatmap`, `gene_expression` (page 1), and `venn`, `upset`; `metrics` exactly `n_samples` 6, `n_genes` 30; `warnings: []` |
| `PRJ042.pathway` | per contrast `gsea.tsv` and `ora.tsv` (both databases in one table), `gsea_curves` figure, and per database (`hallmark`, `c2`) a `gsea_dotplot` and an `ora_dotplot` figure; `mapped_fraction` 0.9; `top_pathways`: five for `treatedA_vs_control` (three `gsea`, two `ora`), two for `treatedB_vs_control`; `params` include `"dbs": "hallmark,c2"` (one string), `"geneset_source": "bundled"`, `"msigdb_release": "2026.1.Hs"` |
| `PRJ042.gsva` | `hallmark` score table, summary table, `hallmark` heatmap; `n_samples` 6, `n_genes` 30, `mapped_fraction` 0.9; `params` `species`, `dbs` `hallmark`, `method` `gsva`, `kcdf`, sizes, `geneset_source` `bundled`, `msigdb_release` |
| `PRJ042.wgcna` | soft-threshold, eigengene, membership, module-trait and summary tables (`power_source` `fallback`, `power` 9); `soft_threshold` and `module_trait_heatmap` figures; `params.min_samples` 6; `warnings`: `soft_threshold_fallback:9` |
| `PRJ042.string_ppi` | node and edge tables and network figure for `treatedA_vs_control`; for `treatedB_vs_control` (summary status `no_edges`: three mapped DEGs, no edge at score 700) a node table (`TOYGENE1`, `TOYGENE8`, `TOYGENE11`, degree 0) and a header-only edge table, no network figure; summary table; node values, DEG counts and the summary are derived from the `ok/PRJ042.deseq2` tables and one gene-level mapping; `mapped_fraction` 0.5 (6 mapped of 12 distinct selected DEGs pooled over both contrasts, PLAN.md 14.8 item 1 and the task 06 brief); `params` `species` `human`, `score` 700, `string_source` `bundled`, `string_version` `12.0` |

`msigdb_release` (`2026.1.Hs`) and `string_version` (`12.0`) are synthetic stand-ins for the
strings the real modules read from the `magic-r-enrich` image.

Every synthetic pathway bundle (`ok/`, `empty/`, `no_contrasts/`, `hostile_valid/`,
`hostile_invalid/`) records `"ora_min_degs": 0` in `params`, after `top_n` as `PATHWAY` writes it.
The real module's default is 25 (PLAN.md 14.14 item 2): an ORA list is tested only when its
`n_query` reaches the minimum, and a skipped list gets an `ora_skipped_few_degs` warning. The
synthetic ORA lists have 1 to 7 genes, so the bundles are stated at 0, the setting under which the
module tests every list and writes no skip warning; this keeps the tables and warnings as they
are. The `replicate_correlation`
values are fixed numbers, not computed from the synthetic tables.

### de_warnings/ and no_contrasts/

A skipped contrast appears in neither `metrics.contrasts` nor `de_summary.tsv`; it is carried
only by `resolved_as = skipped` in the resolved contrasts table and by its `contrast_skipped_*`
warning (PLAN.md 14.11 item 12). Removed samples are listed in `tables/PRJ042.samples_removed.tsv`
(one column `sample`, C-locale order), artifact id `deseq2.samples_removed`, type `table`,
section `eda`, kind `samples_removed`, `contrast_id` null (PLAN.md 14.11 item 2).

- `de_warnings/PRJ042.deseq2`: metadata of seven samples, `control` S01, S02, S06; `treatedA`
  S03, S04; `treatedB` S05, S07. `PRJ042_S07` has no matrix column, so `treatedB` keeps one
  sample (`~ condition` stays fittable: 6 samples, 3 coefficients). One results table
  (`treatedA_vs_control`); resolved table rows `contrast` and `skipped`; `metrics.contrasts`
  only `treatedA_vs_control`; `samples_removed.tsv` holds `PRJ042_S07`; `n_samples` 6;
  `replicate_correlation` `control` n 3 0.88, `treatedA` n 2 0.93, `treatedB` n 1 null.
  `warnings`: `samples_missing_from_matrix:1`, `low_replication:treatedA_vs_control`,
  `contrast_skipped_low_replicates:treatedB_vs_control`, `dispersion_fit_fallback`,
  `vst_small_matrix_fallback`, `vst_log2_fallback`.
- `no_contrasts/PRJ042.deseq2`: metadata as in `ok/`, but `PRJ042_S04` and `PRJ042_S06` have no
  matrix column. `empty` / `no_contrasts_testable`; no results table; the other tables for four
  samples; both resolved rows `skipped`; `de_summary.tsv` header only; `metrics.contrasts` `[]`;
  `samples_removed.tsv` holds `PRJ042_S04`, `PRJ042_S06`; `n_samples` 4;
  `replicate_correlation` `control` n 2 0.72, `treatedA` n 1 null, `treatedB` n 1 null.
  `warnings`: `samples_missing_from_matrix:2`,
  `contrast_skipped_low_replicates:treatedA_vs_control`,
  `contrast_skipped_low_replicates:treatedB_vs_control`, `vst_small_matrix_fallback`.
- `no_contrasts/PRJ042.de_plots`: `ok`, only `pca` and `sample_distance`, `n_samples` 4,
  `warnings: []` (`DE_PLOTS` adds no warning for skipped contrasts).
- `no_contrasts/PRJ042.pathway` and `no_contrasts/PRJ042.string_ppi`: `skipped` /
  `no_contrasts`, no artifacts, `mapped_fraction` null, `metrics.contrasts` `[]` (pathway),
  `warnings: []`, `params` as in `ok/` (the source is reported even when no table is read).

### Expected summary-side values (only task 07 can confirm them)

At the PLAN.md 14.10 item 4 defaults (replicate Spearman pass 0.9, warn 0.8); the summary's
`min_spearman` is the lowest non-null group value (PLAN.md 14.11 item 14). A `deseq2` bundle
with status `ok` maps to `de.status` `ok`; with status `empty` it maps to `de.status` `empty` with
`de.status_reason` set to the bundle's `status_reason` (PLAN.md 14.13 item 8, which replaces the
earlier "empty maps to ok" rule).

| Set | `de.status` | `de.replicate_correlation` | `de.skipped_contrasts` (from `contrast_skipped_*`) | `de.warnings` | Report warning box names (from `samples_removed.tsv`) |
|---|---|---|---|---|---|
| `ok/` | `ok` | `min_spearman` 0.91, `flag` `pass` | none | `low_replication:treatedA_vs_control`, `low_replication:treatedB_vs_control`, `vst_small_matrix_fallback` | none |
| `de_warnings/` | `ok` | 0.88, `warn` | `treatedB_vs_control` | the six codes above, in that order | `PRJ042_S07` |
| `no_contrasts/` | `empty`, `status_reason` `no_contrasts_testable` | 0.72, `fail` | `treatedA_vs_control`, `treatedB_vs_control` | the four codes above, in that order | `PRJ042_S04`, `PRJ042_S06` |

### hostile_valid/ and hostile_invalid/

| Bundle | What it carries | Rule broken / field to sanitise |
|---|---|---|
| `hostile_valid/PRJ042.pathway` | the `ok/` bundle with `HALLMARK_E2F_TARGETS` renamed `<script>alert(1)</script>` and `FISCHER_DREAM_TARGETS` renamed to a 130-character name in `treatedA_vs_control` (tables and `top_pathways`); the GSEA table captions end with HTML markup (`<b>`, a `javascript:` link, an `<img onerror>`); `warnings` holds `note:it's a "quoted" `backtick` detail` | valid; the report must escape names, captions and warning details; the summary replaces both names (`name_<n>`: the first fails the character pattern, the second the 120-character limit) and counts them in `omitted.names_replaced` |
| `hostile_valid/PRJ042.deseq2` | the `ok/` bundle with `replicate_correlation` replaced by 51 groups (`n` 2, `min_spearman` 0.95): `ctrl <b>grp</b>` first, then `g02` to `g51` (C-locale order) | valid; the summary keeps at most 50 groups and drops group names that fail the ID pattern (PLAN.md 14.10 item 5); the report escapes the name |
| `hostile_invalid/PRJ042.deseq2` | the `ok/` bundle with `metrics.contrasts[1].contrast_id` = `bad id;rm -rf` | `E_SCHEMA` at `/metrics/contrasts/1/contrast_id` only |
| `hostile_invalid/PRJ042.pathway` | the `ok/` bundle with seven distinct, sorted `top_pathways` for `treatedA_vs_control` | `E_SCHEMA` at `/metrics/contrasts/0/top_pathways` (more than 5) only |

## fixtures/multiqc_data*/

Synthetic MultiQC 1.35 output in four directories, each passed whole as the `multiqc_data`
input of `SUMMARY_JSON`: `multiqc_data/`, `multiqc_data_no_raw/`, `multiqc_data_no_kraken/`,
`multiqc_data_hostile_ids/`. Sample values, decoys, expected flags and counters:
[`fixtures/multiqc_data/README.md`](fixtures/multiqc_data/README.md).

## fixtures/sample_status/

The pipeline's `pipeline_info/failed_samples.tsv` (PLAN.md 14.10 item 1), input `sample_status`
of `SUMMARY_JSON`: tab-separated, header `sample`, `stage`, `reason` (`stage` `trimming` or
`filtering`; `reason` `no_reads`), `\n` line endings. Pass the file, not the directory.

| File | Rows after the header |
|---|---|
| `one_dropped/failed_samples.tsv` | `PRJ042_S07 trimming no_reads` (the sample dropped after fastp in the MultiQC fixture) |
| `none_dropped/failed_samples.tsv` | none (header only, as when nothing failed) |
| `hostile_id/failed_samples.tsv` | `PRJ042_S07 trimming no_reads`; `PRJ042_S08; DROP TABLE filtering no_reads` (the ID fails the pattern and is dropped and counted in `omitted.sample_ids`) |

## golden/

The real `DESEQ2` bundle `golden/SRP254919.deseq2/` belongs to task 03, which documents it in
`golden/README.md`.

## Decisions on bundle content (user, 2026-12-08)

Both bundles below were first built to the letter of the task 02 brief and then changed, on the
user's decision, to match what the real modules write.

- `empty/PRJ042.pathway`: like a real `PATHWAY` run that ends `empty` / `no_enriched_sets`
  (task 05 brief), it lists per contrast `tables/PRJ042.<contrast_id>.gsea.tsv` (kind
  `gsea_table`, id `pathway.gsea_table.<contrast_id>`) and `tables/PRJ042.<contrast_id>.ora.tsv`
  (kind `ora_table`, id `pathway.ora_table.<contrast_id>`) with every tested set and no set at
  `padj < 0.05` (the `ok/` sets with weaker statistics), and no plot: dot plots and enrichment
  curves are drawn only for significant sets. `top_pathways` is `[]` for both contrasts,
  `mapped_fraction` 0.9. Consumers: the summary is unchanged (`top_pathways` `[]`); the report
  receives four embeddable tables for this bundle; whether an `empty` bundle's tables are
  embedded or only its status line is shown is task 07's choice (PLAN.md 7.6).
- `ok/PRJ042.string_ppi`: like a real `STRING_PPI` run (task 06 brief), the `no_edges` contrast
  `treatedB_vs_control` has a node table (three mapped DEGs, `TOYGENE1` and `TOYGENE8` up,
  `TOYGENE11` down, degree 0, values from the `ok/PRJ042.deseq2` `treatedB_vs_control` table;
  `TOYGENE1` is a DEG of both contrasts and maps in both) and a header-only
  edge table (`string_ppi.ppi_node_table.treatedB_vs_control`,
  `string_ppi.ppi_edge_table.treatedB_vs_control`), and no network figure. The `ok/` set
  therefore has two more embeddable tables than before; the summary is unchanged
  (`optional_modules.string_ppi` `ok`).
- Consistency corrections (2026-12-08): `ok/PRJ042.string_ppi` `metrics.mapped_fraction` is 0.5
  (was 0.8, which the bundle's own tables contradict); the `treatedA_vs_control` node values are
  taken from the `ok/PRJ042.deseq2` table (directions and degrees unchanged); every ORA table's
  `n_universe` is 27 (was 28, more than the 27 genes that `mapped_fraction` 0.9 of 30 allows).
  Every metric a manifest states and its own tables can derive agrees, except in the deliberately
  hostile bundles and the `replicate_correlation` values: those are fixed by the task 02 brief to
  give the `pass`, `warn` and `fail` flags, while a Spearman computation on the synthetic
  `normalized_counts.tsv` tables gives about 0.98 to 0.99 for every group.
