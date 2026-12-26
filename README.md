# MaGIC-TestData

Small test fixtures and samplesheet manifests for the MaGIC Nextflow modules and pipelines.

Rules:

- Public or synthetic data only, with opaque sample IDs (`PRJ042_S01`). No internal or
  client-derived samples, even subsampled.
- No file over 10 MB. Full-size validation data stays outside git and is referenced only by
  manifests (`manifests/hpc_full/`).
- Prefer upstream fixtures (`nf-core/test-datasets`) and read them by URL; add a file here only
  when upstream has nothing suitable.
- Every fixture documents its public accession (or "synthetic") and its exact derivation.

Consumers read this repository through one variable, `MAGIC_TESTDATA_BASE`: the absolute path of
a local checkout, with no trailing slash. The `nfx` wrapper sets it to the sibling checkout in
the workspace; CI checks this repository out beside the code and sets it to that path.

## Index

| Path | Used by | Documentation |
|---|---|---|
| `rnaseq/de/` | `magic-modules` tests of the downstream modules (`TXIMPORT`, `DESEQ2`, `DE_PLOTS`, `PATHWAY`, `GSVA`, `WGCNA`, `STRING_PPI`, `QUARTO_REPORT`) and the `DIFFERENTIAL_ANALYSIS` subworkflow; the MultiQC and sample-status fixtures also serve the `magic-rnaseq` local module `SUMMARY_JSON` (`modules/local/summary_json`) | [`rnaseq/de/README.md`](rnaseq/de/README.md) |
| `rnaseq/pipeline/` | `magic-rnaseq` pipeline tests (samplesheets, metadata, contrasts, toy references) | [`rnaseq/pipeline/README.md`](rnaseq/pipeline/README.md) |
| `scrnaseq/pipeline/` | `magic-scrnaseq` pipeline tests (synthetic input tables, valid and invalid, for every samplesheet rule; placeholder FASTQ, reference, whitelist and matrix files) | [`scrnaseq/pipeline/README.md`](scrnaseq/pipeline/README.md) |
| `scrnaseq/pbmc_tiny/` | `magic-scrnaseq` and `magic-modules` single-cell tests that align reads and need real cells (two samples of real 10x 3' v3 reads cut from a public CC BY 4.0 PBMC dataset, a mini GRCh38 genome, a synthetic transgene, a miniature whitelist, STARsolo outputs and truth tables) | [`scrnaseq/pbmc_tiny/README.md`](scrnaseq/pbmc_tiny/README.md) |
| `scrnaseq/annotation/` | `magic-scrnaseq` annotation tests (synthetic SingleR reference and CellTypist model, passed as explicit paths) | [`scrnaseq/annotation/README.md`](scrnaseq/annotation/README.md) |
| `scrnaseq/stage_groups/` | `magic-modules` tests of `QUARTO_STAGE` bundle groups (synthetic groups `pseudobulk` and `subsets` with manifest schema 1.1, and invalid group entries) | [`scrnaseq/stage_groups/README.md`](scrnaseq/stage_groups/README.md) |
| `scrnaseq/report_menus/` | `magic-modules` tests of `QUARTO_ASSEMBLE` navbar menus, the menu script and the carried query keys (thirteen synthetic frozen stage notebooks with cell-type and contrast navigations and test links) | [`scrnaseq/report_menus/README.md`](scrnaseq/report_menus/README.md) |
| `scrna/skeleton/` | `magic-modules` tests of `QUARTO_STAGE` and `QUARTO_ASSEMBLE` (synthetic bundles with manifest schema 1.1, frozen stage notebooks) | [`scrna/skeleton/README.md`](scrna/skeleton/README.md) |
