# rnaseq_GSE52778: airway smooth muscle, full-size HPC validation manifest

Inputs of the `magic-rnaseq` HPC validation run on the public dataset **GSE52778** (GEO; SRA
study SRP033351): human airway smooth muscle cells from four donor cell lines, untreated or
treated with albuterol, dexamethasone or both; Illumina HiSeq 2000, paired-end, 63 bp per mate.
12 of the 16 runs are used (the four not used were never downloaded). Sample IDs are opaque
(`AW_S01` to `AW_S16`, numbered in run-accession order, gaps for the runs not used); cell lines
are coded `CL1` to `CL4`.

No sequence data is kept here; the FASTQ files are the ENA files of the 12 runs, read in place.

## Files

| File | Content |
|---|---|
| `samplesheet.csv` | the pipeline samplesheet: 12 samples, `fastq_1` and `fastq_2` of each run, strandedness `auto`. Every FASTQ path starts with the placeholder `__FASTQ_DIR__`, the directory that holds the 24 files; replace it before use, e.g. `sed 's#__FASTQ_DIR__#/path/to/fastq#' samplesheet.csv > samplesheet.local.csv` |
| `metadata.csv` | `sample`, `condition` (`untreated`, `alb`, `dex`, `alb_dex`), `cell_line` (`CL1` to `CL4`) |
| `contrasts.csv` | three contrasts against `untreated` (`alb_vs_untreated`, `dex_vs_untreated`, `alb_dex_vs_untreated`), each also as a `<contrast_id>_nobatch` row whose `formula` is `~ condition`; run with `--batch_col cell_line`, the plain rows use `~ cell_line + condition` |
| `genes_of_interest.txt` | seven genes for `--genes_of_interest` |
| `fastq_sizes.tsv` | `file`, `bytes`, `md5` of the 24 FASTQ files |

`metadata.csv`, `contrasts.csv` and `genes_of_interest.txt` are byte-identical to the inputs of
the workstation run that the HPC run is compared with. Expected results of the design: with
one `alb` sample, `alb_vs_untreated` and its `_nobatch` row are skipped
(`contrast_skipped_low_replicates`); the other four contrasts are tested.

The sizes and MD5 sums of `fastq_sizes.tsv` are those of the ENA files; on 2026-12-11 they were
checked against the workstation copies used for the comparison run (24 of 24 equal).

## Reference and run

- Reference: GENCODE release 50, GRCh38.p14 primary assembly
  (`GRCh38.primary_assembly.genome.fa.gz`, `gencode.v50.primary_assembly.annotation.gtf.gz`),
  genome key `GRCh38` of `magic-configs` (`--genome GRCh38`). Contaminant screen: Kraken2
  Standard-16 database `k2_standard_16_GB_20261022`, `--bracken_read_length 50`.
- Pipeline: `magic-rnaseq` commit `50f67d728a71bbb2f84c19535cbcde73832c1d03`.
- How to run, check and copy back: the validation runbook, which is kept with the validation
  records and not in a repository.
