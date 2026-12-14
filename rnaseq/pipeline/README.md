# rnaseq/pipeline: test inputs for the magic-rnaseq pipeline

Small inputs for the `magic-rnaseq` test profile (`conf/test.config`) and pipeline tests.
Everything here is public data or synthetic; every file is a few kB. FASTQ files and the
genome FASTA are **referenced by URL and not copied**.

## Source data

- Organism: *Saccharomyces cerevisiae*, chromosome I only.
- Reads: GEO **GSE110004**, SRA runs **SRR6357070 to SRR6357076**, as subsampled by
  nf-core/test-datasets (101 nt reads, 50,000 per file).
- Commit pins in nf-core/test-datasets (both are the pins nf-core/rnaseq 3.28.0 uses):
  - `C = 626c8fab639062eade4b10747e919341cbf9b41a` (rnaseq data: reads, genome, GTF, BBSplit refs)
  - `K = eb0cbf73c3f103f8aeda9878ba200e92b4d045d8` (modules data: sarscov2 Kraken2 + Bracken
    database, sarscov2 genome)
- URL forms used in the files below:
  - FASTQ: `https://raw.githubusercontent.com/nf-core/test-datasets/C/testdata/GSE110004/SRR63570NN_{1,2}.fastq.gz`
  - Genome (set by the test profile): `https://raw.githubusercontent.com/nf-core/test-datasets/C/reference/genome.fasta` (one contig `I`, 230,218 bp)
  - Kraken2 + Bracken (set by the test profile): `https://raw.githubusercontent.com/nf-core/test-datasets/K/data/genomics/sarscov2/genome/db/kraken2_bracken.tar.gz`

## Sample IDs

Opaque IDs replace the upstream sample names of nf-core/test-datasets
`samplesheet/v3.10/samplesheet_test.csv` (at commit `C`):

| Sample ID | SRA run(s) | Layout | Upstream sample name | Declared strandedness |
|---|---|---|---|---|
| `PRJ001_S01` | SRR6357070, SRR6357071 (two rows, merged) | paired | `WT_REP1` | `auto` |
| `PRJ001_S02` | SRR6357072 | paired | `WT_REP2` | `reverse` |
| `PRJ001_S03` | SRR6357073 (`_1` only) | single | `RAP1_UNINDUCED_REP1` | `reverse` |
| `PRJ001_S04` | SRR6357074, SRR6357075 (`_1` only, two rows, merged) | single | `RAP1_UNINDUCED_REP2` | `reverse` |
| `PRJ001_S05` | SRR6357076 | paired | `RAP1_IAA_30M_REP1` | `reverse` |
| `PRJ001_REV` | SRR6357072 as given | paired | `WT_REP2` | `auto` |
| `PRJ001_FWD` | SRR6357072 with `_1` and `_2` swapped | paired | `WT_REP2` | `auto` |

The library is reverse-stranded (upstream declares `reverse`).

## Files

| File | Content |
|---|---|
| `samplesheet.csv` | 7 rows, 5 samples (table above), header `sample,fastq_1,fastq_2,strandedness`. Mirrors upstream `samplesheet_test.csv`. `PRJ001_S01` is `auto`, so the Salmon index is always built (strandedness inference runs Salmon). |
| `samplesheet_strandedness.csv` | 2 rows, both `auto`: `PRJ001_REV` must resolve to `reverse`, `PRJ001_FWD` (same files, mates swapped) must resolve to `forward`. |
| `metadata.csv` | `sample,condition,batch,layout`. Conditions: `WT` (S01, S02), `RAP1_UNINDUCED` (S03, S04), `RAP1_IAA_30M` (S05), from the upstream sample names. `batch` and `layout` are **synthetic** (see below). |
| `contrasts.csv` | `RAP1_UNINDUCED_vs_WT` and `RAP1_IAA_30M_vs_WT`, both on `condition` with reference `WT`; `formula` and `comparison` empty. |
| `yeast_toy.gmt` | Four **synthetic** gene sets of `gene_id` values (use `pathway_gmt_id_type = ensembl`). |
| `reference/genes.chrI.gtf.gz` | Upstream `reference/genes.gtf.gz` (commit `C`) minus its one row on contig `not_in_genome`. |
| `bbsplit_fasta_list.txt` | `sarscov2` (`C/reference/GCA_009858895.3_ASM985889v3_genomic.200409.fna`) and `human` (`C/reference/chr22_23800000-23980000.fa`). The sarscov2 genome is unrelated to yeast chromosome I: reads cut from it are sent entirely away from the primary genome. |
| `sortmerna_fasta_list.txt` | One line: `K/data/genomics/sarscov2/genome/genome.fasta`, a stand-in rRNA database (as in the upstream SortMeRNA module test). |
| `invalid/*.csv` | Inputs that start-up validation must reject (table below). |

### Synthetic columns and sets

- `batch` (`b1`: S01, S03, S05; `b2`: S02, S04) is deliberately **not confounded** with
  `condition`: every condition with two samples has one sample in each batch, so
  `~ batch + condition` is full rank (4 coefficients, 5 samples).
- `layout` (`paired` or `single`) is an extra covariate column, present to prove that such
  columns are accepted.
- `RAP1_IAA_30M` has **one sample**. Under the default `de_min_replicates = 2`, DESeq2 skips the
  contrast `RAP1_IAA_30M_vs_WT` (warning `contrast_skipped_low_replicates`), and
  `RAP1_UNINDUCED_vs_WT` (2 vs 2) is tested with a `low_replication` warning.
- The GMT sets lie inside the default pathway size window (10 to 500): A 35 genes, B 35, C 40,
  D 42.

### Derivation commands

GTF (exactly one row removed, 124 distinct `gene_id` values remain; `gzip -n` keeps the bytes
stable):

```bash
C=626c8fab639062eade4b10747e919341cbf9b41a
curl -sfL -o genes.gtf.gz https://raw.githubusercontent.com/nf-core/test-datasets/$C/reference/genes.gtf.gz
zcat genes.gtf.gz | awk -F'\t' '$1 == "I"' | gzip -n > reference/genes.chrI.gtf.gz
```

GMT (sorted `gene_id` list in C locale; sets A to C are consecutive blocks, D is every third
gene):

```bash
zcat reference/genes.chrI.gtf.gz | grep -o 'gene_id "[^"]*"' | cut -d'"' -f2 | LC_ALL=C sort -u \
  | awk -v OFS='\t' '{ g[NR] = $1 }
      function set(name, desc, from, to, step,   i, s) { s = name OFS desc; for (i = from; i <= to; i += step) s = s OFS g[i]; print s }
      END {
        set("YEAST_TOY_SET_A", "synthetic: sorted gene_id 1-35", 1, 35, 1)
        set("YEAST_TOY_SET_B", "synthetic: sorted gene_id 36-70", 36, 70, 1)
        set("YEAST_TOY_SET_C", "synthetic: sorted gene_id 71-110", 71, 110, 1)
        set("YEAST_TOY_SET_D", "synthetic: every third sorted gene_id from 1", 1, NR, 3)
      }' > yeast_toy.gmt
```

The CSV files were written by hand from the tables above.

### `invalid/`

| File | What it breaks | Expected failure |
|---|---|---|
| `samplesheet_bad_id.csv` | sample ID `PRJ001 S01` contains a space | samplesheet schema |
| `samplesheet_inconsistent.csv` | `PRJ001_S01` has a paired and a single-end row; `PRJ001_S04` has rows with `reverse` and `forward` | start-up check: all rows of a sample must agree on layout and strandedness |
| `metadata_missing_sample.csv` | `metadata.csv` without `PRJ001_S05` | start-up check: sample missing from `--metadata` |
| `metadata_extra_sample.csv` | `metadata.csv` plus `PRJ001_S99` | start-up check: sample not present in `--input` |
| `metadata_duplicate_sample.csv` | `metadata.csv` with the `PRJ001_S05` row repeated, identical values | metadata schema (`uniqueEntries` on `sample`): a repeated sample ID stops the run |
| `contrasts_bad_id.csv` | contrast ID with spaces | contrasts schema |
| `contrasts_bad_formula.csv` | `formula` `~ log(condition)` (a function call) | contrasts schema (`formula` pattern) |
| `contrasts_unknown_column.csv` | `formula` `~ genotype + condition`; `genotype` is not a metadata column | start-up check: formula terms must be metadata columns |
| `contrasts_numeric_formula.csv` | `formula` `~ 0 + condition`; the numeric term `0` is not a metadata column | start-up check: formulas hold only metadata column names and `~ + * :` |

## Kraken2 + Bracken test database

The archive `kraken2_bracken.tar.gz` (49 kB) holds one top-level directory `kraken2_bracken/`
with `hash.k2d`, `opts.k2d`, `taxo.k2d`, `database.kraken`, `database100mers.kmer_distrib`,
`database100mers.kraken`, `database150mers.kmer_distrib` and `database150mers.kraken`. It
supports Bracken read lengths **100 and 150 only**. The test reads are 101 nt, so the test
profile sets `bracken_read_length = 100` (the pipeline default is 150).
