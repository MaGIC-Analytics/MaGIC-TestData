# scrnaseq/pbmc_tiny: a real tiny 10x 3' v3 fixture

Two samples of **real** 10x Genomics Single Cell 3' v3 reads, small enough for public CI and
deep enough that STARsolo, Cell Ranger and the steps after them find cells: 200 cells and
1,800 low-count background barcodes per sample, on two lanes, aligned against a mini genome
of chosen GRCh38 loci with a synthetic transgene. The cells carry mitochondrial, ribosomal
and `MALAT1` counts, cell-cycle genes and four PBMC classes (T, B, monocyte, NK) that
separate on clustering; a known subset of cells carries transgene reads. The folder also
holds the STARsolo outputs these reads give and truth tables per barcode.

Consumers read this folder through `MAGIC_TESTDATA_BASE`, e.g.
`"${params.magic_testdata_base}/scrnaseq/pbmc_tiny/input/starsolo_10x_3p_v3.csv"`. **Paths
inside the tables of `input/` are relative to this folder**; nf-schema resolves a relative
path against the launch directory, so a consumer either launches from this folder or
writes a copy of the table with each path prefixed by
`$MAGIC_TESTDATA_BASE/scrnaseq/pbmc_tiny/`.

```text
scrnaseq/pbmc_tiny/
  README.md      this file
  fastq/         read 1 and read 2 of both samples, lanes L001 and L002
  reference/     mini genome (FASTA, GTF, slice table), transgene (FASTA, GTF),
                 miniature whitelist, STARsolo cell-filter numbers
  input/         --input tables (STARsolo, Cell Ranger) and a --metadata table
  expected/      STARsolo output per sample (Solo.out) and truth/ tables
  cellranger_outs/  Cell Ranger matrices and metrics summary per sample
  scripts/       derivation from the public archive, rebuild of expected/, check
```

## Source and licence

The reads are a subset of the public dataset **"1k PBMCs from a Healthy Donor (v3
chemistry)"** by **10x Genomics**, licensed under the Creative Commons Attribution 4.0
International licence (CC BY 4.0, <https://creativecommons.org/licenses/by/4.0/>). Source
archive: <https://cf.10xgenomics.com/samples/cell-exp/3.0.0/pbmc_1k_v3/pbmc_1k_v3_fastqs.tar>
(5,549,312,000 bytes, sha256
`873f6511a7cb732c0a709d2fb9201ca4f1230a70f3a04e46c0198a9e4be896fd`). **This fixture is a
modified subset** of that dataset: cells and barcodes were chosen, reads were selected and
thinned as described below, the cells were split into two artificial samples, and synthetic
transgene reads were added. The split into `PRJ043_S01` and `PRJ043_S02` is not
biological: both samples come from the same donor and the same library.

The mini genome is cut from the GRCh38 primary assembly with the GENCODE release 50
annotation (Ensembl 116): `GRCh38.primary_assembly.genome.fa.gz` and
`gencode.v50.primary_assembly.annotation.gtf.gz`.

## IDs

Samples `PRJ043_S01` and `PRJ043_S02`, the Illumina sample numbers `S1` and `S2`. No barcode
appears in both samples.

## Reads (`fastq/`)

Illumina delivery names, `<sample>_S<n>_L00<lane>_R<read>_001.fastq.gz`; each read pair sits
in the lane it was delivered in. Read 1 is 28 bases (16-base cell barcode, 12-base UMI) and
read 2 is 91 bases of cDNA, sense strand; this is the vendor's definition of the chemistry
(`SC3Pv3-polyA` in Cell Ranger 11.0.0: barcode on read 1 at offset 0, length 16; UMI on read
1 at offset 16, length 12; cDNA on read 2; strand `+`). **Read names, bases, base qualities
and read lengths are as delivered**; no read is trimmed and no quality is binned.

| Sample | Lane | Read pairs | Of them: cDNA mapped into the mini genome | unmapped | transgene (synthetic) |
|---|---|---|---|---|---|
| `PRJ043_S01` | L001 | 64,256 | 61,981 | 1,982 | 293 |
| `PRJ043_S01` | L002 | 63,805 | 61,529 | 1,961 | 315 |
| `PRJ043_S02` | L001 | 65,764 | 63,362 | 2,191 | 211 |
| `PRJ043_S02` | L002 | 64,785 | 62,379 | 2,152 | 254 |

How the read pairs were chosen, per chosen barcode (cells and background alike):

- **Mapped pairs.** The whole archive (66,601,887 read pairs) was aligned with STARsolo
  against the mini genome with the transgene appended. A pair is taken when its raw
  barcode equals the chosen barcode exactly, its primary alignment has **at most two
  mismatches**, and every alignment of it lies inside one slice of the mini genome. Reads
  with more mismatches are mostly reads of other loci (repeats, paralogues) that a genome
  of a few loci attracts; reads aligned across a spacer are artefacts of the same kind.
- **Thinning** (seeded, 42). A molecule is a barcode, a raw UMI and a gene (or a 1-kb
  locus for reads outside genes). Of the molecules of the abundant classes only a share is
  kept: **mitochondrial 10%, ribosomal 30%, `MALAT1` 30%**; every other molecule is kept.
  Of each kept molecule one read pair is kept, and a second one for **10%** of the
  molecules that have more. So the mitochondrial, ribosomal and `MALAT1` percentages of
  this fixture are **not biological values**, and its sequencing saturation (about 0.09
  in STARsolo's summary) is **not a real value**: it is only above zero.
- **Unmapped pairs.** A seeded **0.05%** of the pairs of the same barcodes whose cDNA read
  does not align to the mini genome at all.
- **Transgene pairs** are appended at the end of each lane file (below).

## Cells and background barcodes

Cells were found from the mini-genome counts alone: STARsolo `EmptyDrops_CR` on the whole
archive called 1,215 cells. Each was given a class by marker molecules (counted from the
reads kept by the rule above): T (`CD3D`, `CD3E`, `IL7R`), B (`MS4A1`, `CD79A`),
monocyte (`LYZ`, `CD14`), NK (`NKG7`, `GNLY`, with at most one CD3 molecule per eight NK
molecules, because cytotoxic T cells carry `NKG7` and `GNLY` too). A class needs at least
three marker molecules and four times the next class; 109 cells stayed unassigned and were
not used. From cells with at least 600 molecules, cells with haemoglobin counts were taken
first (13 of 1,215 cells have any) and the rest by a seeded order; the two samples have
different class mixes on purpose.

Figures of the committed reads, from STARsolo (`GeneFull_Ex50pAS`, `expected/`):

| Sample | Cells | T | monocyte | B | NK | Median UMIs per cell | Range | Cells with transgene | Background barcodes |
|---|---|---|---|---|---|---|---|---|---|
| `PRJ043_S01` | 200 | 100 | 50 | 25 | 25 | 395 | 124 to 1,109 | 67 | 1,800 |
| `PRJ043_S02` | 200 | 70 | 75 | 30 | 25 | 399 | 103 to 1,554 | 53 | 1,800 |

Median UMIs per class: `PRJ043_S01` T 395, monocyte 472, B 331, NK 324; `PRJ043_S02` T
396, monocyte 483, B 306, NK 332. The depth is a compromise with the size of the folder:
the reads of the 2 × 200 cells at about 400 UMIs take 14.2 MB.

What the cells show (a quick CPU clustering with scanpy: normalised, log1p, PCA, kNN graph,
Leiden at seed 42, on the genes other than the mitochondrial, ribosomal, `MALAT1` and
transgene ones): four clusters per sample that match the four classes (adjusted Rand index
0.90 in each sample, 0.86 for both together); every cell has mitochondrial, ribosomal and
`MALAT1` counts; 399 of 400 cells have S-phase counts and all have G2M counts.
**Haemoglobin counts are rare**: 3 cells of `PRJ043_S01` and 6 of `PRJ043_S02`, because the
source has almost no red-cell signal (13 of 1,215 cells); a test that needs haemoglobin in
most cells cannot use this fixture.

**Background barcodes** are empty droplets of the same data: barcodes not called as cells,
with 1 to 5 molecules in the mini genome before and after thinning. In the committed reads
they hold 1 UMI (1,589 and 1,593 barcodes), 2 (189, 184), 3 (20, 21) or 4 (2, 2), and
2,179 and 2,198 read pairs (about 0.1 MB gzipped per sample). STARsolo calls none of them.

## Transgene `uvGFP` (`reference/uvGFP.fa`, `reference/uvGFP.gtf`)

**The sequence is synthetic.** It is 720 random bases (seed 42; GC 48.6%, no homopolymer
longer than five), named `uvGFP` for the tests; **it is not the gene of the GFPuv protein
and codes for nothing**. Candidates were drawn in a fixed order and the first one kept
whose 20-mers, on either strand, occur nowhere in the GRCh38 primary assembly (1,402
20-mers searched with `grep -F` over the whole assembly, upper-cased, lines joined so that
no 20-mer is missed at a line break; none found, while three 20-mers of the mini genome
searched the same way were found). Tiled 91-base reads of the contig (every 5 bases, both
strands, 252 reads) do not align to the mini genome with STAR. The GTF holds one `gene`,
`transcript` and `exon` record over the whole contig, with `gene_id`, `gene_name`,
`transcript_id` and `gene_type` (`protein_coding`, so that no biotype filter drops it),
for `--extra_fasta` and `--extra_gtf`.

Transgene reads are spiked into a seeded 30% of the cells of each sample and into no
other barcode: 1 to 12 molecules per cell, each with its own random UMI and the cell's
barcode on read 1, a sense fragment within the last 390 bases of the contig on read 2, and a
second read pair for a seeded 30% of the molecules. Their base qualities are copied from
delivered read pairs of the same sample. Their names start with `SYNTHETIC:1:uvGFP:`.
`PRJ043_S01`: 67 cells, 459 molecules, 608 read pairs; `PRJ043_S02`: 53 cells, 351
molecules, 465 read pairs. `expected/truth/transgene.tsv` lists them; STARsolo counts
exactly these molecules.

## Mini genome (`reference/`)

`genome.fa.gz` is cut from GRCh38: every chosen gene with 2,000 bases on each side, slices
that overlap merged, all of `chrM`. The slices of one chromosome are joined in genomic order
on one contig named after the chromosome, with **1,000 `N` between neighbouring slices**,
so that no read aligns across a join (checked on the committed reads: no alignment spans two
slices). `slices.tsv` maps every slice to its source coordinates and to its place on the
mini contig. 31 slices on 16 contigs; 656,879 bases, 657,599 with the transgene.

**STAR's small-genome argument** on this genome is
`--genomeSAindexNbases min(14, floor(log2(GenomeLength)/2 - 1))` = **8** (length 657,599
with the spacers and the transgene; 8 without the transgene as well).

`genes.gtf.gz` holds every GENCODE v50 gene that lies wholly inside a slice, with all its
records and attributes unchanged and its coordinates shifted; a gene only partly inside a
slice is left out whole. 111 genes: 44 protein-coding, 20 lncRNA, 24 mitochondrial RNA
genes and 23 other small RNA genes and pseudogenes.

Chosen genes and why they are there:

| Gene | Chromosome | Why |
|---|---|---|
| all 37 genes of `chrM` | chrM | mitochondrial percentage |
| `MALAT1` | chr11 | `MALAT1` percentage |
| `RPS12`, `RPS27`, `RPS29`, `RPL13`, `RPL32`, `RPL41` | chr6, chr1, chr14, chr16, chr3, chr12 | ribosomal percentage |
| `HBB`, `HBA1`, `HBA2` | chr11, chr16, chr16 | haemoglobin percentage |
| `PCNA`, `NASP`, `SLBP`, `UNG`, `GMNN`, `TYMS` | chr20, chr1, chr4, chr12, chr6, chr18 | S-phase genes of the cell-cycle lists of `magic-py-sc-core` |
| `HMGB2`, `JPT1`, `ANP32E`, `TUBB4B`, `CKS1B`, `TMPO` | chr4, chr17, chr1, chr9, chr1, chr12 | G2M-phase genes of the same lists |
| `CD3D`, `IL7R` | chr11, chr5 | T-cell markers |
| `MS4A1`, `CD79A` | chr11, chr19 | B-cell markers |
| `LYZ`, `CD14` | chr12, chr5 | monocyte markers |
| `NKG7` | chr19 | NK-cell marker |
| `GNLY` | chr2 | added lineage gene: `NKG7` alone does not tell NK cells from cytotoxic T cells |
| `CD3E` | chr11 | added lineage gene: `CD3D` alone gives too few T-cell molecules at this depth (`CD3G`, between the two, reaches beyond the `CD3D` slice and is left out) |
| `ENSG00000289809` | chr3 | the readthrough gene over `RPL32`, taken in whole (below) |

**Records a GTF biotype filter can remove** (the 10x allow-list keeps protein-coding,
lncRNA and IG/TR genes):

- Pseudogenes: `RPL32P29` (processed, inside `RPS29`), `GPR160P1` (processed, beside
  `GNLY`), `RHOQP1` (processed), `ENSG00000278009` (unprocessed), `IFT122P1` (transcribed
  unprocessed), `RNA5SP384` (rRNA pseudogene).
- A readthrough gene: `ENSG00000289809` (`gene_type` `protein_coding`, 2 transcripts, one
  of them tagged `readthrough_transcript` in its 12 records), which spans `RPL32` on the
  other strand.
- Small RNA genes: snoRNA (6), misc_RNA (6), snRNA, miRNA, sRNA, ribozyme, TEC (1 each),
  and the 22 `Mt_tRNA` and 2 `Mt_rRNA` genes of `chrM`.

`whitelist.txt` is the **miniature whitelist**: the 4,000 barcodes present in the reads
(400 cells and 3,600 background barcodes), sorted, one per line. Every one of them is in
Cell Ranger 11.0.0's own 3' v3 barcode list (checked against it; that list itself is not
here).

`starsolo_cell_filter.txt` holds the value of `--soloCellFilter` for this fixture, word for
word: `EmptyDrops_CR 200 0.99 10 500 2000 25 0.01 2000 0.01 10000` (below).

## Tables (`input/`)

| File | Content |
|---|---|
| `starsolo_10x_3p_v3.csv` | `--input` for STARsolo: both samples, two lanes each, `modality` `gex`, `chemistry` `10x_3p_v3` |
| `cellranger_auto.csv` | the same rows with `chemistry` `auto`, for Cell Ranger |
| `metadata.csv` | `--metadata`: `PRJ043_S01` control, `PRJ043_S02` treated, one batch |

## Expected outputs (`expected/`)

`expected/<sample>/Solo.out/` is STARsolo's output for the committed reads of each sample:
`Gene`, `GeneFull_Ex50pAS` and `Velocyto`, each with `raw/` and `filtered/`, plus
`Barcodes.stats`, `Features.stats`, `Summary.csv` and `UMIperCellSorted.txt`, as STAR
2.7.11b writes them (no BAM, no log). Made with `scripts/rebuild_expected.sh`: STAR indexes
`genome.fa.gz` with `uvGFP.fa` appended and `genes.gtf.gz` with `uvGFP.gtf` appended (**no
biotype filter**), then counts each sample's two lanes with

```text
--soloType CB_UMI_Simple --soloCBstart 1 --soloCBlen 16 --soloUMIstart 17 --soloUMIlen 12
--soloStrand Forward --soloCBwhitelist reference/whitelist.txt
--soloFeatures Gene GeneFull_Ex50pAS Velocyto
--soloUMIdedup 1MM_CR --soloCBmatchWLtype 1MM_multi_Nbase_pseudocounts
--soloUMIfiltering MultiGeneUMI_CR --clipAdapterType CellRanger4 --outFilterScoreMin 30
--soloCellFilter <reference/starsolo_cell_filter.txt> --outSAMtype None --runRNGseed 42
```

STARsolo calls exactly the 200 cells of each sample and no background barcode.

**Scaled cell-calling numbers.** The defaults of these tools are made for tens of thousands
of barcodes; this fixture has about 2,000 barcodes with counts per sample (200 cells at
ranks 1 to 200, 1,800 background barcodes of 1 to 4 UMIs after them). They belong in test
configurations only.

| `EmptyDrops_CR` field | Default | Here | Why |
|---|---|---|---|
| nExpectedCells | 3000 | 200 | the cells per sample |
| maxPercentile | 0.99 | 0.99 | unchanged |
| maxMinRatio | 10 | 10 | unchanged: the first threshold is the 99th-percentile UMI count of the top 200 barcodes over 10 |
| indMin | 45000 | 500 | the ambient profile is taken from barcodes ranked 500 to 2,000, which are all background; the defaults lie beyond the last barcode with counts |
| indMax | 90000 | 2000 | as above |
| umiMin | 500 | 25 | a candidate needs 25 UMIs: above every background barcode (at most 5), below the smallest cell (103); the default is above most cells here |
| umiMinFracMedian | 0.01 | 0.01 | unchanged |
| candMaxN | 20000 | 2000 | at most every barcode with counts |
| FDR | 0.01 | 0.01 | unchanged |
| simN | 10000 | 10000 | unchanged |

For the other two tools, per sample:

- **CellBender:** `--expected-cells 200`, `--total-droplets-included 300` and
  `--low-count-threshold 1`. The background droplets hold 1 to 4 UMIs, so the low-count
  threshold must be below its default of 5, or they are left out of its model. Only 411
  and 407 barcodes of the two samples hold more than 1 UMI, so the total must stay well
  below that number: with 1,000 CellBender finds no droplet between the threshold and the
  level of the empty droplets and stops with an error.
- **Cell Ranger:** `expect-cells 200`.

`expected/truth/` (from `scripts/make_truth.py`):

- `barcodes.tsv`: every barcode of the reads with its `sample`, `role` (`cell` or
  `background`), `class` (`T`, `B`, `monocyte`, `NK`; `background`), `umis` (its total in
  `GeneFull_Ex50pAS/raw`), `called` (in `GeneFull_Ex50pAS/filtered`) and `transgene_umis`
  (spiked molecules).
- `transgene.tsv`: the spiked cells with their `sample`, `transgene_umis`,
  `transgene_read_pairs` and `starsolo_umis` (the `uvGFP` count in
  `GeneFull_Ex50pAS/raw`, equal to `transgene_umis` in every row).

**Cell Ranger outputs (`cellranger_outs/<sample>/`).** For each sample, Cell Ranger
11.0.0's capture-level `raw_feature_bc_matrix.h5` (all 2,000 barcodes with counts) and
`filtered_feature_bc_matrix.h5`, and its `metrics_summary.csv`, under Cell Ranger's own file
names; no web summary and no BAM. Made with the `cellranger/buildref` and `cellranger/count`
modules of MaGIC-Modules, offline: the reference is `genome.fa.gz` with `uvGFP.fa` appended
and `genes.gtf.gz` with `uvGFP.gtf` appended (**no biotype filter**, as for `expected/`),
built with `cellranger buildref gex --ref-version pbmc_tiny_1`; each sample's two lanes are
counted with `cellranger count`, chemistry left to detection (detected: Single Cell 3' v3
(polyA)), `expect-cells,200`, `create-bam,false`, `skip-cell-annotation,true` and Cell
Ranger's other defaults (introns included). Cell Ranger calls exactly the 200 cells of each
sample in `expected/truth/barcodes.tsv` and no background barcode (median 385 and 389 UMIs
per cell), and counts `uvGFP` in exactly the spiked cells, each with its spiked number of
molecules (459 and 351). Barcodes keep Cell Ranger's `-1` suffix. A rerun gives the same
matrices and metrics but not the same bytes: the matrix files record a hash of the run's
configuration, which holds the run's absolute paths.

## Scripts

Run from this folder. Every random choice is seeded with 42; every container runs offline.

```bash
# The derivation from the public archive (about 45 minutes, 16 threads; Docker with the
# images named in the script). Writes reference/, fastq/, input/ and expected/.
bash scripts/derive_fixture.sh pbmc_1k_v3_fastqs.tar \
  GRCh38.primary_assembly.genome.fa.gz gencode.v50.primary_assembly.annotation.gtf.gz WORKDIR

# expected/ from the committed files alone (seconds; Docker, STAR image).
bash scripts/rebuild_expected.sh WORKDIR [OUTDIR]

# The check (Python standard library only).
python3 -B scripts/check_fixture.py
```

| Script | What it does |
|---|---|
| `derive_fixture.sh` | the whole derivation: archive size and sha256, the vendor's chemistry definition and 3' v3 list (read in the Cell Ranger 11.0.0 image), mini genome, transgene and its homology checks, STAR indices, the full-archive STARsolo count, cells and reads, tables, whitelist check, `expected/` |
| `derive_reference.py` | mini genome, GTF and slice table from GRCh38 and GENCODE v50 (the gene list and the reasons are in the script) |
| `derive_transgene.py` | transgene candidates, the 20-mers to search, the pick |
| `derive_reads.py` | cell classes and choice, background candidates, the read plan (filters and thinning), the FASTQ writer with the transgene reads |
| `derive_tables.py` | whitelist, `input/` tables, `starsolo_cell_filter.txt`, the fixed columns of the truth tables |
| `rebuild_expected.sh` | STAR index and STARsolo per sample, from the committed files; calls `make_truth.py` |
| `make_truth.py` | `expected/truth/` from the STARsolo output and the fixed columns |
| `check_fixture.py` | inventory with sha256; FASTQ validity and pairing; no barcode in both samples; whitelist equal to the barcodes present; input paths; transgene counted only in spiked cells; no file above 10 MB and the folder at most 20 MB; no absolute path or host name in a data file; with `--sam`, no alignment across two slices |

Images, used as they are: STAR 2.7.11b with samtools 1.21,
`community.wave.seqera.io/library/htslib_samtools_star_gawk:ae438e9a604351a4`; Cell Ranger
11.0.0, `ghcr.io/magic-analytics/cellranger:11.0.0-1` (read only: the chemistry definition
and the 3' v3 barcode list; nothing of it is copied here). The gzip files are written with
no file name and modification time 0; rebuilt `expected/` files are byte-identical from
run to run.

## Inventory

Every file but this README, with its size in bytes and its sha256.

| File | Bytes | sha256 |
|---|---|---|
| `cellranger_outs/PRJ043_S01/filtered_feature_bc_matrix.h5` | 62,381 | `1ae58d13ed3685bc80c00473c42750ce224f04728ec8571cf6250da352c51123` |
| `cellranger_outs/PRJ043_S01/metrics_summary.csv` | 2,084 | `a726e57fcde99c258330e4dade2a118c0bed2f069fd88deadccbf015da79f988` |
| `cellranger_outs/PRJ043_S01/raw_feature_bc_matrix.h5` | 69,861 | `8b030e166902de3ed4761c8f537cdcda0d7dfa418cf47aab288e0408b8bfcfb6` |
| `cellranger_outs/PRJ043_S02/filtered_feature_bc_matrix.h5` | 62,372 | `d60007df842f65b79dd8369d6580adf52bbd83767def8d2749cf4598b594a42a` |
| `cellranger_outs/PRJ043_S02/metrics_summary.csv` | 2,083 | `dc77bff9fb98f85ae01cc930e1bb927681abd1b45ab15058f67ca9e5a096863c` |
| `cellranger_outs/PRJ043_S02/raw_feature_bc_matrix.h5` | 69,871 | `1f4228fb2561f99dacd1402435e2d932d5dc652aff675b4989be997d7b644f08` |
| `expected/PRJ043_S01/Solo.out/Barcodes.stats` | 792 | `32250dfabf3c73110d4dadc8132c7c3fed9c5941703ff3245bc49e16a15af356` |
| `expected/PRJ043_S01/Solo.out/Gene/Features.stats` | 726 | `d4d053d349d55f2e47a42a00950701fe151e259472bc03009209f2b103025239` |
| `expected/PRJ043_S01/Solo.out/Gene/Summary.csv` | 632 | `82a7b8037c16493e5df71dad11e58c19a588892525df2f0acad0bbe921b6f81c` |
| `expected/PRJ043_S01/Solo.out/Gene/UMIperCellSorted.txt` | 4,399 | `a020177a464a265fd706d5c1d9635d3e1e4db5a1c642e8b3f67e5c43bfdb06b0` |
| `expected/PRJ043_S01/Solo.out/Gene/filtered/barcodes.tsv` | 3,400 | `55006716d8b83d8bc19a0b1b1548412cb2ffdb3da9c96e032150a379f5bc98a0` |
| `expected/PRJ043_S01/Solo.out/Gene/filtered/features.tsv` | 4,785 | `1e2b2a5ee08503fe44b4de8c10997eb5dcd80af570be3188e5c8b9b92188e81a` |
| `expected/PRJ043_S01/Solo.out/Gene/filtered/matrix.mtx` | 48,905 | `50bf316dcbb58af36d379e9188c983e2300bcf032fbd033891a08ac5e77d4368` |
| `expected/PRJ043_S01/Solo.out/Gene/raw/barcodes.tsv` | 68,000 | `e219829a19d9d298035b006c90fccfa2674961eec1ff915c8977652dedd8e780` |
| `expected/PRJ043_S01/Solo.out/Gene/raw/features.tsv` | 4,785 | `1e2b2a5ee08503fe44b4de8c10997eb5dcd80af570be3188e5c8b9b92188e81a` |
| `expected/PRJ043_S01/Solo.out/Gene/raw/matrix.mtx` | 75,221 | `3f6956e74b04cab79df30fd7b7439efd52edd109785f5bcbb70fd5d061e792fc` |
| `expected/PRJ043_S01/Solo.out/GeneFull_Ex50pAS/Features.stats` | 726 | `6127226a40afe4f03268898d1552f739099309d90a9934b74a39259814d26b72` |
| `expected/PRJ043_S01/Solo.out/GeneFull_Ex50pAS/Summary.csv` | 728 | `68c872dcf94768c268fd488d51c279994580fd00c547d1bfd7c344c2dff96ab1` |
| `expected/PRJ043_S01/Solo.out/GeneFull_Ex50pAS/UMIperCellSorted.txt` | 4,401 | `28c7ebc27d9ea8c59016bfc43cf373d3c62f14cf25b1a07d83472494500e67bb` |
| `expected/PRJ043_S01/Solo.out/GeneFull_Ex50pAS/filtered/barcodes.tsv` | 3,400 | `55006716d8b83d8bc19a0b1b1548412cb2ffdb3da9c96e032150a379f5bc98a0` |
| `expected/PRJ043_S01/Solo.out/GeneFull_Ex50pAS/filtered/features.tsv` | 4,785 | `1e2b2a5ee08503fe44b4de8c10997eb5dcd80af570be3188e5c8b9b92188e81a` |
| `expected/PRJ043_S01/Solo.out/GeneFull_Ex50pAS/filtered/matrix.mtx` | 60,574 | `fc08fd07137731bec75f800660d6c8ccf7a4ca5f5ce117113ead88f9f082a710` |
| `expected/PRJ043_S01/Solo.out/GeneFull_Ex50pAS/raw/barcodes.tsv` | 68,000 | `e219829a19d9d298035b006c90fccfa2674961eec1ff915c8977652dedd8e780` |
| `expected/PRJ043_S01/Solo.out/GeneFull_Ex50pAS/raw/features.tsv` | 4,785 | `1e2b2a5ee08503fe44b4de8c10997eb5dcd80af570be3188e5c8b9b92188e81a` |
| `expected/PRJ043_S01/Solo.out/GeneFull_Ex50pAS/raw/matrix.mtx` | 88,973 | `b5cba73f211bccfc9a4d992c9b4cdfc788bd09d39c7d7d6d45c81fb5a61c1e4e` |
| `expected/PRJ043_S01/Solo.out/Velocyto/Features.stats` | 726 | `fcfc6f275e16f75c772b885f1d07207c21f84e8cd9cb3b355f789a21afa87c73` |
| `expected/PRJ043_S01/Solo.out/Velocyto/Summary.csv` | 335 | `6061ae70341771a7ad5767794de10edceeada6586e1eaecf91654cc6cc45ecb5` |
| `expected/PRJ043_S01/Solo.out/Velocyto/filtered/ambiguous.mtx` | 56,922 | `008ab7d0d5d389b767f785045216104ef30792cf6a05f47998f65df4b404c173` |
| `expected/PRJ043_S01/Solo.out/Velocyto/filtered/barcodes.tsv` | 3,400 | `55006716d8b83d8bc19a0b1b1548412cb2ffdb3da9c96e032150a379f5bc98a0` |
| `expected/PRJ043_S01/Solo.out/Velocyto/filtered/features.tsv` | 4,785 | `1e2b2a5ee08503fe44b4de8c10997eb5dcd80af570be3188e5c8b9b92188e81a` |
| `expected/PRJ043_S01/Solo.out/Velocyto/filtered/spliced.mtx` | 58,190 | `ca4cd11898353ba063d6bb396e9fb8c75d324f71ddba2d1f2608e858991309a5` |
| `expected/PRJ043_S01/Solo.out/Velocyto/filtered/unspliced.mtx` | 56,659 | `fe04e6f5d422ca0c3081dc0f85f404bf17b17d8ef86be5db67d47b344cc7ad8c` |
| `expected/PRJ043_S01/Solo.out/Velocyto/raw/ambiguous.mtx` | 84,793 | `b6c5c0ce39cf4bb035f04c61d32b4bdb4417005a251645f6115701197a160cc3` |
| `expected/PRJ043_S01/Solo.out/Velocyto/raw/barcodes.tsv` | 68,000 | `e219829a19d9d298035b006c90fccfa2674961eec1ff915c8977652dedd8e780` |
| `expected/PRJ043_S01/Solo.out/Velocyto/raw/features.tsv` | 4,785 | `1e2b2a5ee08503fe44b4de8c10997eb5dcd80af570be3188e5c8b9b92188e81a` |
| `expected/PRJ043_S01/Solo.out/Velocyto/raw/spliced.mtx` | 86,061 | `2b95f430d0819a1fcc5e6d8cdbc896476ae34406c2553f52e7dcf03ef9efefb3` |
| `expected/PRJ043_S01/Solo.out/Velocyto/raw/unspliced.mtx` | 84,530 | `4a74f43556db2cf63e5f6ad7b2a35ac521dc43ad74b36d85d6b93034ba23fd76` |
| `expected/PRJ043_S02/Solo.out/Barcodes.stats` | 792 | `f9fcaf1a6ba3482c4ce542a474191d1e989bcf2e33d6529067cbad590773ba2b` |
| `expected/PRJ043_S02/Solo.out/Gene/Features.stats` | 726 | `b1d09af4f157b5a12a5546f9c7d0678d66ad8360374a8bbfb3b9772e32d399ae` |
| `expected/PRJ043_S02/Solo.out/Gene/Summary.csv` | 634 | `f535b146572ff27da70ff1fcf84b79810fa6dd8073cb1027a4775d19b633c2bd` |
| `expected/PRJ043_S02/Solo.out/Gene/UMIperCellSorted.txt` | 4,400 | `06b48781d1da37b25ecff83e02457bc476a2a19dfbf46530b842f17214417a3f` |
| `expected/PRJ043_S02/Solo.out/Gene/filtered/barcodes.tsv` | 3,400 | `599afcf0ccf418de810805abdcee3b2b8b7f5fa1f68d0331941777a229b8db14` |
| `expected/PRJ043_S02/Solo.out/Gene/filtered/features.tsv` | 4,785 | `1e2b2a5ee08503fe44b4de8c10997eb5dcd80af570be3188e5c8b9b92188e81a` |
| `expected/PRJ043_S02/Solo.out/Gene/filtered/matrix.mtx` | 48,937 | `6d9031f561aed45d27369025d98c8c864c741a17079606b1b5de6c14dd3cff70` |
| `expected/PRJ043_S02/Solo.out/Gene/raw/barcodes.tsv` | 68,000 | `e219829a19d9d298035b006c90fccfa2674961eec1ff915c8977652dedd8e780` |
| `expected/PRJ043_S02/Solo.out/Gene/raw/features.tsv` | 4,785 | `1e2b2a5ee08503fe44b4de8c10997eb5dcd80af570be3188e5c8b9b92188e81a` |
| `expected/PRJ043_S02/Solo.out/Gene/raw/matrix.mtx` | 75,079 | `355f1cac3a87dc0a04f6881b2881a591b36ae983a12b468bb0fcd0cf465c6a70` |
| `expected/PRJ043_S02/Solo.out/GeneFull_Ex50pAS/Features.stats` | 726 | `bf3eec26451ecdce033a17defaa9facdfeeca186c7813be047b736c88f3a3d38` |
| `expected/PRJ043_S02/Solo.out/GeneFull_Ex50pAS/Summary.csv` | 730 | `6f6dfba3e01d0271fecbcafcd168b76e3e57513256436339755bb06a6621d803` |
| `expected/PRJ043_S02/Solo.out/GeneFull_Ex50pAS/UMIperCellSorted.txt` | 4,403 | `32073018d23a9fd52742a149313ba34bdb960e6772328f506da2f9a5402c2e13` |
| `expected/PRJ043_S02/Solo.out/GeneFull_Ex50pAS/filtered/barcodes.tsv` | 3,400 | `599afcf0ccf418de810805abdcee3b2b8b7f5fa1f68d0331941777a229b8db14` |
| `expected/PRJ043_S02/Solo.out/GeneFull_Ex50pAS/filtered/features.tsv` | 4,785 | `1e2b2a5ee08503fe44b4de8c10997eb5dcd80af570be3188e5c8b9b92188e81a` |
| `expected/PRJ043_S02/Solo.out/GeneFull_Ex50pAS/filtered/matrix.mtx` | 60,493 | `4ba769b4f2322a4777d6b9ceb725fe01cd16ed0d6583f6a452cd8d8c999cb762` |
| `expected/PRJ043_S02/Solo.out/GeneFull_Ex50pAS/raw/barcodes.tsv` | 68,000 | `e219829a19d9d298035b006c90fccfa2674961eec1ff915c8977652dedd8e780` |
| `expected/PRJ043_S02/Solo.out/GeneFull_Ex50pAS/raw/features.tsv` | 4,785 | `1e2b2a5ee08503fe44b4de8c10997eb5dcd80af570be3188e5c8b9b92188e81a` |
| `expected/PRJ043_S02/Solo.out/GeneFull_Ex50pAS/raw/matrix.mtx` | 88,617 | `1101d0058039a93f677b1914fe2aac65099a751e6a3c019585f1c30cb4241a63` |
| `expected/PRJ043_S02/Solo.out/Velocyto/Features.stats` | 726 | `dfd1c3cd6fb96023bdf86e23e4cf25c0f617e51e39ec982500493c9cc03b0189` |
| `expected/PRJ043_S02/Solo.out/Velocyto/Summary.csv` | 337 | `4f9d6e54166885f3418a4884b451b9591a97197897c8dee700470e2b6f8f7f00` |
| `expected/PRJ043_S02/Solo.out/Velocyto/filtered/ambiguous.mtx` | 56,635 | `37fcbf3c891556e922ca935a38517371cbc49a85a8b27fe1c0f27882dade3dff` |
| `expected/PRJ043_S02/Solo.out/Velocyto/filtered/barcodes.tsv` | 3,400 | `599afcf0ccf418de810805abdcee3b2b8b7f5fa1f68d0331941777a229b8db14` |
| `expected/PRJ043_S02/Solo.out/Velocyto/filtered/features.tsv` | 4,785 | `1e2b2a5ee08503fe44b4de8c10997eb5dcd80af570be3188e5c8b9b92188e81a` |
| `expected/PRJ043_S02/Solo.out/Velocyto/filtered/spliced.mtx` | 57,880 | `299c8e75d3f0835df574f951f9e33ed30abe8a0524e931d4f7346ee67ec2e4ab` |
| `expected/PRJ043_S02/Solo.out/Velocyto/filtered/unspliced.mtx` | 56,377 | `27b340eb94d63ddc38c731ecb23c41316b06414c84feb45782626601baa4cf88` |
| `expected/PRJ043_S02/Solo.out/Velocyto/raw/ambiguous.mtx` | 84,320 | `a0fa9c1dd522613dd3257c9c0fd5649d58be8a2da0d15cd09350ac2cb6bb51ea` |
| `expected/PRJ043_S02/Solo.out/Velocyto/raw/barcodes.tsv` | 68,000 | `e219829a19d9d298035b006c90fccfa2674961eec1ff915c8977652dedd8e780` |
| `expected/PRJ043_S02/Solo.out/Velocyto/raw/features.tsv` | 4,785 | `1e2b2a5ee08503fe44b4de8c10997eb5dcd80af570be3188e5c8b9b92188e81a` |
| `expected/PRJ043_S02/Solo.out/Velocyto/raw/spliced.mtx` | 85,565 | `b18f4debce61eef6633c536e56c8fe9e7011872d1d0c9bc59c0b6cda5e616a53` |
| `expected/PRJ043_S02/Solo.out/Velocyto/raw/unspliced.mtx` | 84,062 | `06c118bf54d97a2bcdf5c0e5eb5f81f18bdeca4a4c83444d121f1dc378e1637e` |
| `expected/truth/barcodes.tsv` | 224,214 | `7d1202b55f15b878dba743329b66b2624c15730cddd8a189842b339959f1f3c1` |
| `expected/truth/transgene.tsv` | 4,263 | `374dcb7932254fc2a3e6dd2edd141f6e11dcea3800147e16b14de06aee54de30` |
| `fastq/PRJ043_S01_S1_L001_R1_001.fastq.gz` | 1,245,717 | `9cc95b4b688b4f33c55215599f9a15cfa8f61bc3355581b4dfb89358ef6c5027` |
| `fastq/PRJ043_S01_S1_L001_R2_001.fastq.gz` | 2,266,149 | `5dcac929e0083df953d1243386d7c58e576f49355a0e587ed824f152ac3561a3` |
| `fastq/PRJ043_S01_S1_L002_R1_001.fastq.gz` | 1,237,157 | `71f6d3ad64e011a72bf3ff06454572b1e8dd7cb6874950380f74c937dbdf5284` |
| `fastq/PRJ043_S01_S1_L002_R2_001.fastq.gz` | 2,259,432 | `c97326d0d7437f2c83e15774c85ad49ed480fd291e37624683e50ff2a2d49bc2` |
| `fastq/PRJ043_S02_S2_L001_R1_001.fastq.gz` | 1,273,432 | `8fc66200c95c151af325f714714652249dbf9ee8b409909a0c5d8dbf98391bc2` |
| `fastq/PRJ043_S02_S2_L001_R2_001.fastq.gz` | 2,325,111 | `8189d4439f0b77cfd8fd50872c7d481b34a045cba273f10d3f1de86fdd2c1f76` |
| `fastq/PRJ043_S02_S2_L002_R1_001.fastq.gz` | 1,254,300 | `7d22c1878a133749986f46d5c30587cc5d08270130c25cda7801a7f00e4f6072` |
| `fastq/PRJ043_S02_S2_L002_R2_001.fastq.gz` | 2,292,694 | `824250f0eea015ea1b2ee3c2335d3ed45b90b768784cff7f06317582a24ab8c0` |
| `input/cellranger_auto.csv` | 450 | `34b53857fb28d38ce1cffa9c8f805cfa57ce729ad2073fc5cea03a8719ac0401` |
| `input/metadata.csv` | 67 | `fca8be3b2ef4aa594f9fd9b5d01ad1bfda2547d7e55736ccefe55a230dbda938` |
| `input/starsolo_10x_3p_v3.csv` | 470 | `e5d7e214fbd89dbd5b1484ecb72a3e8fdb1191649157f10b8d8885ffbdc03417` |
| `reference/genes.gtf.gz` | 125,589 | `2ba966feca425f314d853aefb6571b558450cf4b1bb30dde27346488c7286a2a` |
| `reference/genome.fa.gz` | 186,633 | `a6fe67a6ed0a961fff367e303aabf0dcab17db9817e43111a381817d9d64d39e` |
| `reference/slices.tsv` | 1,909 | `eac04ffac0e5e9addfdc50bbca9384935577b9078b58b37ba32de685ba03efeb` |
| `reference/starsolo_cell_filter.txt` | 59 | `dea90c9a12b7aa39dd1d90d48db4f3f153c9082e35ebaed69d8d8e27332665e8` |
| `reference/uvGFP.fa` | 739 | `02a732854704d1d1083b0ed6cc3391e0e0ae1a49bb878090bbf2fbcedef4b7e0` |
| `reference/uvGFP.gtf` | 488 | `2b400af513877b2ac74d09ff50933cc92c6934f66c59b8242941cb91659fe252` |
| `reference/whitelist.txt` | 68,000 | `e219829a19d9d298035b006c90fccfa2674961eec1ff915c8977652dedd8e780` |
| `scripts/check_fixture.py` | 11,307 | `fa148c72483d76314b537e1a4c1a3a2e5ff08b2db6c487e90d871c4f0568862a` |
| `scripts/derive_fixture.sh` | 9,923 | `7c0ed9cf5a82f7087457e3bef5bc741c2e3899f2322449f7ed1ddf117269b875` |
| `scripts/derive_reads.py` | 19,202 | `fac297305422424a057ecaae07d3c2c469b67b06d19a19cd9f04730ae694ff95` |
| `scripts/derive_reference.py` | 10,633 | `66d7e605fea3fdf36e42b13539799dca67ec6d5e23efdf5525b80905d1788021` |
| `scripts/derive_tables.py` | 3,277 | `0617cfe7029edd7e838ad1f00a249fc2d814cc5b55b784a2097b2fac25b27d7a` |
| `scripts/derive_transgene.py` | 3,819 | `cf4f73a60236b4615bff4e0f2391275d99bfed145d0c4a2127bb52b38643ab23` |
| `scripts/make_truth.py` | 3,758 | `3e5edeb2bcae1a4c87dc9353d7c9e7de7721fd0eadc4c74b480e8aa3eea409b7` |
| `scripts/rebuild_expected.sh` | 3,515 | `598e1b9c8c9f8315c1e851bfbb033b64fa9aa0a71a8e9dcbe747041fd0e7338a` |
