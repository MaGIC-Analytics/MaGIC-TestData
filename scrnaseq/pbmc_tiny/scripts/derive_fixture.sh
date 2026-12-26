#!/usr/bin/env bash
# Derive the pbmc_tiny fixture from the public 10x Genomics archive.
#
# Usage: bash scripts/derive_fixture.sh ARCHIVE GENOME GTF WORKDIR
#
# ARCHIVE  pbmc_1k_v3_fastqs.tar ("1k PBMCs from a Healthy Donor (v3 chemistry)", 10x
#          Genomics, CC BY 4.0), 5,549,312,000 bytes
# GENOME   GRCh38.primary_assembly.genome.fa.gz (GENCODE release 50)
# GTF      gencode.v50.primary_assembly.annotation.gtf.gz
# WORKDIR  an existing, writable folder with about 15 GB free (not cleaned)
#
# Writes reference/, fastq/, input/ and expected/ of the fixture. Every container runs
# offline (--network none). Images, all used as they are:
#   STAR 2.7.11b and samtools 1.21: community.wave.seqera.io/library/htslib_samtools_star_gawk:ae438e9a604351a4
#   Cell Ranger 11.0.0 (read only: the 3' v3 chemistry definition and barcode list):
#     ghcr.io/magic-analytics/cellranger:11.0.0-1
# Python steps use the standard library only. Every random choice is seeded with 42.
# Nothing of the Cell Ranger image is written into the fixture: its barcode list is
# unpacked into WORKDIR for the full-dataset count and the whitelist check only.
set -euo pipefail

STAR_IMAGE=community.wave.seqera.io/library/htslib_samtools_star_gawk:ae438e9a604351a4
CR_IMAGE=ghcr.io/magic-analytics/cellranger:11.0.0-1
CR_LIST=/opt/cellranger-11.0.0/lib/python/cellranger/barcodes/3M-february-2018_TRU.txt.gz
CR_CHEM=/opt/cellranger-11.0.0/lib/python/cellranger/chemistry_defs.json
ARCHIVE_BYTES=5549312000
THREADS=16
SEED=42

HERE=$(cd "$(dirname "$0")" && pwd)
FIX=$(dirname "$HERE")
ARCHIVE=$(realpath "${1:?usage: derive_fixture.sh ARCHIVE GENOME GTF WORKDIR}")
GENOME=$(realpath "$2")
GTF=$(realpath "$3")
WORK=$(cd "$4" && pwd)
UG="$(id -u):$(id -g)"

star() {
  docker run --rm --network none -u "$UG" -v "$WORK":/work -v "$FIX":/fixture -w /work "$@"
}

echo "== archive"
[[ $(stat -c %s "$ARCHIVE") == "$ARCHIVE_BYTES" ]] || { echo "archive size differs from $ARCHIVE_BYTES" >&2; exit 1; }
sha256sum "$ARCHIVE" | cut -d' ' -f1 > "$WORK/archive.sha256"
mkdir -p "$WORK/archive"
tar -xf "$ARCHIVE" -C "$WORK/archive" --wildcards '*_R1_001.fastq.gz' '*_R2_001.fastq.gz'
FASTQ=$WORK/archive/pbmc_1k_v3_fastqs

echo "== vendor chemistry and barcode list (read only)"
docker run --rm --network none --entrypoint "" "$CR_IMAGE" \
  awk '/"SC3Pv3-polyA": \{/,/^    \},/' "$CR_CHEM" | tee "$WORK/chemistry_sc3pv3.txt"
mkdir -p "$WORK/wl"
docker run --rm --network none --entrypoint "" "$CR_IMAGE" zcat "$CR_LIST" > "$WORK/wl/3pv3_list.txt"

echo "== mini genome"
mkdir -p "$FIX/reference" "$WORK/ref"
python3 -I -B "$HERE/derive_reference.py" --fasta "$GENOME" --gtf "$GTF" --outdir "$FIX/reference" \
  > "$WORK/genes_listing.tsv"

echo "== transgene: candidates, 20-mer scan of GRCh38, pick, verify"
scan() {  # scan KMERFILE OUT: 20-mers of KMERFILE found in the genome, with counts
  docker run --rm --network none -u "$UG" -v "$GENOME":/in/genome.fa.gz:ro -v "$WORK":/work -w /work \
    "$STAR_IMAGE" sh -c "zcat /in/genome.fa.gz \
      | awk '/^>/{p=\"\"; next} {s=toupper(\$0); print p s; p=substr(s, length(s)-18)}' \
      | grep -o -F -f $1 | sort | uniq -c" > "$WORK/$2" || true
}
mkdir -p "$WORK/tg"
python3 -I -B "$HERE/derive_transgene.py" candidates --out "$WORK/tg"
scan tg/kmers.txt tg/hits.txt
python3 -I -B "$HERE/derive_transgene.py" pick --out "$WORK/tg" --hits "$WORK/tg/hits.txt" | tee "$WORK/tg/pick.txt"
cp "$WORK/tg/uvGFP.fa" "$WORK/tg/uvGFP.gtf" "$FIX/reference/"
python3 -I -B "$HERE/derive_transgene.py" kmers --fasta "$FIX/reference/uvGFP.fa" > "$WORK/tg/verify.txt"
# Positive control: three 20-mers of the mini genome must be found.
python3 -I -B -c "import gzip, sys
lines = [l.strip().upper() for l in gzip.open(sys.argv[1], 'rt') if not l.startswith('>') and 'N' not in l.upper()]
print('\n'.join(l[:20] for l in lines[:3]))" "$FIX/reference/genome.fa.gz" > "$WORK/tg/control.txt"
cat "$WORK/tg/verify.txt" "$WORK/tg/control.txt" > "$WORK/tg/verify_and_control.txt"
scan tg/verify_and_control.txt tg/verify_hits.txt
python3 -I -B - "$WORK/tg" <<'EOF'
import sys, os
d = sys.argv[1]
tg = set(open(os.path.join(d, "verify.txt")).read().split())
ctl = set(open(os.path.join(d, "control.txt")).read().split())
hits = {l.split()[1]: int(l.split()[0]) for l in open(os.path.join(d, "verify_hits.txt")) if l.strip()}
print(f"transgene 20-mers: {len(tg)}, found in GRCh38: {sum(1 for k in tg if k in hits)}")
print(f"control 20-mers: {len(ctl)}, found: {sum(1 for k in ctl if k in hits)}")
if any(k in hits for k in tg) or not all(k in hits for k in ctl):
    sys.exit("transgene homology check failed")
EOF

echo "== STAR indices: the mini genome alone, and with the transgene appended"
gzip -dc "$FIX/reference/genome.fa.gz" > "$WORK/ref/genome.fa"
gzip -dc "$FIX/reference/genes.gtf.gz" > "$WORK/ref/genes.gtf"
cp "$FIX/reference/uvGFP.fa" "$WORK/ref/uvGFP.fa"
cat "$WORK/ref/genes.gtf" "$FIX/reference/uvGFP.gtf" > "$WORK/ref/genes_uvGFP.gtf"
nbases() {
  python3 -c "import math, sys
n = sum(len(l) - 1 for f in sys.argv[1:] for l in open(f) if not l.startswith('>'))
print(n, min(14, math.floor(math.log2(n) / 2 - 1)))" "$@"
}
read -r LEN NB < <(nbases "$WORK/ref/genome.fa")
read -r LEN_TG NB_TG < <(nbases "$WORK/ref/genome.fa" "$WORK/ref/uvGFP.fa")
echo "mini genome $LEN bases (--genomeSAindexNbases $NB); with the transgene $LEN_TG ($NB_TG)" | tee "$WORK/genome_length.txt"
rm -rf "$WORK/index_mini" "$WORK/index"
star "$STAR_IMAGE" STAR --runMode genomeGenerate --runThreadN 8 --genomeDir /work/index_mini \
  --genomeFastaFiles /work/ref/genome.fa --sjdbGTFfile /work/ref/genes.gtf \
  --genomeSAindexNbases "$NB" --outFileNamePrefix /work/index_mini_ > /dev/null
# The full-dataset count uses the same index as scripts/rebuild_expected.sh, so that the
# alignments that decide which reads are kept are the ones the expected outputs see.
star "$STAR_IMAGE" STAR --runMode genomeGenerate --runThreadN 8 --genomeDir /work/index \
  --genomeFastaFiles /work/ref/genome.fa /work/ref/uvGFP.fa --sjdbGTFfile /work/ref/genes_uvGFP.gtf \
  --genomeSAindexNbases "$NB_TG" --outFileNamePrefix /work/index_ > /dev/null

echo "== tiled transgene reads (91 bases, every 5 bases, both strands) must not align to the mini genome"
python3 -I -B - "$FIX/reference/uvGFP.fa" "$WORK/tg/tiles.fa" <<'EOF'
import sys
seq = "".join(l.strip() for l in open(sys.argv[1]) if not l.startswith(">"))
rc = seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]
with open(sys.argv[2], "w") as fh:
    for strand, s in (("plus", seq), ("minus", rc)):
        for i in range(0, len(s) - 91 + 1, 5):
            fh.write(f">{strand}_{i}\n{s[i:i + 91]}\n")
EOF
mkdir -p "$WORK/tiles"
star "$STAR_IMAGE" STAR --runMode alignReads --runThreadN 4 --genomeDir /work/index_mini \
  --readFilesIn /work/tg/tiles.fa --outSAMtype SAM --outFileNamePrefix /work/tiles/ > /dev/null
grep -E '^ +(Number of input reads|Uniquely mapped reads number|Number of reads mapped to multiple loci|Number of reads mapped to too many loci)' \
  "$WORK/tiles/Log.final.out" | tee "$WORK/tiles/summary.txt"
[[ $(grep -vc '^@' "$WORK/tiles/Aligned.out.sam" || true) == 0 ]] || { echo "transgene tiles align to the mini genome" >&2; exit 1; }

echo "== full-dataset count on the mini genome with the transgene"
F=/fastq/pbmc_1k_v3_S1
rm -rf "$WORK/full"
mkdir -p "$WORK/full"
star -v "$FASTQ":/fastq:ro "$STAR_IMAGE" STAR --runMode alignReads --runThreadN "$THREADS" --genomeDir /work/index \
  --readFilesIn ${F}_L001_R2_001.fastq.gz,${F}_L002_R2_001.fastq.gz ${F}_L001_R1_001.fastq.gz,${F}_L002_R1_001.fastq.gz \
  --readFilesCommand zcat \
  --soloType CB_UMI_Simple --soloCBstart 1 --soloCBlen 16 --soloUMIstart 17 --soloUMIlen 12 \
  --soloCBwhitelist /work/wl/3pv3_list.txt --soloStrand Forward --soloFeatures Gene GeneFull_Ex50pAS \
  --soloUMIdedup 1MM_CR --soloCBmatchWLtype 1MM_multi_Nbase_pseudocounts --soloUMIfiltering MultiGeneUMI_CR \
  --clipAdapterType CellRanger4 --outFilterScoreMin 30 \
  --soloCellFilter EmptyDrops_CR 1000 0.99 10 45000 90000 500 0.01 20000 0.01 10000 \
  --outSAMtype BAM SortedByCoordinate --outSAMattributes NH HI AS nM CR UR CB UB GX GN \
  --outSAMmode NoQS --limitBAMsortRAM 20000000000 --runRNGseed "$SEED" \
  --outFileNamePrefix /work/full/ > /dev/null
star "$STAR_IMAGE" samtools view -@4 /work/full/Aligned.sortedByCoord.out.bam > "$WORK/full/aln.sam"

echo "== cells, background, reads"
R="--work $WORK --sam $WORK/full/aln.sam --slices $FIX/reference/slices.tsv --gtf $FIX/reference/genes.gtf.gz"
python3 -I -B "$HERE/derive_reads.py" select $R --solo "$WORK/full/Solo.out" | tee "$WORK/select.txt"
python3 -I -B "$HERE/derive_reads.py" plan $R | tee "$WORK/plan.txt"
rm -rf "$FIX/fastq"
python3 -I -B "$HERE/derive_reads.py" write --work "$WORK" --fastq "$FASTQ" --prefix pbmc_1k_v3_S1 \
  --transgene "$FIX/reference/uvGFP.fa" --out "$FIX/fastq" | tee "$WORK/write.txt"

echo "== whitelist and tables"
python3 -I -B "$HERE/derive_tables.py" --work "$WORK" --fixture "$FIX"
n=$(wc -l < "$FIX/reference/whitelist.txt")
m=$(docker run --rm --network none --entrypoint "" -v "$FIX/reference":/ref:ro "$CR_IMAGE" \
  sh -c "zcat $CR_LIST | grep -c -x -F -f /ref/whitelist.txt")
echo "whitelist: $n barcodes, $m of them in the vendor's 3' v3 list" | tee "$WORK/whitelist_check.txt"
[[ "$n" == "$m" ]] || { echo "whitelist holds barcodes outside the vendor's list" >&2; exit 1; }

echo "== expected outputs"
mkdir -p "$WORK/rebuild"
KEEP_BAM=1 bash "$HERE/rebuild_expected.sh" "$WORK/rebuild"
for s in PRJ043_S01 PRJ043_S02; do
  docker run --rm --network none -u "$UG" -v "$WORK":/work -w /work "$STAR_IMAGE" \
    samtools view "/work/rebuild/run_$s/Aligned.out.bam" > "$WORK/rebuild/$s.sam"
done
python3 -B "$HERE/check_fixture.py" --sam "$WORK/rebuild/PRJ043_S01.sam" "$WORK/rebuild/PRJ043_S02.sam" || true
echo "done; update the inventory of README.md (check_fixture.py --inventory) and run the check again"
