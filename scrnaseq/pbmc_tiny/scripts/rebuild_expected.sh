#!/usr/bin/env bash
# Rebuild expected/ of the pbmc_tiny fixture from the committed files alone.
#
# Usage: bash scripts/rebuild_expected.sh WORKDIR [OUTDIR]
#
# WORKDIR  an existing, writable folder for the STAR index and the runs (not cleaned)
# OUTDIR   where expected/ is written (default: the fixture's own expected/)
#
# Needs Docker and the local image named in IMAGE; runs offline (--network none). STAR
# indexes the mini genome with the transgene appended (genes.gtf.gz plus uvGFP.gtf, no
# biotype filter), then STARsolo counts each sample with the miniature whitelist and the
# scaled EmptyDrops_CR numbers of reference/starsolo_cell_filter.txt. Set KEEP_BAM=1 to
# also keep an unsorted BAM per sample in WORKDIR (for the slice check of check_fixture.py).
set -euo pipefail

IMAGE=community.wave.seqera.io/library/htslib_samtools_star_gawk:ae438e9a604351a4
THREADS=4
SEED=42
SAMPLES=(PRJ043_S01 PRJ043_S02)

HERE=$(cd "$(dirname "$0")" && pwd)
FIX=$(dirname "$HERE")
WORK=$(cd "${1:?usage: rebuild_expected.sh WORKDIR [OUTDIR]}" && pwd)
OUT=${2:-$FIX/expected}
mkdir -p "$OUT"
OUT=$(cd "$OUT" && pwd)

run() {
  docker run --rm --network none -u "$(id -u):$(id -g)" \
    -v "$FIX":/fixture:ro -v "$WORK":/work -w /work "$IMAGE" "$@"
}

# Reference: the mini genome with the transgene appended.
rm -rf "$WORK/ref" "$WORK/index"
mkdir -p "$WORK/ref"
gzip -dc "$FIX/reference/genome.fa.gz" > "$WORK/ref/genome.fa"
cp "$FIX/reference/uvGFP.fa" "$WORK/ref/uvGFP.fa"
{ gzip -dc "$FIX/reference/genes.gtf.gz"; cat "$FIX/reference/uvGFP.gtf"; } > "$WORK/ref/genes.gtf"
read -r LEN NBASES < <(python3 -c "import math, sys
n = sum(len(l) - 1 for f in sys.argv[1:] for l in open(f) if not l.startswith('>'))
print(n, min(14, math.floor(math.log2(n) / 2 - 1)))" "$WORK/ref/genome.fa" "$WORK/ref/uvGFP.fa")
echo "genome length with transgene: $LEN; --genomeSAindexNbases $NBASES"
run STAR --runMode genomeGenerate --runThreadN "$THREADS" --genomeDir /work/index \
  --genomeFastaFiles /work/ref/genome.fa /work/ref/uvGFP.fa \
  --sjdbGTFfile /work/ref/genes.gtf --genomeSAindexNbases "$NBASES" \
  --outFileNamePrefix /work/index_ > /dev/null

read -r -a CELL_FILTER < "$FIX/reference/starsolo_cell_filter.txt"
if [[ "${KEEP_BAM:-0}" == 1 ]]; then
  SAM=(--outSAMtype BAM Unsorted --outSAMattributes NH HI nM CR UR)
else
  SAM=(--outSAMtype None)
fi

for i in "${!SAMPLES[@]}"; do
  s=${SAMPLES[$i]}
  n=$((i + 1))
  r2=$(printf '/fixture/fastq/%s_S%d_L00%d_R2_001.fastq.gz,' "$s" "$n" 1 "$s" "$n" 2)
  r1=$(printf '/fixture/fastq/%s_S%d_L00%d_R1_001.fastq.gz,' "$s" "$n" 1 "$s" "$n" 2)
  rm -rf "$WORK/run_$s"
  mkdir -p "$WORK/run_$s"
  run STAR --runMode alignReads --runThreadN "$THREADS" --genomeDir /work/index \
    --readFilesIn "${r2%,}" "${r1%,}" --readFilesCommand zcat \
    --soloType CB_UMI_Simple --soloCBstart 1 --soloCBlen 16 --soloUMIstart 17 --soloUMIlen 12 \
    --soloStrand Forward --soloCBwhitelist /fixture/reference/whitelist.txt \
    --soloFeatures Gene GeneFull_Ex50pAS Velocyto \
    --soloUMIdedup 1MM_CR --soloCBmatchWLtype 1MM_multi_Nbase_pseudocounts \
    --soloUMIfiltering MultiGeneUMI_CR --clipAdapterType CellRanger4 --outFilterScoreMin 30 \
    --soloCellFilter "${CELL_FILTER[@]}" \
    "${SAM[@]}" --runRNGseed "$SEED" --outFileNamePrefix "/work/run_$s/" > /dev/null
  rm -rf "$OUT/$s"
  mkdir -p "$OUT/$s"
  cp -r "$WORK/run_$s/Solo.out" "$OUT/$s/"
done
chmod -R u+rwX,go+rX,go-w "$OUT"

python3 -B "$HERE/make_truth.py" --expected "$OUT"
echo "expected/ written to $OUT"
