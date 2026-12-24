#!/usr/bin/env bash
# Write synthetic_celltypist_model.pkl in the single-cell Python image (celltypist), offline
# and as the calling user. The image must already be local; nothing is pulled or built.
#
# Usage: bash make_celltypist_model.sh [OUTPUT_DIR]
#   OUTPUT_DIR defaults to the fixture folder (the parent of this script's folder).
# Environment: PY_IMG overrides the image reference.
set -euo pipefail

here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
out="${1:-$here/..}"
PY_IMG="${PY_IMG:-ghcr.io/magic-analytics/magic-py-sc-core:1.0.0}"

if ! docker image inspect "$PY_IMG" > /dev/null 2>&1; then
    echo "image $PY_IMG is not local; the model is not generated" >&2
    exit 3
fi
mkdir -p "$out"
out="$(cd "$out" && pwd)"

# Thread variables 1 and a fixed hash seed keep the training reproducible. The image needs
# writable cache folders for numba, celltypist, matplotlib and cupy, or scanpy and celltypist
# fail to import; they live on a throw-away tmpfs. No GPU is given to the container.
docker run --rm --pull never --network none -u "$(id -u):$(id -g)" \
    --tmpfs /scratch -e HOME=/scratch -e PYTHONHASHSEED=0 \
    -e NUMBA_CACHE_DIR=/scratch/numba -e CELLTYPIST_FOLDER=/scratch/celltypist \
    -e MPLCONFIGDIR=/scratch/matplotlib -e CUPY_CACHE_DIR=/scratch/cupy \
    -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 \
    -v "$here:/gen:ro" -v "$out:/out" --entrypoint /bin/bash \
    "$PY_IMG" -c 'python -B /gen/make_celltypist_model.py /out/synthetic_celltypist_model.pkl'
