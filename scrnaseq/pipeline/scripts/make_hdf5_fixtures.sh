#!/usr/bin/env bash
# Write the HDF5 targets (.h5, .h5ad) of scrnaseq/pipeline/matrices/ in the Python tier image,
# offline and as the calling user.
#
# Usage: bash make_hdf5_fixtures.sh [OUTPUT_ROOT]
#   OUTPUT_ROOT defaults to the fixture folder (the parent of this script's folder).
# Environment: PY_IMG overrides the image reference.
set -euo pipefail

here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
out="${1:-$here/..}"
mkdir -p "$out"
out="$(cd "$out" && pwd)"
PY_IMG="${PY_IMG:-ghcr.io/magic-analytics/magic-py-gpu-base:1.0.0}"

# anndata imports CuPy, which needs a writable cache folder: HOME is a tmpfs in the container.
docker run --rm --network none -u "$(id -u):$(id -g)" --tmpfs /scratch -e HOME=/scratch \
    -v "$here:/gen:ro" -v "$out:/out" --entrypoint /bin/bash \
    "$PY_IMG" -c 'python -B /gen/make_hdf5_fixtures.py /out'
