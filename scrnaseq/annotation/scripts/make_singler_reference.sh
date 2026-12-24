#!/usr/bin/env bash
# Write synthetic_singler_reference.rds in an R image that has SummarizedExperiment, offline
# and as the calling user. The image must already be local; nothing is pulled.
#
# Usage: bash make_singler_reference.sh [OUTPUT_DIR]
#   OUTPUT_DIR defaults to the fixture folder (the parent of this script's folder).
# Environment: R_IMG overrides the image reference.
set -euo pipefail

here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
out="${1:-$here/..}"
mkdir -p "$out"
out="$(cd "$out" && pwd)"
R_IMG="${R_IMG:-ghcr.io/magic-analytics/magic-r-de:1.0.2}"

docker run --rm --pull never --network none -u "$(id -u):$(id -g)" \
    --tmpfs /scratch -e HOME=/scratch -e LANG=C.UTF-8 -e LC_ALL=C.UTF-8 \
    -v "$here:/gen:ro" -v "$out:/out" --entrypoint Rscript \
    "$R_IMG" --vanilla /gen/make_singler_reference.R /out/synthetic_singler_reference.rds
