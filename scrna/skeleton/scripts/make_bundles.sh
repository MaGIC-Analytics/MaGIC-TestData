#!/usr/bin/env bash
# Regenerate the two synthetic bundles under ../bundles/ in the tier images, offline and as the
# calling user:
#   PRJ042.mock_py_gpu     make_py_bundle.py in magic-py-gpu-base (anndata writes the .h5ad)
#   PRJ042.mock_r_anndata  make_r_bundle.R in magic-r-sc-base (anndataR reads that .h5ad)
#
# Usage: bash make_bundles.sh
# Environment: PY_IMG, R_IMG override the image references.
set -euo pipefail

here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
bundles="$(cd "$here/../bundles" && pwd)"
PY_IMG="${PY_IMG:-ghcr.io/magic-analytics/magic-py-gpu-base:1.0.0}"
R_IMG="${R_IMG:-ghcr.io/magic-analytics/magic-r-sc-base:1.0.0}"

rm -rf "$bundles/PRJ042.mock_py_gpu" "$bundles/PRJ042.mock_r_anndata"

# anndata imports CuPy, which needs a writable cache folder: HOME is a tmpfs in the container.
docker run --rm --network none -u "$(id -u):$(id -g)" --tmpfs /scratch -e HOME=/scratch \
    -v "$here:/gen:ro" -v "$bundles:/out" --entrypoint /bin/bash \
    "$PY_IMG" -c 'python -I /gen/make_py_bundle.py /out'

docker run --rm --network none -u "$(id -u):$(id -g)" --tmpfs /scratch -e HOME=/scratch \
    -v "$here:/gen:ro" -v "$bundles:/out" --entrypoint /bin/bash \
    "$R_IMG" -c 'Rscript /gen/make_r_bundle.R /out'

find "$bundles" -type f | LC_ALL=C sort | while read -r f; do
    printf '%s  %s\n' "$(md5sum "$f" | cut -d' ' -f1)" "${f#"$bundles"/}"
done
