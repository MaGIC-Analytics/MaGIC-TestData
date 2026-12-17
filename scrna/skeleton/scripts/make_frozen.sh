#!/usr/bin/env bash
# Regenerate the freeze entries under ../frozen/_freeze/ by rendering each stage notebook of
# ../frozen/ once in its own tier image, offline and as the calling user, in the published
# layout the stage module uses:
#
#   <scratch>/frozen_render/secondary/PRJ042.mock_py_gpu/      copies of ../bundles/
#   <scratch>/frozen_render/secondary/PRJ042.mock_r_anndata/
#   <scratch>/frozen_render/secondary/notebooks/               <stage>.qmd, <stage>.params.yml,
#                                                              _quarto.yml (freeze: true)
#
#   01_mock_py  Jupyter engine, kernel magic-py-gpu-base, in magic-py-gpu-base; one cell returns a
#               DataFrame (an HTML table), so the freeze entry records Quarto's two CDN script tags
#   02_mock_r   knitr, in magic-r-sc-base
#
# Each render runs with HOME, TMPDIR and the XDG folders under hidden names at the render root.
# Run it after any edit of a stage notebook (the freeze hash covers every byte of the .qmd).
#
# Usage: bash make_frozen.sh <scratch directory>   (an existing directory, never under /tmp)
# Environment: PY_IMG, R_IMG override the image references.
set -euo pipefail

here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
skeleton="$(cd "$here/.." && pwd)"
[[ $# -eq 1 && -d "$1" ]] || { echo "usage: make_frozen.sh <existing scratch directory>" >&2; exit 2; }
work="$(cd "$1" && pwd)/frozen_render"
PY_IMG="${PY_IMG:-ghcr.io/magic-analytics/magic-py-gpu-base:1.0.0}"
R_IMG="${R_IMG:-ghcr.io/magic-analytics/magic-r-sc-base:1.0.0}"

rm -rf "$work"
mkdir -p "$work/secondary/notebooks"
cp -R "$skeleton"/bundles/PRJ042.* "$work/secondary/"
nb="$work/secondary/notebooks"
printf 'project:\n  type: default\nexecute:\n  freeze: true\n' >"$nb/_quarto.yml"

render() {
    local stage="$1" image="$2"
    cp "$skeleton/frozen/$stage.qmd" "$skeleton/frozen/$stage.params.yml" "$nb/"
    docker run --rm --network none -u "$(id -u):$(id -g)" -v "$work:/work" -w /work/secondary/notebooks \
        --entrypoint /bin/bash "$image" -c '
            set -e
            export HOME=/work TMPDIR=/work/.tmp XDG_CACHE_HOME=/work/.cache
            export XDG_DATA_HOME=/work/.local/share XDG_RUNTIME_DIR=/work/.run
            mkdir -p "$TMPDIR" "$XDG_CACHE_HOME" "$XDG_DATA_HOME" "$XDG_RUNTIME_DIR"
            quarto render "$1.qmd"' _ "$stage"
    # the notebook's marker chunk proves that the render executed it
    [[ -f "$nb/EXECUTED_$stage" ]] || { echo "make_frozen: $stage was not executed" >&2; exit 1; }
    local hash md5
    hash="$(grep -o '"hash": "[0-9a-f]*"' "$nb/_freeze/$stage/execute-results/html.json" | cut -d'"' -f4)"
    md5="$(md5sum "$nb/$stage.qmd" | cut -d' ' -f1)"
    [[ "$hash" == "$md5" ]] || { echo "make_frozen: $stage hash $hash differs from md5 $md5" >&2; exit 1; }
    echo "$stage: executed, hash $hash"
}

render 01_mock_py "$PY_IMG"
# its HTML table output makes Quarto record the two CDN script tags the assembly must replace
grep -q 'cdn.jsdelivr.net/npm/requirejs@2.3.6/require.min.js' "$nb/_freeze/01_mock_py/execute-results/html.json" \
    || { echo "make_frozen: 01_mock_py: no CDN script tags of an HTML cell output in its freeze entry" >&2; exit 1; }
render 02_mock_r "$R_IMG"

rm -rf "$skeleton/frozen/_freeze"
mkdir -p "$skeleton/frozen/_freeze"
cp -R "$nb/_freeze/01_mock_py" "$nb/_freeze/02_mock_r" "$skeleton/frozen/_freeze/"
find "$skeleton/frozen/_freeze" -type f | LC_ALL=C sort | while read -r f; do
    printf '%s  %s\n' "$(md5sum "$f" | cut -d' ' -f1)" "${f#"$skeleton"/}"
done
