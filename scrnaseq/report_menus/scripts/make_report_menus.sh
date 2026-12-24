#!/usr/bin/env bash
# Regenerate ../frozen/: thirteen synthetic stage notebooks of a single-cell report, their
# params files and their freeze entries. The notebooks are written here (fixed text, no random
# value), then each is rendered once with knitr in the R tier image, offline and as the calling
# user, in the published layout the stage module uses:
#
#   <scratch>/report_menus_render/secondary/notebooks/   <stage>.qmd, <stage>.params.yml,
#                                                        _quarto.yml (freeze: true)
#
# Page titles are placeholders. Some pages hold navigations written as the notebook helpers
# write them (.magic-tabs[data-magic-nav] > ul.magic-nav with data-magic-key, Bootstrap tab
# panes) and links to other pages of the report, for the tests of the page script:
#
#   00_summary             a contrast navigation; the test links
#   10_qc_doublets         no navigation; the test links
#   30_annotation          a cell-type navigation (3 cell types); the test links
#   40_composition         a contrast navigation
#   50_pseudobulk_de       two cell-type navigations: the first holds a contrast navigation in
#                          each pane (NK_cell lacks the contrast C_vs_B), the second does not;
#                          the test links
#   55_pseudobulk_pathways a cell-type navigation of 7 entries (shown as a dropdown) and a
#                          contrast navigation beside it
#   the other seven        no navigation
#
# The test links (data-magic-test="<name>"): query-fragment (a page link with a query key of its
# own and a fragment), plain (./<page>.html), bare (<page>.html), fragment (a page link with a
# fragment), external (https), folder (a link into another folder), self (#top).
#
# Each render runs with HOME, TMPDIR and the XDG folders under hidden names at the render root.
# Run it after any edit (the freeze hash covers every byte of a .qmd). Repeated runs give the
# same notebooks and params files; the script ends by printing the md5 of every file it wrote.
#
# Usage: bash make_report_menus.sh <scratch directory>   (an existing directory, never under /tmp)
# Environment: R_IMG overrides the image reference.
set -euo pipefail

here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
root="$(cd "$here/.." && pwd)"
[[ $# -eq 1 && -d "$1" ]] || { echo "usage: make_report_menus.sh <existing scratch directory>" >&2; exit 2; }
work="$(cd "$1" && pwd)/report_menus_render"
R_IMG="${R_IMG:-ghcr.io/magic-analytics/magic-r-sc-base:1.0.0}"

# A navigation: nav <kind> <label> <id base> <key>|<entry text>|<pane HTML> ...
nav() {
    local kind="$1" label="$2" base="$3" i=0 entry key text pane active selected cls
    shift 3
    printf '<div class="magic-tabs" data-magic-nav="%s" data-magic-dropdown-above="6" data-magic-nav-label="%s">\n' "$kind" "$label"
    printf '<ul class="nav nav-pills magic-nav" role="tablist">\n'
    for entry in "$@"; do
        i=$((i + 1))
        key="${entry%%|*}"; text="${entry#*|}"; text="${text%%|*}"
        if [ "$i" -eq 1 ]; then cls="nav-link active"; selected=true; else cls="nav-link"; selected=false; fi
        printf '<li class="nav-item" role="presentation"><a class="%s" id="%s-%02d-tab" href="#%s-%02d" data-bs-toggle="tab" role="tab" aria-controls="%s-%02d" aria-selected="%s" data-magic-key="%s">%s</a></li>\n' \
            "$cls" "$base" "$i" "$base" "$i" "$base" "$i" "$selected" "$key" "$text"
    done
    printf '</ul>\n<div class="tab-content magic-tab-content">\n'
    i=0
    for entry in "$@"; do
        i=$((i + 1))
        pane="${entry#*|}"; pane="${pane#*|}"
        if [ "$i" -eq 1 ]; then active="tab-pane fade show active"; else active="tab-pane fade"; fi
        printf '<div class="%s" id="%s-%02d" role="tabpanel" aria-labelledby="%s-%02d-tab">\n%s\n</div>\n' "$active" "$base" "$i" "$base" "$i" "$pane"
    done
    printf '</div>\n</div>\n'
}
pane() { printf '<p data-magic-test-pane="%s">%s</p>' "$1" "$2"; }
links() {
    cat <<'EOF'
<ul class="magic-test-links">
<li><a data-magic-test="query-fragment" href="./50_pseudobulk_de.html?view=table#results">Pseudobulk results table</a></li>
<li><a data-magic-test="plain" href="./40_composition.html">Composition</a></li>
<li><a data-magic-test="bare" href="55_pseudobulk_pathways.html">Pathways</a></li>
<li><a data-magic-test="fragment" href="./30_annotation.html#markers">Markers</a></li>
<li><a data-magic-test="external" href="https://example.org/guide.html">Guide</a></li>
<li><a data-magic-test="folder" href="../tables/summary.html">Tables</a></li>
<li><a data-magic-test="self" href="#top">Top</a></li>
</ul>
EOF
}
contrasts() { # <id base> <keys...>
    local base="$1" k entries=()
    shift
    for k in "$@"; do entries+=("$k|${k//_/ }|$(pane "$base-$k" "Contrast ${k//_/ }")"); done
    nav contrast "Contrast" "$base" "${entries[@]}"
}

# notebook <stage> <title> <body HTML or empty>
notebook() {
    local stage="$1" title="$2" body="$3"
    {
        printf -- '---\ntitle: %s\nengine: knitr\njupyter:\n  jupytext:\n    text_representation:\n      extension: .qmd\n      format_name: quarto\n' "$title"
        printf '  kernelspec:\n    display_name: MaGIC R single-cell (magic-r-sc-base)\n    language: R\n    name: magic-r-sc-base\n---\n\n'
        printf 'A synthetic page of a single-cell report.\n\n'
        if [ -n "$body" ]; then printf '```{=html}\n%s\n```\n\n' "$body"; fi
        printf '```{r}\n#| label: page\ncat("MAGIC-PAGE %s", "\\n")\n```\n' "$stage"
    } > "$frozen/$stage.qmd"
    printf '"stage": "%s"\n"analysis_id": "PRJ042"\n"bundles": {}\n"primary": []\n' "$stage" > "$frozen/$stage.params.yml"
}

frozen="$root/frozen"
rm -rf "$frozen"
mkdir -p "$frozen/_freeze"

notebook 00_summary "Summary" "$(contrasts sum-contrast A_vs_B C_vs_B)
$(links)"
notebook 10_qc_doublets "QC and doublets" "$(links)"
notebook 20_integration "Integration" ""
notebook 30_annotation "Annotation" "$(nav cell_type "Cell type" ann-ct \
    "b_cell|B cell|$(pane ann-b_cell "Annotation B cell")" \
    "NK_cell|NK cell|$(pane ann-NK_cell "Annotation NK cell")" \
    "t_cell|T cell|$(pane ann-t_cell "Annotation T cell")")
$(links)"
notebook 40_composition "Composition" "$(contrasts comp-contrast A_vs_B C_vs_B)"
notebook 50_pseudobulk_de "Pseudobulk DE" "$(nav cell_type "Cell type" de-ct \
    "b_cell|B cell|$(contrasts de-b_cell A_vs_B C_vs_B)" \
    "NK_cell|NK cell|$(contrasts de-NK_cell A_vs_B)" \
    "t_cell|T cell|$(contrasts de-t_cell A_vs_B C_vs_B)")
$(nav cell_type "Cell type" de-ct2 \
    "b_cell|B cell|$(pane de2-b_cell "Second B cell")" \
    "NK_cell|NK cell|$(pane de2-NK_cell "Second NK cell")" \
    "t_cell|T cell|$(pane de2-t_cell "Second T cell")")
$(links)"
notebook 55_pseudobulk_pathways "Pseudobulk pathways" "$(nav cell_type "Cell type" pw-ct \
    "b_cell|B cell|$(pane pw-b_cell "Pathways B cell")" \
    "NK_cell|NK cell|$(pane pw-NK_cell "Pathways NK cell")" \
    "t_cell|T cell|$(pane pw-t_cell "Pathways T cell")" \
    "monocyte|Monocyte|$(pane pw-monocyte "Pathways monocyte")" \
    "dendritic_cell|Dendritic cell|$(pane pw-dendritic_cell "Pathways dendritic cell")" \
    "plasma_cell|Plasma cell|$(pane pw-plasma_cell "Pathways plasma cell")" \
    "platelet|Platelet|$(pane pw-platelet "Pathways platelet")")
$(contrasts pw-contrast A_vs_B C_vs_B)"
notebook 60_programs_tfs "Programs and TFs" ""
notebook 70_communication "Communication" ""
notebook 80_trajectory_velocity "Trajectory and velocity" ""
notebook 85_cnv "CNV" ""
notebook 90_vdj "Immune repertoire" ""
notebook 95_subsets "Subsets" ""

rm -rf "$work"
mkdir -p "$work/secondary/notebooks"
nb="$work/secondary/notebooks"
printf 'project:\n  type: default\nexecute:\n  freeze: true\n' > "$nb/_quarto.yml"
cp "$frozen"/*.qmd "$frozen"/*.params.yml "$nb/"
docker run --rm --network none -u "$(id -u):$(id -g)" -v "$work:/work" -w /work/secondary/notebooks \
    --entrypoint /bin/bash "$R_IMG" -c '
        set -e
        export HOME=/work TMPDIR=/work/.tmp XDG_CACHE_HOME=/work/.cache
        export XDG_DATA_HOME=/work/.local/share XDG_RUNTIME_DIR=/work/.run
        mkdir -p "$TMPDIR" "$XDG_CACHE_HOME" "$XDG_DATA_HOME" "$XDG_RUNTIME_DIR"
        for q in *.qmd; do quarto render "$q"; done'
for q in "$frozen"/*.qmd; do
    stage="${q##*/}"; stage="${stage%.qmd}"
    json="$nb/_freeze/$stage/execute-results/html.json"
    hash="$(grep -o '"hash": "[0-9a-f]*"' "$json" | cut -d'"' -f4)"
    md5="$(md5sum "$q" | cut -d' ' -f1)"
    [[ "$hash" == "$md5" ]] || { echo "make_report_menus: $stage hash $hash differs from md5 $md5" >&2; exit 1; }
    grep -q "MAGIC-PAGE $stage" "$json" || { echo "make_report_menus: $stage was not executed" >&2; exit 1; }
    mkdir -p "$frozen/_freeze/$stage/execute-results"
    cp "$json" "$frozen/_freeze/$stage/execute-results/html.json"
done
find "$frozen" -type f | LC_ALL=C sort | while read -r f; do
    printf '%s  %s\n' "$(md5sum "$f" | cut -d' ' -f1)" "${f#"$root"/}"
done
