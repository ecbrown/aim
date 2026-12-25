#!/bin/sh
# Render one program guide. CMake schedules the independent guides.
# Copyright (C) 2026 Eric C. Brown
# SPDX-License-Identifier: MIT
set -eu
adoc=$1
css=$2
fonts=$3
latex=$4
asciidoctor=$5
pandoc=$6
mathml=${7:---mathml}
base=${adoc%.adoc}
name=${base##*/}
work="${base}.work"
mkdir -p "$work"
trap 'rm -rf "$work"' EXIT
"$asciidoctor" --backend docbook5 --failure-level WARN --out-file "$work/$name.xml" "$adoc"
"$pandoc" --from=docbook --standalone --toc --number-sections --to=html5 "$mathml" --embed-resources \
    "--css=$css" "--output=$work/$name.html" "$work/$name.xml"
"$pandoc" --from=docbook --standalone --toc --number-sections --to=latex --top-level-division=chapter \
    --variable=documentclass=report --variable=geometry:margin=25mm --variable=fontsize=11pt \
    "--lua-filter=${fonts%/*}/latex-code.lua" "--include-in-header=$fonts" \
    "--output=$work/$name.tex" "$work/$name.xml"
(
    cd "$work"
    "$latex" -halt-on-error -interaction=nonstopmode -file-line-error "$name.tex" > "$name.output" || { tail -50 "$name.output" >&2; exit 1; }
    if [ -s "$name.toc" ] || grep -Eq 'Rerun to get|Label\(s\) may have changed|Table widths have changed|rerunfilecheck' "$name.output"; then
        "$latex" -halt-on-error -interaction=nonstopmode -file-line-error "$name.tex" > "$name.output" || { tail -50 "$name.output" >&2; exit 1; }
        if grep -Eq 'Rerun to get|Label\(s\) may have changed|Table widths have changed' "$name.output"; then
            "$latex" -halt-on-error -interaction=nonstopmode -file-line-error "$name.tex" > "$name.output" || { tail -50 "$name.output" >&2; exit 1; }
        fi
    fi
)
mv -f "$work/$name.pdf" "$base.pdf"
mv -f "$work/$name.html" "$base.html"
