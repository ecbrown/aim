#!/bin/sh
# Copyright (C) 2026 Eric C. Brown
# SPDX-License-Identifier: MIT
#
# Computes the stored results of the molecule menu of docs/playground.html and writes its index.
#
#   sh tools/build_molecule_menu.sh AIM MENU_TOOL SETD_DIR DATA_DIR WORK_DIR [id ...]
#
# AIM        the aim command that makes the numbers
# MENU_TOOL  the aim_molecule_menu executable (cmake --build <build> --target aim_molecule_menu)
# SETD_DIR   <id>.molden and <id>.xyz of the RHF/dyall-v2z runs of PySCF
# DATA_DIR   the menu data: <id>.molden, <id>.wfx, <id>.results.json and index.json
# WORK_DIR   project files, run summaries and logs (not published)
#
# With no id the index is rewritten from what DATA_DIR already holds. AIM_MENU_BIE=off leaves out the basin interaction
# energies; AIM_MENU_THREADS sets the threads of a run (default 2). A molecule whose PySCF run is not OK (its geometry is
# not a minimum, or RHF is unstable), or whose AIM run or audit does not pass, stops the script; nothing of it is put in
# DATA_DIR. The basis and geometry that the page states are those of the comment line of SETD_DIR/<id>.xyz.
set -eu

if [ "$#" -lt 5 ]; then
    sed -n '5,18p' "$0" >&2
    exit 2
fi
aim=$1
menu=$2
setd=$(CDPATH= cd -- "$3" && pwd)
mkdir -p "$4" "$5"
data=$(CDPATH= cd -- "$4" && pwd)
work=$(CDPATH= cd -- "$5" && pwd)
shift 5
bie=${AIM_MENU_BIE:-on}
threads=${AIM_MENU_THREADS:-2}
table=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)/molecule_menu.tsv

for id in "$@"; do
    case $id in *[!a-z0-9_]* | '') printf 'not a molecule id: %s\n' "$id" >&2; exit 2 ;; esac
    rm -f "$data/$id.results.json" "$data/$id.wfx" "$data/$id.molden" "$work/$id.aimh5" "$work/$id.run.json" "$work/$id.wfx"
    status=$(awk -v id="$id" '$1 == id && ($2 == "OK" || $2 == "CHECK") { print $2; exit }' "$setd/$id.out")
    if [ "$status" != OK ]; then
        printf '%s: the PySCF run is not OK (%s); no entry\n' "$id" "${status:-no status line}" >&2
        exit 1
    fi
    cp "$setd/$id.molden" "$work/$id.molden"
    command="aim run $id.molden --declare-determinant hf --bie $bie"
    "$aim" run "$work/$id.molden" --declare-determinant hf --bie "$bie" --cpus "$threads" \
        --h5 "$work/$id.aimh5" --json "$work/$id.run.json" >"$work/$id.run.log" 2>&1
    "$aim" verify --audit "$work/$id.aimh5" >"$work/$id.audit.log" 2>&1
    "$aim" convert "$work/$id.molden" "$work/$id.wfx" --declare-determinant hf >"$work/$id.convert.log" 2>&1
    "$menu" results "$setd" "$id" "$work/$id.aimh5" "$work/$id.run.json" "$work/$id.audit.log" "$work/$id.wfx" \
        "$command" "$data"
    cp "$work/$id.molden" "$work/$id.wfx" "$data/"
    printf '%s: results written\n' "$id"
done
"$menu" index "$table" "$data"
