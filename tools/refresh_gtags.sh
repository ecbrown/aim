#!/bin/sh
# Copyright (C) 2026 Eric C. Brown
# SPDX-License-Identifier: MIT

set -eu

if [ "$#" -ne 3 ]; then
    echo "usage: refresh_gtags.sh source-root gtags-executable file-list" >&2
    exit 2
fi

source_root=$1
gtags_bin=$2
file_list=$3
file_list_tmp=${file_list}.tmp
trap 'rm -f "$file_list_tmp"' 0
trap 'exit 1' HUP INT TERM

(
    cd "$source_root"
    find . \
        -type d \( -name .git -o -name upload -o -name 'build*' \) -prune -o \
        -type f \
        ! -name GTAGS ! -name GRTAGS ! -name GPATH \
        ! -name gtags.files ! -name gtags.files.tmp \
        -print
) > "$file_list_tmp"
mv "$file_list_tmp" "$file_list"
trap - 0 HUP INT TERM

cd "$source_root"
GTAGSLABEL=new-ctags "$gtags_bin" --accept-dotfiles --incremental --file "$file_list"
