#!/usr/bin/env sh
# Copyright (C) 2026 Eric C. Brown
# SPDX-License-Identifier: MIT

# Add an immutable theory-census revision to the rolling Zoo and update its stable index pointer.
set -eu
if [ "$#" -ne 2 ]; then
    printf 'Usage: %s CENSUS.json DOWNLOAD_ROOT\n' "$0" >&2
    exit 2
fi
input=$(CDPATH='' cd -- "$(dirname -- "$1")" && pwd)/$(basename -- "$1")
download_root=$(CDPATH='' cd -- "$2" && pwd)
rolling="$download_root/zoo/rolling"
index_root="$rolling/theory-census"
mkdir -p "$index_root/revisions"
lock="$rolling/.publish-case.lock"
mkdir "$lock"
trap 'rm -rf -- "$lock"' 0
trap 'exit 1' HUP INT TERM
stage="$lock/census"

verify_snapshot_dir() {
    snapshot_dir=$1
    (cd "$snapshot_dir" && sha256sum -c --strict SHA256SUMS >/dev/null) || return 1
    actual_files=$(cd "$snapshot_dir" && find . -type f -print | LC_ALL=C sort)
    expected_files=$(printf '%s\n' ./SHA256SUMS ./census.json ./index.html | LC_ALL=C sort)
    [ "$actual_files" = "$expected_files" ] || {
        printf 'Snapshot has unmanifested or missing files: %s\n' "$snapshot_dir" >&2
        return 1
    }
    actual_dirs=$(cd "$snapshot_dir" && find . -type d -print | LC_ALL=C sort)
    [ "$actual_dirs" = . ] || {
        printf 'Snapshot has unexpected directories: %s\n' "$snapshot_dir" >&2
        return 1
    }
    actual_links=$(cd "$snapshot_dir" && find . -type l -print)
    [ -z "$actual_links" ] || {
        printf 'Snapshot contains symlinks: %s\n' "$snapshot_dir" >&2
        return 1
    }
}

"$(dirname -- "$0")/render_aim_zoo_theory_census.sh" "$input" "$stage"
verify_snapshot_dir "$stage"
digest=$(sha256sum "$stage/SHA256SUMS" | cut -d ' ' -f 1)
revision="$index_root/revisions/$digest"
if [ -d "$revision" ]; then
    cmp "$stage/SHA256SUMS" "$revision/SHA256SUMS"
    verify_snapshot_dir "$revision"
else
    mv "$stage" "$revision"
fi
pointer_stage="$lock/index.html"
cat > "$pointer_stage" <<HTML
<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta http-equiv="refresh" content="0; url=revisions/$digest/index.html"><title>AIM theory census</title></head><body><p><a href="revisions/$digest/index.html">Current theory census</a></p></body></html>
HTML
mv "$pointer_stage" "$index_root/index.html"
printf '%s\n' "{\"schema\":\"aim.zoo.theory-census.latest.v1\",\"revision\":\"$digest\",\"path\":\"theory-census/revisions/$digest/\"}" > "$lock/latest.json"
mv "$lock/latest.json" "$index_root/latest.json"
printf 'zoo/rolling/theory-census/revisions/%s/\n' "$digest"
