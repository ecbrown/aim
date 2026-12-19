#!/usr/bin/env sh
# Copyright (C) 2026 Eric C. Brown
# SPDX-License-Identifier: MIT

set -eu
if [ "$#" -ne 3 ]; then
    printf 'Usage: %s SOURCE_WITH_SHA256SUMS DOWNLOAD_ROOT AIM_MANUAL_GEN\n' "$0" >&2
    exit 2
fi
source_root=$(CDPATH= cd -- "$1" && pwd)
download_root=$(CDPATH= cd -- "$2" && pwd)
generator=$3
manifest="$source_root/SHA256SUMS"

# Leave navigation pages at the site URL. Keep all manifest-listed assets,
# including their subsidiary manifests and downloadable HTML editions.
set --
while IFS= read -r record; do
    digest=${record%%  *}
    asset=${record#*  }
    case "$digest" in *[!0123456789abcdef]*|'') exit 2 ;; esac
    [ "${#digest}" -eq 64 ] && [ "${#record}" -ge 67 ] || exit 2
    case "$asset" in
        index.html|playground.html|gallery/index.html) continue ;;
        README.txt|assets/*|gallery/*|manual/*|programs/*|text/*|wasm/*|zoo/*) ;;
        *) printf 'Unexpected asset path %s\n' "$asset" >&2; exit 2 ;;
    esac
    case "/$asset/" in *'/../'*|*'/./'*|*'//'*) exit 2 ;; esac
    set -- "$@" "$asset"
done < "$manifest"
[ "$#" -gt 0 ]

mkdir -p "$download_root/sha256"
lock="$download_root/.publish-snapshot.lock"
mkdir "$lock"
trap 'rm -rf -- "$lock"' 0
trap 'exit 1' HUP INT TERM
staging="$lock/assets"
mkdir "$staging"
for asset do
    mkdir -p "$staging/$(dirname "$asset")"
    cp -p "$source_root/$asset" "$staging/$asset"
done

"$generator" --manifest "$staging" "$staging/SHA256SUMS" "$@"
# Detect a concurrent edit to a source asset after the caller wrote its manifest.
awk '{
    path = substr($0, 67)
    if (path != "index.html" && path != "playground.html" && path != "gallery/index.html") print
}' "$manifest" | LC_ALL=C sort > "$lock/expected"
LC_ALL=C sort "$staging/SHA256SUMS" > "$lock/actual"
cmp "$lock/expected" "$lock/actual"
digest=$("$generator" --sha256 "$staging/SHA256SUMS")
snapshot="$download_root/sha256/$digest"
if [ -d "$snapshot" ]; then
    "$generator" --verify-manifest "$snapshot" "$staging/SHA256SUMS" "$@"
    cmp "$snapshot/SHA256SUMS" "$staging/SHA256SUMS"
else
    cmake -E rename "$staging" "$snapshot"
fi

ln -s "sha256/$digest" "$lock/latest"
cmake -E rename "$lock/latest" "$download_root/latest"
printf '%s\n' "$digest"
