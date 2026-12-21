#!/bin/sh
# Copyright (C) 2026 Eric C. Brown
# SPDX-License-Identifier: MIT

set -eu

if [ "$#" -ne 2 ]; then
    echo 'usage: render-recipes.sh aim-1.0.0.tar.gz output-directory' >&2
    exit 2
fi

archive=$1
destination=$2
recipe_root=$(CDPATH='' cd "$(dirname "$0")" && pwd -P)

if [ ! -f "$archive" ] || [ -e "$destination" ]; then
    echo 'Supply the release source archive and a new output directory.' >&2
    exit 2
fi

# All currently shipped recipes describe AIM 1.0.0. Guard against accidentally
# filling their checksums from another release or a binary archive.
if ! tar -xOf "$archive" aim-1.0.0/CMakeLists.txt |
    grep -q '^project(aim VERSION 1\.0\.0 LANGUAGES C)$'; then
    echo 'The archive must contain the AIM 1.0.0 source tree.' >&2
    exit 2
fi

digest() {
    hash_output=$(openssl dgst "-$1" -r "$archive")
    printf '%s\n' "$hash_output" | awk '{print $1}'
}

sha256=$(digest sha256)
sha512=$(digest sha512)
blake2b=$(digest blake2b512)
blake2s=$(digest blake2s256)
rmd160=$(digest ripemd160)
md5=$(digest md5)
source_size=$(wc -c < "$archive" | tr -d '[:space:]')
sha256_base64=$(openssl dgst -sha256 -binary "$archive" | openssl base64 -A)
sha256_sri=sha256-$sha256_base64

mkdir "$destination"
destination=$(CDPATH='' cd "$destination" && pwd -P)
case "$destination/" in
    "$recipe_root/"*)
        rmdir "$destination"
        echo 'Put the rendered directory outside the source recipe directory.' >&2
        exit 2
        ;;
esac
cp -R "$recipe_root/." "$destination/"

# Keep the instructions and the renderer itself as plain documentation/code.
# The package metadata files are the only files whose checksums are rendered.
find "$destination" -type f ! -name 'README*' ! -name render-recipes.sh -print |
while IFS= read -r recipe; do
    if grep -q '@SOURCE_' "$recipe"; then
        sed -e "s|@SOURCE_SHA256@|$sha256|g" \
            -e "s|@SOURCE_SHA512@|$sha512|g" \
            -e "s|@SOURCE_BLAKE2B@|$blake2b|g" \
            -e "s|@SOURCE_BLAKE2S@|$blake2s|g" \
            -e "s|@SOURCE_RMD160@|$rmd160|g" \
            -e "s|@SOURCE_MD5@|$md5|g" \
            -e "s|@SOURCE_SIZE@|$source_size|g" \
            -e "s|@SOURCE_SHA256_SRI@|$sha256_sri|g" \
            -e "s|@SOURCE_SHA256_BASE64@|$sha256_base64|g" \
            "$recipe" > "$recipe.rendered"
        if grep -q '@SOURCE_' "$recipe.rendered"; then
            echo "Unresolved archive checksum in $recipe" >&2
            exit 1
        fi
        cat "$recipe.rendered" > "$recipe"
        rm "$recipe.rendered"
    fi
done

find "$destination" -type f -name distinfo.in -print |
while IFS= read -r template; do
    mv "$template" "${template%.in}"
done
if [ -f "$destination/spack/package.py.in" ]; then
    mv "$destination/spack/package.py.in" "$destination/spack/package.py"
fi

printf '%s  %s\n' "$sha256" "$(basename "$archive")" > "$destination/SOURCE-SHA256SUMS"
printf 'Rendered package recipes in %s\n' "$destination"
