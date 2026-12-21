#!/usr/bin/env sh
# Copyright (C) 2026 Eric C. Brown
# SPDX-License-Identifier: MIT

# Add an immutable test-inventory revision and update its stable index pointer.
set -eu
if [ "$#" -ne 2 ]; then
    printf 'Usage: %s INVENTORY.json DOWNLOAD_ROOT\n' "$0" >&2
    exit 2
fi
input=$(CDPATH='' cd -- "$(dirname -- "$1")" && pwd)/$(basename -- "$1")
download_root=$(CDPATH='' cd -- "$2" && pwd)
rolling="$download_root/zoo/rolling"
index_root="$rolling/test-inventory"
mkdir -p "$index_root/revisions"
lock="$rolling/.publish-case.lock"
mkdir "$lock"
trap 'rm -rf -- "$lock"' 0
trap 'exit 1' HUP INT TERM
stage="$lock/inventory"
mkdir "$stage"
"$(dirname -- "$0")/render_aim_zoo_test_inventory.sh" "$input" "$stage"
(cd "$stage" && sha256sum -c --strict SHA256SUMS >/dev/null)
jq -r '[.programs[].tests[].aim.case_link, .campaigns[].rows[].aim.case_link]
    | map(select(. != null) | .path) | unique[]' "$stage/inventory.json" > "$lock/case-links"
while IFS= read -r case_path; do
    [ -f "$rolling/${case_path}index.html" ] || {
        printf 'Missing published case: %s\n' "$case_path" >&2
        exit 1
    }
done < "$lock/case-links"
digest=$(sha256sum "$stage/SHA256SUMS" | cut -d ' ' -f 1)
revision="$index_root/revisions/$digest"
if [ -d "$revision" ]; then
    cmp "$stage/SHA256SUMS" "$revision/SHA256SUMS"
    (cd "$revision" && sha256sum -c --strict SHA256SUMS >/dev/null)
else
    mv "$stage" "$revision"
fi
pointer_stage="$lock/index.html"
cat > "$pointer_stage" <<HTML
<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta http-equiv="refresh" content="0; url=revisions/$digest/index.html"><title>AIM QC test inventory</title></head><body><p><a href="revisions/$digest/index.html">Open the current configured test inventory</a></p></body></html>
HTML
mv "$pointer_stage" "$index_root/index.html"
printf '%s\n' "{\"schema\":\"aim.zoo.test-inventory.latest.v1\",\"revision\":\"$digest\",\"path\":\"test-inventory/revisions/$digest/\"}" > "$lock/latest.json"
mv "$lock/latest.json" "$index_root/latest.json"
printf 'zoo/rolling/test-inventory/revisions/%s/\n' "$digest"
