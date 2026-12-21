#!/usr/bin/env sh
# Copyright (C) 2026 Eric C. Brown
# SPDX-License-Identifier: MIT

# Add an immutable test-inventory revision and update its stable index pointer.
set -eu
if [ "$#" -ne 3 ]; then
    printf 'Usage: %s INVENTORY.json EVIDENCE.json DOWNLOAD_ROOT\n' "$0" >&2
    exit 2
fi
input=$(CDPATH='' cd -- "$(dirname -- "$1")" && pwd)/$(basename -- "$1")
evidence=$(CDPATH='' cd -- "$(dirname -- "$2")" && pwd)/$(basename -- "$2")
download_root=$(CDPATH='' cd -- "$3" && pwd)
rolling="$download_root/zoo/rolling"
index_root="$rolling/test-inventory"
mkdir -p "$index_root/revisions"
lock="$rolling/.publish-case.lock"
mkdir "$lock"
trap 'rm -rf -- "$lock"' 0
trap 'exit 1' HUP INT TERM
stage="$lock/inventory"
mkdir "$stage"

verify_snapshot_dir() {
    snapshot_dir=$1
    (cd "$snapshot_dir" && sha256sum -c --strict SHA256SUMS >/dev/null) || return 1
    actual_files=$(cd "$snapshot_dir" && find . -type f -print | LC_ALL=C sort)
    expected_files=$(printf '%s\n' ./SHA256SUMS ./index.html ./inventory.json | LC_ALL=C sort)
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

# The proof manifest stays local and is never copied into the published snapshot.
# It contains absolute paths only on this machine; the public inventory carries hashes.
jq -e '
    def hash64: type == "string" and test("^[a-f0-9]{64}$");
    type == "array" and
    all(.[];
        (type == "object") and
        ((keys | sort) == ["path", "sha256"]) and
        (.path | type == "string" and startswith("/") and
            (test("[[:cntrl:]\\\\]") | not)) and
        (.sha256 | hash64)
    ) and
    ([.[].path] | length == (unique | length))
' "$evidence" >/dev/null || {
    printf 'Invalid private evidence manifest: expected unique absolute path/hash entries\n' >&2
    exit 1
}
jq -r '.[] | [.sha256,.path] | @tsv' "$evidence" > "$lock/evidence.tsv"
while IFS="$(printf '\t')" read -r evidence_digest evidence_path; do
    [ -f "$evidence_path" ] || {
        printf 'Missing evidence file: %s\n' "$evidence_path" >&2
        exit 1
    }
    if ! printf '%s  %s\n' "$evidence_digest" "$evidence_path" | sha256sum -c --status -; then
        printf 'Evidence digest mismatch: %s\n' "$evidence_path" >&2
        exit 1
    fi
done < "$lock/evidence.tsv"

# Every PASS remains backed by a locally verified receipt and binary/build record.
jq -r '
    [
      (.programs[]?.tests[]?.native.events[]? | select(.status == "PASS") |
        [.receipt_sha256, .test_binary_sha256, .build_evidence_sha256][]),
      ((.supplemental_events // [])[]? | select(.status == "PASS") |
        [.receipt_sha256, .test_binary_sha256, .build_evidence_sha256][]),
      (.campaigns[]? | select(any(.rows[]?; .native.status == "PASS")) | .source.evidence_sha256)
    ] | map(select(type == "string" and length > 0)) | unique[]
' "$input" > "$lock/required-evidence-hashes"
while IFS= read -r required_digest; do
    [ -n "$required_digest" ] || continue
    jq -e --arg digest "$required_digest" 'any(.[]; .sha256 == $digest)' "$evidence" >/dev/null || {
        printf 'PASS evidence digest is absent from the private manifest: %s\n' "$required_digest" >&2
        exit 1
    }
done < "$lock/required-evidence-hashes"

"$(dirname -- "$0")/render_aim_zoo_test_inventory.sh" "$input" "$stage"
verify_snapshot_dir "$stage"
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
    verify_snapshot_dir "$revision"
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
