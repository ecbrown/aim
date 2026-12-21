#!/usr/bin/env sh
# Copyright (C) 2026 Eric C. Brown
# SPDX-License-Identifier: MIT

# Merge append-only host test events into a prepared, source-pinned inventory.
set -eu
if [ "$#" -ne 3 ]; then
    printf 'Usage: %s BASE_INVENTORY.json EVENTS.jsonl OUTPUT.json\n' "$0" >&2
    exit 2
fi
base=$1
events=$2
output=$3

jq -e '
    def hash40: type == "string" and test("^[a-f0-9]{40}$");
    def hash64: type == "string" and test("^[a-f0-9]{64}$");
    def valid_status: IN("PASS", "FAIL", "TIMEOUT", "SKIP", "NOT_RUN", "REFUSED", "UNVERIFIED");
    def path_ok: type == "string" and (startswith("/") | not) and
        (test("(^|/)\\.\\.?(/|$)|//") | not);
    def sha_fields_ok:
        if type == "object" then
            all(to_entries[];
                if (.key | endswith("_sha256")) then (.value == null or (.value | hash64))
                else (.value | sha_fields_ok) end
            )
        elif type == "array" then all(.[]; sha_fields_ok)
        else true end;
    def event_ok($host; $test_id):
        (type == "object") and
        all(keys[];
            IN("host", "test_id", "event_id", "event_order", "observed_utc", "status",
               "source_commit", "receipt_sha256", "test_binary_sha256", "build_evidence_sha256", "test_source_sha256",
               "elapsed_seconds", "aim_export_status", "aim_analysis_status", "aim_closure_status",
               "note", "source_path")
        ) and
        ((has("host") | not) or ((.host | type) == "string" and .host == $host)) and
        ((has("test_id") | not) or ((.test_id | type) == "string" and .test_id == $test_id)) and
        (.event_id | type == "string" and length > 0) and
        (.status | valid_status) and
        (.source_commit == null or (.source_commit | hash40)) and
        (.receipt_sha256 == null or (.receipt_sha256 | hash64)) and
        (.test_binary_sha256 == null or (.test_binary_sha256 | hash64)) and
        (.build_evidence_sha256 == null or (.build_evidence_sha256 | hash64)) and
        (.test_source_sha256 == null or (.test_source_sha256 | hash64)) and
        (.event_order == null or (.event_order | type == "number" and . >= 0 and floor == .)) and
        (.observed_utc == null or .observed_utc == "" or
         (.observed_utc | type == "string" and test("^[0-9]{4}-[0-9]{2}-[0-9]{2}T[0-9]{2}:[0-9]{2}:[0-9]{2}(\\.[0-9]+)?Z$"))) and
        (.elapsed_seconds == null or (.elapsed_seconds | type == "number" and . >= 0)) and
        (.source_path == null or (.source_path | path_ok)) and
        (.note == null or (.note | type == "string")) and
        (if .status == "PASS" then
            (.source_commit | hash40) and (.receipt_sha256 | hash64) and
            ((.test_binary_sha256 | hash64) or (.build_evidence_sha256 | hash64))
         else true end);
    .schema == "aim.zoo.test-inventory.v1" and
    (.programs | type == "array") and
    (.campaigns | type == "array") and sha_fields_ok and
    all(.programs[]; . as $program |
        ($program.host | type == "string" and length > 0) and
        ($program.tests | type == "array") and
        all($program.tests[]; . as $test |
            ($test.native.status | valid_status) and
            ($test.native.events | type == "array") and
            all($test.native.events[]; event_ok($program.host; $test.id)) and
            (([$test.native.events[].event_id] | length) == ([$test.native.events[].event_id] | unique | length)) and
            (if ($test.native.events | length) > 0 then
                ($test.native.events | sort_by([(.event_order // 0), (.observed_utc // ""), .event_id])[-1].status) == $test.native.status
             else $test.native.status == "NOT_RUN" or $test.native.status == "UNVERIFIED" end)
        )
    ) and
    all(.supplemental_events[]?; has("host") and has("test_id") and event_ok(.host; .test_id)) and
    (([.supplemental_events[]? | [.host,.event_id]] | length) ==
     ([.supplemental_events[]? | [.host,.event_id]] | unique | length))
' "$base" >/dev/null || {
    printf 'Base inventory validation failed: %s\n' "$base" >&2
    exit 1
}

jq -s -e '
    def hash40: type == "string" and test("^[a-f0-9]{40}$");
    def hash64: type == "string" and test("^[a-f0-9]{64}$");
    all(.[];
        all(keys[];
            IN("host", "test_id", "event_id", "event_order", "observed_utc", "status",
               "source_commit", "receipt_sha256", "test_binary_sha256", "build_evidence_sha256", "test_source_sha256",
               "elapsed_seconds", "aim_export_status", "aim_analysis_status", "aim_closure_status",
               "note", "source_path")
        ) and
        (.host | type == "string" and length > 0) and
        (.test_id | type == "string" and length > 0) and
        (.event_id | type == "string" and length > 0) and
        (.status | IN("PASS", "FAIL", "TIMEOUT", "SKIP", "NOT_RUN", "REFUSED", "UNVERIFIED")) and
        (.source_commit == null or (.source_commit | hash40)) and
        (.receipt_sha256 == null or (.receipt_sha256 | hash64)) and
        (.test_binary_sha256 == null or (.test_binary_sha256 | hash64)) and
        (.build_evidence_sha256 == null or (.build_evidence_sha256 | hash64)) and
        (.test_source_sha256 == null or (.test_source_sha256 | hash64)) and
        (.event_order == null or (.event_order | type == "number" and . >= 0 and floor == .)) and
        (.observed_utc == null or .observed_utc == "" or
         (.observed_utc | type == "string" and test("^[0-9]{4}-[0-9]{2}-[0-9]{2}T[0-9]{2}:[0-9]{2}:[0-9]{2}(\\.[0-9]+)?Z$"))) and
        (.elapsed_seconds == null or (.elapsed_seconds | type == "number" and . >= 0)) and
        (.source_path == null or (.source_path | type == "string" and (startswith("/") | not) and (test("(^|/)\\.\\.?(/|$)|//") | not))) and
        (.note == null or (.note | type == "string")) and
        (if .status == "PASS" then
            (.source_commit | hash40) and (.receipt_sha256 | hash64) and
            ((.test_binary_sha256 | hash64) or (.build_evidence_sha256 | hash64))
         else true end)
    )
' "$events" >/dev/null || {
    printf 'Event batch validation failed: %s\n' "$events" >&2
    exit 1
}

jq --slurpfile events "$events" --arg snapshot_utc "$(date -u +%Y-%m-%dT%H:%M:%SZ)" '
    def append_event($event):
        if any(.[]; .event_id == $event.event_id and . != $event) then
            error("conflicting event identity: " + $event.event_id)
        elif any(.[]; .event_id == $event.event_id) then .
        else . + [$event]
        end;
    def append_once($event):
        .native.events = ((.native.events // []) | append_event($event) |
            sort_by([(.event_order // 0), (.observed_utc // ""), .event_id])) |
        .native.events[-1] as $latest |
        .native.status = ($latest.status // "NOT_RUN") |
        if .aim.case_link == null then
            if $latest.aim_export_status then .aim.export = {status:$latest.aim_export_status} else . end |
            if $latest.aim_analysis_status then .aim.analysis = {status:$latest.aim_analysis_status} else . end |
            if $latest.aim_closure_status then .aim.closure = {status:$latest.aim_closure_status} else . end
        else . end;
    reduce $events[] as $event (.;
        if any(.programs[]; .host == $event.host and any(.tests[]; .id == $event.test_id)) then
            .programs |= map(
                if .host != $event.host then .
                else .tests |= map(if .id == $event.test_id then append_once($event) else . end)
                end
            )
        else
            .supplemental_events = ((.supplemental_events // []) |
                if any(.[]; .host == $event.host and .event_id == $event.event_id and . != $event) then
                    error("conflicting supplemental event identity: " + $event.event_id)
                elif any(.[]; .host == $event.host and .event_id == $event.event_id) then .
                else . + [$event] end | sort_by([.host, .event_id]))
        end
    ) | .snapshot_utc = $snapshot_utc
' "$base" > "$output"

jq -e '
    all(.programs[]; (.configured_count == (.tests | length)) and
        (([.tests[].id] | length) == ([.tests[].id] | unique | length)))
' "$output" >/dev/null
