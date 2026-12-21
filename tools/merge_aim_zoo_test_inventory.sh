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
    .schema == "aim.zoo.test-inventory.v1" and
    (.programs | type == "array") and
    (.campaigns | type == "array") and
    all(.programs[]; (.host | type == "string") and (.tests | type == "array"))
' "$base" >/dev/null

jq -s -e '
    all(.[];
        (.host | type == "string" and length > 0) and
        (.test_id | type == "string" and length > 0) and
        (.event_id | type == "string" and length > 0) and
        (.status | IN("PASS", "FAIL", "TIMEOUT", "SKIP", "NOT_RUN", "REFUSED")) and
        (.source_commit == null or (.source_commit | test("^[a-f0-9]{40}$"))) and
        (.receipt_sha256 == null or (.receipt_sha256 | test("^[a-f0-9]{64}$")))
    )
' "$events" >/dev/null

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
    ([.programs[].tests[].id] | length) == ([.programs[].tests[].id] | unique | length) and
    all(.programs[]; .configured_count == (.tests | length))
' "$output" >/dev/null
