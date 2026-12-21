#!/usr/bin/env sh
# Copyright (C) 2026 Eric C. Brown
# SPDX-License-Identifier: MIT

# Render one immutable inventory snapshot as an offline, static HTML page.
set -eu
if [ "$#" -ne 2 ]; then
    printf 'Usage: %s INVENTORY.json OUTPUT_DIRECTORY\n' "$0" >&2
    exit 2
fi
input=$1
out=$2

jq -e '
    def path_ok: type == "string" and (startswith("/") | not) and
        (test("(^|/)\\.\\.?(/|$)|//") | not);
    def hash40: type == "string" and test("^[a-f0-9]{40}$");
    def hash64: type == "string" and test("^[a-f0-9]{64}$");
    def sha_fields_ok:
        if type == "object" then
            all(to_entries[];
                if (.key | endswith("_sha256")) then (.value == null or (.value | hash64))
                else (.value | sha_fields_ok) end
            )
        elif type == "array" then all(.[]; sha_fields_ok)
        else true end;
    def native_status: IN("PASS", "FAIL", "TIMEOUT", "SKIP", "NOT_RUN", "REFUSED", "UNVERIFIED");
    def public_event_keys:
        all(keys[];
            IN("host", "test_id", "event_id", "event_order", "observed_utc", "status",
               "source_commit", "receipt_sha256", "test_binary_sha256", "build_evidence_sha256", "test_source_sha256",
               "elapsed_seconds", "aim_export_status", "aim_analysis_status", "aim_closure_status",
               "note", "source_path")
        );
    def event_ok($host; $test_id):
        (type == "object") and public_event_keys and
        ((has("host") | not) or ((.host | type) == "string" and .host == $host)) and
        ((has("test_id") | not) or ((.test_id | type) == "string" and .test_id == $test_id)) and
        (.event_id | type == "string" and length > 0) and
        (.status | native_status) and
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
    def case_path: type == "string" and
        test("^[a-z0-9][a-z0-9-]*/[a-z0-9][a-z0-9-]*/[a-f0-9]{64}/$");
    def safe_public_strings:
        [.. | strings] | all(.[];
            (test("(^|[^A-Za-z0-9_.-])/(home|Users|tmp|private|run|mnt|media|var|root|Volumes|workspace|opt|usr|src)/|(^|[^A-Za-z0-9_.-])[A-Za-z]:[\\\\/]")) | not
        );
    .schema == "aim.zoo.test-inventory.v1" and
    (.snapshot_utc | type == "string") and
    (.programs | type == "array" and length > 0) and
    (.configured_total == ([.programs[].configured_count] | add)) and
    ([.programs[].host] | length == (unique | length)) and
    (.campaigns | type == "array") and sha_fields_ok and
    all(.programs[];
        . as $program |
        ($program.host | test("^[a-z0-9-]+$")) and
        ($program.configured_count == ($program.tests | length)) and
        ($program.source.commit == null or ($program.source.commit | hash40)) and
        ($program.build.config_sha256 == null or ($program.build.config_sha256 | hash64)) and
        ($program.discovery.sha256 == null or ($program.discovery.sha256 | hash64)) and
        (($program.build.id == null) or ($program.build.id | type == "string" and length > 0)) and
        ([$program.tests[].id] | length == (unique | length)) and
        all($program.tests[];
            . as $test |
            ($test.id | type == "string" and length > 0) and
            ($test.name | type == "string" and length > 0) and
            (($test.registration == null) or ($test.registration | type == "string")) and
            ($test.native.status | native_status) and
            ($test.native.events | type == "array") and
            all($test.native.events[]; event_ok($program.host; $test.id)) and
            (([$test.native.events[].event_id] | length) == ([$test.native.events[].event_id] | unique | length)) and
            (if ($test.native.events | length) > 0 then
                ($test.native.events | sort_by([(.event_order // 0), (.observed_utc // ""), .event_id])[-1].status) == $test.native.status
             else $test.native.status == "NOT_RUN" or $test.native.status == "UNVERIFIED" end) and
            ($test.aim.export.status | type == "string") and
            ($test.aim.analysis.status | type == "string") and
            ($test.aim.closure.status | type == "string") and
            (($test.source_path == null) or ($test.source_path | path_ok)) and
            (($test.input_path == null) or ($test.input_path | path_ok)) and
            (($test.source_line == null) or ($test.source_line | type == "number" and . > 0 and floor == .)) and
            (($test.aim.case_link == null) or
                (($test.aim.case_link.path | case_path) and
                 (($test.aim.case_link.label == null) or ($test.aim.case_link.label | type == "string"))))
        )
    ) and
    all(.supplemental_events[]?; has("host") and has("test_id") and event_ok(.host; .test_id)) and
    (([.supplemental_events[]? | [.host,.event_id]] | length) ==
     ([.supplemental_events[]? | [.host,.event_id]] | unique | length)) and
    all(.campaigns[];
        . as $campaign |
        ($campaign.rows | type == "array") and (($campaign.rows | length) == $campaign.target_count) and
        ($campaign.source.evidence_sha256 == null or ($campaign.source.evidence_sha256 | hash64)) and
        all($campaign.rows[];
            . as $row |
            ($row.native.status | native_status) and
            (if $row.native.status == "PASS" then ($campaign.source.evidence_sha256 | hash64) else true end) and
            (($row.aim.case_link == null) or
                (($row.aim.case_link.path | case_path) and
                 (($row.aim.case_link.label == null) or ($row.aim.case_link.label | type == "string"))))
        )
    ) and
    safe_public_strings
' "$input" >/dev/null || {
    printf 'Inventory schema or public-safety validation failed: %s\n' "$input" >&2
    exit 1
}

mkdir -p "$out"
cp "$input" "$out/inventory.json"
{
cat <<'HTML'
<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>AIM QC configured test inventory</title>
<style>
body{max-width:90rem;margin:2rem auto;padding:0 1rem;color:#1b3036;font:1rem/1.5 system-ui,sans-serif}
h1{font:2.2rem Georgia,serif}a{color:#14665b}code{font-size:.85em;overflow-wrap:anywhere}
small,.muted{color:#52676c}.summary{display:flex;flex-wrap:wrap;gap:.7rem;margin:1rem 0}
.summary span,.badge{display:inline-block;padding:.18rem .5rem;border:1px solid #c7d4d2;border-radius:999px;background:#f4f7f6;font-size:.82rem}
.controls{position:sticky;top:0;z-index:2;display:flex;flex-wrap:wrap;gap:.6rem;padding:.8rem 0;background:#fff}
input,select{padding:.55rem;border:1px solid #9eafaf;border-radius:5px;font:inherit}
section{margin:1.6rem 0}h2{font:1.5rem Georgia,serif;border-bottom:2px solid #14665b;padding-bottom:.35rem}
table{width:100%;border-collapse:collapse;font-size:.88rem}th,td{text-align:left;vertical-align:top;padding:.45rem .5rem;border-bottom:1px solid #dce3e1}
th{position:sticky;top:3.6rem;background:#edf4f2}td:nth-child(1){min-width:13rem}td:nth-child(2){min-width:12rem}
.status-PASS{background:#e2f2e9;border-color:#9ac8ab}.status-FAIL,.status-TIMEOUT,.status-REFUSED{background:#fff0e8;border-color:#e1b393}.status-UNVERIFIED{background:#fff8d8;border-color:#d9c477}
details{margin:.2rem 0}summary{cursor:pointer;color:#315b54}.campaign{border-left:4px solid #93aea8;padding-left:.8rem}
@media(max-width:48rem){body{margin:1rem auto}table{font-size:.8rem}th,td{padding:.35rem}}
</style>
</head>
<body>
<h1>AIM QC test inventory</h1>
<p>This page separates configured native tests from AIM export, analysis, and closure evidence. A native PASS describes only the recorded host test event. It does not qualify an AIM result. Unrun tests remain pending; campaign rows are separate from CTest or GTest denominators.</p>
<p><a href="../../../index.html">Rolling Zoo</a> · <a href="inventory.json">Machine-readable inventory</a> · <a href="SHA256SUMS">Snapshot checksums</a></p>
HTML
jq -r '
    "<div class=\"summary\"><span>Configured native selectors: \(.configured_total)</span>" +
    "<span>Programs: \(.programs|length)</span>" +
    "<span>Separate campaign targets: \([.campaigns[].target_count]|add // 0)</span>" +
    "<span>Snapshot: \(.snapshot_utc|@html)</span></div>"
' "$input"
cat <<'HTML'
<div class="controls"><label>Find <input id="find" type="search" placeholder="test, source file, or registration"></label><label>Program <select id="program"><option value="">All programs</option>
HTML
jq -r '.programs[] | "<option value=\"\(.host|@html)\">\(.label|@html) (\(.configured_count))</option>"' "$input"
cat <<'HTML'
</select></label><label>Native status <select id="status"><option value="">All statuses</option><option>PASS</option><option>FAIL</option><option>TIMEOUT</option><option>SKIP</option><option>REFUSED</option><option>NOT_RUN</option><option>UNVERIFIED</option></select></label><span id="visible" class="muted" aria-live="polite"></span></div>
HTML
jq -r '
    def row($p; $t):
        "<tr data-program=\"\($p.host|@html)\" data-status=\"\($t.native.status|@html)\" data-search=\"\(([$t.name,$t.registration,$t.source_path] | map(. // "") | join(" ") | ascii_downcase | @html))\"><td><strong>\($t.name|@html)</strong><br><code>\($t.id|@html)</code>" +
        (if $t.registration then "<br><small>\($t.registration|@html)</small>" else "" end) +
        "</td><td>\($t.source_path // "source location not mapped" | @html)" +
        (if $t.source_line then ":\($t.source_line|tostring|@html)" else "" end) +
        "</td><td><span class=\"badge status-\($t.native.status|@html)\">\($t.native.status|@html)</span><br><small>\(($t.native.events|length) // 0) event(s)</small>" +
        (if ($t.native.events|length)>0 then "<details><summary>Event provenance</summary>" +
          ($t.native.events | map("<div><code>\(.event_id|@html)</code> · \(.status|@html) · source <code>\(.source_commit // "unknown"|@html)</code>" + (if .receipt_sha256 then " · receipt <code>\(.receipt_sha256|@html)</code>" else "" end) + (if .test_binary_sha256 then " · binary <code>\(.test_binary_sha256|@html)</code>" else "" end) + (if .build_evidence_sha256 then " · build evidence <code>\(.build_evidence_sha256|@html)</code>" else "" end) + (if .test_source_sha256 then " · test source <code>\(.test_source_sha256|@html)</code>" else "" end) + (if .elapsed_seconds != null then " · \(.elapsed_seconds|tostring|@html) s" else "" end) + (if .aim_export_status then " · export \(.aim_export_status|@html)" else "" end) + (if .aim_analysis_status then " · analysis \(.aim_analysis_status|@html)" else "" end) + (if .aim_closure_status then " · closure \(.aim_closure_status|@html)" else "" end) + (if .note then " · \(.note|@html)" else "" end) + "</div>") | join("")) + "</details>" else "" end) +
        "</td><td>\($t.aim.export.status|@html)" + (if $t.aim.export.reason then "<br><small>\($t.aim.export.reason|@html)</small>" else "" end) +
        "</td><td>\($t.aim.analysis.status|@html)" + (if $t.aim.analysis.reason then "<br><small>\($t.aim.analysis.reason|@html)</small>" else "" end) +
        "</td><td>\($t.aim.closure.status|@html)" + (if $t.aim.closure.reason then "<br><small>\($t.aim.closure.reason|@html)</small>" else "" end) +
        "</td><td>" + (if $t.aim.case_link then "<a href=\"../../../\($t.aim.case_link.path|@html)index.html\">\($t.aim.case_link.label // "verified case"|@html)</a>" else "—" end) + "</td></tr>";
    .programs[] as $p |
    "<section id=\"\($p.host|@html)\"><h2>\($p.label|@html) <small>(\($p.configured_count) configured tests)</small></h2><p class=\"muted\">Source <code>\($p.source.commit // "unknown"|@html)</code> · build <code>\($p.build.id|@html)</code> · discovery SHA-256 <code>\($p.discovery.sha256 // "not recorded"|@html)</code></p>" +
    "<p class=\"summary\">" + ($p.tests | group_by(.native.status) | map("<span class=\"status-\(.[0].native.status|@html)\">\(.[0].native.status|@html) \(length)</span>") | join("")) + "</p>" +
    "<table><thead><tr><th>Test identity</th><th>Source location</th><th>Native test history</th><th>AIM export</th><th>AIM analysis</th><th>Closure</th><th>Verified case</th></tr></thead><tbody>" + ($p.tests | map(row($p; .)) | join("")) + "</tbody></table></section>"
' "$input"
jq -r '
    (.supplemental_events // []) as $events |
    if ($events | length) == 0 then empty else
        "<section><h2>Events outside the configured inventory</h2><p>These recorded events have no matching configured selector in this snapshot.</p><ul>" +
        ($events | map("<li>\(.host|@html) · <code>\(.test_id|@html)</code> · \(.status|@html) · <code>\(.event_id|@html)</code>" +
                      (if .note then " · \(.note|@html)" else "" end) + "</li>") | join("")) + "</ul></section>"
    end
' "$input"
jq -r '
    def campaign_row:
        "<tr><td>\(.id|@html)</td><td><span class=\"badge status-\(.native.status|@html)\">\(.native.status|@html)</span></td>" +
        "<td>\(.native.reason // ""|@html)</td><td>\(.aim.export.status|@html)</td><td>\(.aim.analysis.status|@html)</td><td>\(.aim.closure.status|@html)</td><td>" +
        (if .aim.case_link then "<a href=\"../../../\(.aim.case_link.path|@html)index.html\">\(.aim.case_link.label // "verified case"|@html)</a>" else "—" end) + "</td></tr>";
    def campaign_table:
        "<h3>\(.label|@html) (\(.target_count) targets)</h3><p>Source <code>\(.source.commit // "not pinned"|@html)</code> · evidence <code>\(.source.evidence_sha256 // "not available"|@html)</code></p>" +
        "<table><thead><tr><th>Target</th><th>Native campaign status</th><th>Reason or scope</th><th>AIM export</th><th>AIM analysis</th><th>Closure</th><th>Case</th></tr></thead><tbody>" +
        (.rows | map(campaign_row) | join("")) + "</tbody></table>";
    if (.campaigns|length)==0 then empty else
      "<section class=\"campaign\"><h2>Separate atomic campaigns</h2><p class=\"muted\">Campaign rows are not configured native CTest/GTest registrations.</p>" +
      (.campaigns | map(campaign_table) | join("")) + "</section>"
    end
' "$input"
cat <<'HTML'
<script>
const program=document.getElementById("program"), status=document.getElementById("status"), find=document.getElementById("find"), visible=document.getElementById("visible");
const rows=[...document.querySelectorAll("tbody tr[data-program]")];
function filterRows(){const q=find.value.toLowerCase(), p=program.value, s=status.value;let shown=0;for(const row of rows){const ok=(!p||row.dataset.program===p)&&(!s||row.dataset.status===s)&&(!q||row.dataset.search.includes(q));row.hidden=!ok;if(ok)shown++;}visible.textContent=`${shown} of ${rows.length} configured rows shown`;}
for(const control of [program,status,find])control.addEventListener("input",filterRows);filterRows();
</script>
</body>
</html>
HTML
} > "$out/index.html"
(cd "$out" && sha256sum inventory.json index.html > SHA256SUMS)
