#!/usr/bin/env sh
# Copyright (C) 2026 Eric C. Brown
# SPDX-License-Identifier: MIT

# Render one theory census (aim.theory-census.v1) as an offline, static HTML page, in the form of the test-inventory snapshot of
# the rolling Zoo: index.html, census.json and SHA256SUMS in one directory, with no path outside the repository in any value.
set -eu
if [ "$#" -ne 2 ]; then
    printf 'Usage: %s CENSUS.json OUTPUT_DIRECTORY\n' "$0" >&2
    exit 2
fi
input=$1
out=$2

jq -e '
    def hash64: type == "string" and test("^[a-f0-9]{64}$");
    def status: IN("filled", "partial", "empty");
    def safe_public_strings:
        [.. | strings] | all(.[];
            (test("(^|[^A-Za-z0-9_.-])/(home|Users|tmp|private|run|mnt|media|var|root|Volumes|workspace|opt|usr|src)/|(^|[^A-Za-z0-9_.-])[A-Za-z]:[\\\\/]")) | not
        );
    .schema == "aim.theory-census.v1" and
    (.aim.identity_sha256 | (. == "unknown") or hash64) and
    (.lattice | length == 8) and
    (.hosts | type == "array" and length >= 14) and
    ([.hosts[].host] | length == (unique | length)) and
    (.grid | length == 8) and
    all(.grid[]; all(.status[]; status)) and
    all(.hosts[]; (.cells | length == 8) and all(.cells[]; .status | status)) and
    (.closers | type == "object" and length > 0) and
    (.expected_states | type == "array") and
    all(.expected_states[]; (.status | IN("present", "missing")) and (.host | type == "string") and (.state | type == "string")) and
    (.denominators.states == (.states | length)) and
    all(.states[]; (.host | type == "string" and length > 0) and (.state | type == "string" and length > 0)) and
    safe_public_strings
' "$input" >/dev/null || {
    printf 'Census schema or public-safety validation failed: %s\n' "$input" >&2
    exit 1
}

mkdir -p "$out"
cp "$input" "$out/census.json"
{
cat <<'HTML'
<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>AIM theory census</title>
<style>
body{max-width:90rem;margin:2rem auto;padding:0 1rem;color:#1b3036;font:1rem/1.5 system-ui,sans-serif}
h1{font:2.2rem Georgia,serif}a{color:#14665b}code{font-size:.85em;overflow-wrap:anywhere}
small,.muted{color:#52676c}.summary{display:flex;flex-wrap:wrap;gap:.7rem;margin:1rem 0}
.summary span,.badge{display:inline-block;padding:.18rem .5rem;border:1px solid #c7d4d2;border-radius:999px;background:#f4f7f6;font-size:.82rem}
section{margin:1.6rem 0}h2{font:1.5rem Georgia,serif;border-bottom:2px solid #14665b;padding-bottom:.35rem}
table{width:100%;border-collapse:collapse;font-size:.88rem}th,td{text-align:left;vertical-align:top;padding:.45rem .5rem;border-bottom:1px solid #dce3e1}
th{background:#edf4f2}td.cellstatus{text-align:center;font-weight:600}
.filled{background:#e2f2e9}.partial{background:#fff8d8}.empty{background:#f7f7f4;color:#8a9a9d}.open{background:#fff0e8}
</style>
</head>
<body>
<h1>AIM theory census</h1>
<p>Every state that AIM partitions is stamped with its cell in the coordinate space of the theory, from the records its host wrote and from nothing else; a coordinate that a host leaves unrecorded is counted as such. The grid shows which host fills which cell. <em>Filled</em>: a state of the host is partitioned on the field of the cell's corner, with an available pair density and basin energies. <em>Partial</em>: the host has states in the cell and none does. <em>Empty</em>: the host has none. A cell that no host fills is open: an open problem of the theory. The definitions are in CONVENTIONS.md section 4.14.</p>
<p><a href="../../../index.html">Rolling Zoo</a> &middot; <a href="census.json">Machine-readable census</a> &middot; <a href="SHA256SUMS">Snapshot checksums</a></p>
HTML
jq -r '
    "<div class=\"summary\"><span>States: \(.denominators.states)</span><span>Registered units: \(.denominators.groups)</span>" +
    "<span>Stamped: \(.denominators.stamped_ok)</span><span>Unreadable: \(.denominators.unreadable)</span>" +
    "<span>No export: \(.denominators.no_export)</span>" +
    "<span>Open cells: \([.grid[] | select(.open)] | length) of \(.grid | length)</span>" +
    "<span>aim build identity <code>\(.aim.identity_sha256 | @html)</code></span><span>Generated \(.generated_utc | @html)</span></div>"
' "$input"
# the grid: the hosts that have states by the eight cells
jq -r '
    . as $c | ($c.hosts | map(select(.n_states > 0))) as $hosts |
    "<section id=\"grid\"><h2>The grid</h2><table><thead><tr><th>Host</th>" +
    ($c.grid | map("<th><code>\(.corner | @html)</code> <code>\(.picture | @html)</code></th>") | join("")) +
    "</tr></thead><tbody>" +
    ($hosts | map(. as $h | "<tr><td>\($h.label | @html)</td>" +
        ($c.grid | map("<td class=\"cellstatus \(.status[$h.host] // "empty")\">\(.status[$h.host] // "empty")</td>") | join("")) + "</tr>") | join("")) +
    "<tr><td>open cell</td>" + ($c.grid | map("<td class=\"cellstatus \(if .open then "open" else "empty" end)\">\(if .open then "open" else "" end)</td>") | join("")) + "</tr>" +
    "</tbody></table>" +
    (($c.hosts | map(select(.n_states == 0) | .label)) as $silent |
        if ($silent | length) > 0 then "<p class=\"muted\">The census holds no state of \($silent | join(", ") | @html); every cell of these hosts is empty.</p>" else "" end) +
    "</section>"
' "$input"
# what a filled cell rests on
jq -r '
    . as $c |
    "<section id=\"evidence\"><h2>What each filled cell rests on</h2>" +
    ([$c.hosts[] | select(.n_states > 0) | . as $h | .cells[] | select(.status == "filled") |
        "<h3>\($h.label | @html): <code>\(.corner | @html)</code> <code>\(.picture | @html)</code></h3><p>\(.n_realised) of \(.n_states) states realise the cell. " +
        "Shown: " + (.realised_by | map("<code>\(.state | @html)</code> (\(.pair_density | @html), partition \(.partition | @html), run matched \(.run_match // "none" | @html))") | join("; ")) + ".</p>"
     ] | join("")) +
    "<p class=\"muted\">A run is matched to its state by a record of the campaign (<em>exact</em>) or by the directory of the case and the coordinates of the stamp (<em>heuristic</em>).</p></section>"
' "$input"
# the states, and what the exports leave unrecorded, with the record that would close it
jq -r '
    . as $c | ($c.hosts | map(select(.n_states > 0))) as $hosts |
    "<section id=\"states\"><h2>States and unrecorded entries</h2><table><thead><tr><th>Count</th>" +
    ($hosts | map("<th>\(.label | @html)</th>") | join("")) + "<th>The record that states it</th></tr></thead><tbody>" +
    ([["States", "n_states"], ["Registered units", "n_groups"], ["Stamped", "n_stamped"], ["No export", "n_no_export"]]
        | map(. as $r | "<tr><td>\($r[0])</td>" + ($hosts | map("<td>\(.[$r[1]])</td>") | join("")) + "<td></td></tr>") | join("")) +
    "<tr><td>Entries unrecorded</td>" + ($hosts | map("<td>\(.unrecorded.total)</td>") | join("")) + "<td></td></tr>" +
    ((["picture","species","pair_density","method","coulomb","gaunt","breit","ssss","finite_nucleus","static_E","static_B","ri_cholesky","qed_vp","qed_se"])
        | map(. as $e | "<tr><td><code>\($e)</code> unrecorded</td>" + ($hosts | map("<td>\(.unrecorded.entries[$e] // 0)</td>") | join("")) +
              "<td>\($c.closers[$e] // "" | @html)</td></tr>") | join("")) +
    "</tbody></table></section>"
' "$input"
# how the hosts were named
jq -r '
    "<section id=\"hosts\"><h2>How the hosts were named</h2><table><thead><tr><th>Host</th><th>By the producer record</th><th>By the path</th><th>By the name</th><th>Producer record</th><th>Named otherwise by the path</th></tr></thead><tbody>" +
    ([.hosts[] | select(.n_states > 0)] | map("<tr><td>\(.label | @html)</td><td>\(.host_basis.producer // 0)</td><td>\(.host_basis.path // 0)</td><td>\(.host_basis.filename // 0)</td>" +
        "<td>\(.producer_check | to_entries | map("\(.key | @html) \(.value)") | join(", "))</td><td>\(.named_otherwise | to_entries | map("\(.key | @html) \(.value)") | join(", "))</td></tr>") | join("")) +
    "</tbody></table></section>"
' "$input"
# the states that were expected
jq -r '
    if (.expected_states | length) == 0 then empty else
        "<section id=\"expected\"><h2>States that the census was asked to hold</h2><table><thead><tr><th>Host</th><th>State</th><th>Status</th><th>Expected pair density</th><th>Stamped</th><th>Note</th></tr></thead><tbody>" +
        (.expected_states | map("<tr><td>\(.host | @html)</td><td><code>\(.state | @html)</code></td><td>\(.status | @html)</td><td><code>\(.expected_pair | @html)</code></td>" +
            "<td>" + (if .status == "present" then "<code>\(.stamped_pair // "none" | @html)</code> (\(if .as_expected then "as expected" else "not as expected" end))" else "" end) + "</td><td>\(.note | @html)</td></tr>") | join("")) +
        "</tbody></table></section>"
    end
' "$input"
cat <<'HTML'
</body>
</html>
HTML
} > "$out/index.html"
(cd "$out" && sha256sum census.json index.html > SHA256SUMS)
