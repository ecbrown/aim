#!/usr/bin/env sh
# Copyright (C) 2026 Eric C. Brown
# SPDX-License-Identifier: MIT

# Publish one reviewed case without replacing the release-wide asset snapshot.
set -eu
if [ "$#" -ne 2 ]; then
    printf 'Usage: %s REVIEWED_CASE_DIRECTORY DOWNLOAD_ROOT\n' "$0" >&2
    exit 2
fi
source_root=$(CDPATH='' cd -- "$1" && pwd)
download_root=$(CDPATH='' cd -- "$2" && pwd)
metadata="$source_root/publication.json"
manifest="$source_root/SHA256SUMS"

jq -e '
    def slug: type == "string" and test("^[a-z0-9][a-z0-9-]*$");
    def commit: type == "string" and test("^[a-f0-9]{40}$");
    def nonempty: type == "string" and length > 0;
    (.host | slug) and (.case_id | slug) and (.title | nonempty) and
    (.scope | nonempty) and (.summary | nonempty) and
    (.host_commit | commit) and (.aim_commit | commit) and .status == "verified" and
    ((.program_notice == null and .program_notice_path == null) or
     ((.program_notice | nonempty) and (.program_notice_path | nonempty))) and
    ((.aliases == null) or ((.aliases | type == "array") and all(.aliases[]; slug))) and
    ((.replaces_case_ids == null) or ((.replaces_case_ids | type == "array") and all(.replaces_case_ids[]; slug))) and
    ((.featured == null) or (.featured | type == "boolean")) and
    ((.featured_rank == null) or (.featured_rank | type == "number")) and
    ((.tags == null) or ((.tags | type == "array") and all(.tags[]; nonempty))) and
    ((.bie_status == null) or (.bie_status | nonempty)) and
    ((.category == null) or (.category | nonempty))
' "$metadata" >/dev/null
host=$(jq -r '.host' "$metadata")
case_id=$(jq -r '.case_id' "$metadata")
thumbnail=$(jq -r '.thumbnail // ""' "$metadata")
viewer=$(jq -r '.viewer // ""' "$metadata")
notice_path=$(jq -r '.program_notice_path // ""' "$metadata")

# Only copy ordinary, explicitly hashed files from the reviewed entry.
set --
while IFS= read -r record; do
    digest=${record%%  *}
    asset=${record#*  }
    case "$digest" in *[!0123456789abcdef]*|'') exit 2 ;; esac
    [ "${#digest}" -eq 64 ] && [ "${#record}" -ge 67 ] || exit 2
    case "$asset" in ./*) asset=${asset#./} ;; esac
    case "$asset" in ''|/*|*[!a-zA-Z0-9._/-]*) exit 2 ;; esac
    case "/$asset/" in *'/../'*|*'/./'*|*'//'*) exit 2 ;; esac
    [ "$asset" != SHA256SUMS ] || exit 2
    [ -f "$source_root/$asset" ] && [ ! -L "$source_root/$asset" ] || exit 2
    set -- "$@" "$asset"
done < "$manifest"
[ "$#" -gt 2 ]
grep -Eq '  (\./)?publication[.]json$' "$manifest"
grep -Eq '  (\./)?index[.]html$' "$manifest"
for feature in "$thumbnail" "$viewer" "$notice_path"; do
    [ -n "$feature" ] || continue
    case "$feature" in /*|*[!a-zA-Z0-9._/-]*) exit 2 ;; esac
    case "/$feature/" in *'/../'*|*'/./'*|*'//'*) exit 2 ;; esac
    awk -v feature="$feature" '{ path=substr($0,67); sub(/^\.\//,"",path); if (path==feature) found=1 }
                              END { exit !found }' "$manifest"
done
if [ -n "$thumbnail" ]; then
    jq -e '.thumbnail_alt | type == "string" and length > 0' "$metadata" >/dev/null
fi
[ -z "$(find "$source_root" -type l -print)" ] || exit 2
(cd "$source_root" && sha256sum -c --strict SHA256SUMS >/dev/null)

rolling="$download_root/zoo/rolling"
mkdir -p "$rolling/$host/$case_id"
lock="$rolling/.publish-case.lock"
mkdir "$lock"
trap 'rm -rf -- "$lock"' 0
trap 'exit 1' HUP INT TERM
staging="$lock/entry"
mkdir "$staging"
for asset do
    mkdir -p "$staging/$(dirname "$asset")"
    cp -p "$source_root/$asset" "$staging/$asset"
done
cp -p "$manifest" "$staging/SHA256SUMS"
(cd "$staging" && sha256sum -c --strict SHA256SUMS >/dev/null)
jq -e --arg host "$host" --arg case_id "$case_id" \
   '.host == $host and .case_id == $case_id and .status == "verified"' \
   "$staging/publication.json" >/dev/null
digest=$(sha256sum "$staging/SHA256SUMS" | cut -d ' ' -f 1)
relative="$host/$case_id/$digest"
destination="$rolling/$relative"
if [ -d "$destination" ]; then
    cmp "$destination/SHA256SUMS" "$staging/SHA256SUMS"
    (cd "$destination" && sha256sum -c --strict SHA256SUMS >/dev/null)
else
    mv "$staging" "$destination"
fi

catalog="$rolling/catalog.json"
if [ -f "$catalog" ]; then
    jq -e '.schema == "aim.rolling-zoo.v1" and (.entries | type == "array")' "$catalog" >/dev/null
    cp "$catalog" "$lock/previous.json"
else
    printf '%s\n' '{"schema":"aim.rolling-zoo.v1","entries":[]}' > "$lock/previous.json"
fi
jq --slurpfile entry "$destination/publication.json" \
   --arg digest "$digest" --arg path "$relative/" --arg published "$(date -u +%Y-%m-%dT%H:%M:%SZ)" '
    if any(.entries[]; .host == $entry[0].host and .case_id == $entry[0].case_id and .manifest_sha256 == $digest)
    then .
    else (([.entries[] | .publication_sequence // 0] | max // 0) + 1) as $sequence |
        .entries += [$entry[0] + {manifest_sha256: $digest, path: $path, published_utc: $published,
                                publication_sequence: $sequence}]
    end | .entries |= sort_by([.host, .case_id, (.publication_sequence // 0), .manifest_sha256])
' "$lock/previous.json" > "$lock/catalog.json"

{
cat <<'HTML'
<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>AIM rolling QC Zoo</title>
<style>
body{max-width:68rem;margin:2.5rem auto;padding:0 1rem;color:#192d35;font:1rem/1.55 system-ui,sans-serif}
h1{font:2.4rem Georgia,serif}a{color:#126055}p{margin:.4rem 0}code{overflow-wrap:anywhere;font-size:.85em}
.program-navigation{margin:1.2rem 0 1.4rem;padding:1rem 1.15rem;border:2px solid #126055;border-radius:9px;background:#f1f7f5}
.program-navigation h2{font-size:1.25rem;margin:0 0 .65rem}
.program-navigation ul{display:flex;flex-wrap:wrap;gap:.55rem;list-style:none;margin:0;padding:0}
.program-navigation a{display:flex;flex-direction:column;min-width:8rem;padding:.55rem .75rem;border:1px solid #b4cdc7;border-radius:7px;background:#fff;text-decoration:none}
.program-navigation a:hover{border-color:#126055;background:#e8f3f0}
.program-count{color:#46665e;font-size:.8rem}
.zoo-controls{margin:1rem 0 1.6rem;padding:.9rem 1.05rem;border:1px solid #c9d7d5;border-radius:9px;background:#f7faf9;display:flex;flex-direction:column;gap:.65rem}
.zoo-search-row{display:flex;flex-wrap:wrap;gap:.65rem;align-items:center}
.zoo-search-row input{flex:1 1 16rem;padding:.5rem .7rem;border:1px solid #8ca8a2;border-radius:6px;font:inherit}
.zoo-chips{display:flex;flex-wrap:wrap;gap:.4rem}
.zoo-chip{padding:.28rem .65rem;border:1px solid #9ab9b2;border-radius:999px;background:#fff;color:#19443d;font:inherit;font-size:.85rem;cursor:pointer}
.zoo-chip[aria-pressed="true"]{background:#126055;border-color:#126055;color:#fff;font-weight:600}
.zoo-chip:focus-visible{outline:3px solid #d88b35;outline-offset:2px}
.zoo-status{color:#46665e;font-size:.86rem}
.inventory-banner{margin:.9rem 0;padding:.75rem .95rem;border:1px solid #9ab9b2;border-left:4px solid #126055;border-radius:7px;background:#f1f7f5}
.inventory-banner p{margin:.2rem 0}
.inv-chips{display:flex;flex-wrap:wrap;gap:.35rem;margin-top:.35rem}
.inv-chip{display:inline-block;padding:.12rem .5rem;border:1px solid #b4cdc7;border-radius:999px;background:#fff;font-size:.8rem}
.inv-PASS{background:#e2f2e9;border-color:#9ac8ab}.inv-FAIL,.inv-TIMEOUT,.inv-REFUSED{background:#fff0e8;border-color:#e1b393}
.featured-section{margin:1rem 0 1.4rem;padding:.9rem 1rem 1.05rem;border:1px solid #9ab9b2;border-radius:9px;background:#f4faf8}
.featured-section h3.featured-heading{margin:0 0 .65rem;font:1.15rem Georgia,serif;color:#126055}
.featured-grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(18rem,1fr));gap:.85rem}
.featured-grid .case-card{border:1px solid #b4cdc7;border-radius:8px;background:#fff;padding:.85rem .95rem}
.program-section{margin:2rem 0;scroll-margin-top:1rem}
.program-heading{display:flex;align-items:baseline;justify-content:space-between;gap:1rem;border-bottom:2px solid #126055;padding:.15rem 0 .55rem}
.program-heading h2{font:1.75rem Georgia,serif;margin:0}
.program-heading .program-count{font-size:.9rem}
.program-notice{margin:.9rem 0;padding:.65rem .85rem;background:#fff8eb;border:1px solid #dbbd83;border-radius:6px;color:#513c19}
.case-card{border-bottom:1px solid #c9d7d5;padding:1rem 0 1.25rem}
.case-card[hidden],.program-section[hidden],.featured-section[hidden]{display:none}
.case-card h3{font-size:1.12rem;margin:0 0 .45rem}
.case-card img{display:block;width:min(100%,240px);height:auto;margin:.8rem 0;border:1px solid #e0e0db}
.entry-viewer{margin:1rem 0 .65rem}
.entry-viewer a{display:inline-flex;align-items:center;gap:.55rem;padding:.72rem 1rem;border-radius:7px;background:#126055;color:#fff;text-decoration:none;font-weight:700;box-shadow:0 2px 5px #173c3526}
.entry-viewer a:hover{background:#0d4c44}
.entry-viewer a:focus-visible{outline:3px solid #d88b35;outline-offset:3px}
.viewer-tag,.featured-tag{display:inline-block;margin-left:.4rem;padding:.12rem .45rem;border:1px solid #9ab9b2;border-radius:999px;color:#315c54;font-size:.72rem;font-weight:700;vertical-align:middle}
.featured-tag{border-color:#c9903d;background:#fff6e6;color:#7a4d0e}
.entry-embed{margin:.65rem 0 1rem;border:1px solid #c9d7d5;border-radius:8px;background:#f7faf9}
.entry-embed summary{padding:.7rem .85rem;color:#126055;font-weight:700;cursor:pointer}
.entry-embed iframe{display:block;width:100%;height:760px;border:0;border-top:1px solid #c9d7d5;background:#fff}
.entry-embed p{padding:0 .85rem .65rem}
@media (max-width: 34rem){body{margin:1.25rem auto}h1{font-size:2rem}.entry-viewer a{width:100%;justify-content:center}}
@media (max-width: 34rem){.entry-embed iframe{height:720px}}
</style>
</head>
<body>
<h1>AIM rolling QC Zoo</h1>
<p>Browse individually verified cases by QC program. The program links below show the current case count; each case gives its exact scope, revisions, result files, and SHA-256 manifest. Earlier case revisions and interactive viewers remain linked with their cases. Full program qualification follows its own release campaign.</p>
<p><a href="catalog.json">Machine-readable catalog</a> · <a href="SHA256SUMS">Catalog checksums</a> · <a href="../../latest/zoo/aim/tests/">Release test Zoo</a> · <a href="../../">AIM downloads</a>
HTML
if [ -f "$rolling/test-inventory/index.html" ]; then
    printf ' · <a href="test-inventory/index.html">Configured QC test inventory</a>'
fi
if [ -f "$rolling/theory-census/index.html" ]; then
    printf ' · <a href="theory-census/index.html">Theory census</a>'
fi
printf '</p>\n'
cat > "$lock/render-index.jq" <<'JQ'
def program_label($host):
    if $host == "bagel" then "BAGEL"
    elif $host == "chronusq" then "ChronusQ"
    elif $host == "cp2k" then "CP2K"
    elif $host == "dalton" then "Dalton"
    elif $host == "dirac" then "DIRAC"
    elif $host == "elemco" then "ElemCo.jl"
    elif $host == "elk" then "Elk"
    elif $host == "lsdalton" then "LSDalton"
    elif $host == "madness" then "MADNESS"
    elif $host == "openlowdin" then "openLOWDIN"
    elif $host == "pybertha" then "PyBERTHA"
    elif $host == "pyscf" then "PySCF"
    elif $host == "qcmaquis" then "QCMaquis"
    elif $host == "quantum-espresso" then "Quantum ESPRESSO"
    else ($host | gsub("-"; " ") | ascii_upcase)
    end;

def case_record:
    sort_by([(.publication_sequence // 0), .manifest_sha256]) as $versions |
    {host: $versions[-1].host, case_id: $versions[-1].case_id,
     latest: $versions[-1], versions: $versions, folded_revisions: []};

def fold_aliases($program):
    (reduce $program[] as $rec ({};
        reduce (((($rec.latest.aliases // []) + ($rec.latest.replaces_case_ids // [])) | unique)[]) as $old (.;
            if $old != $rec.case_id and (.[$old] == null) then .[$old] = $rec.case_id else . end
        )
    )) as $alias_to_target |
    ($program | map({key: .case_id, value: .}) | from_entries) as $by_id |
    ($program | map(select(($alias_to_target[.case_id] == null) or ($by_id[$alias_to_target[.case_id]] == null)))) |
    map(. as $rec |
        ([ $program[] | select($alias_to_target[.case_id] == $rec.case_id) | .versions[] ] |
         sort_by([(.publication_sequence // 0), .manifest_sha256])) as $extra |
        .folded_revisions = $extra
    );

def case_tags($case):
    (([$case.case_id, $case.title, $case.scope, $case.summary, ($case.category // "")] | join(" ")) | ascii_downcase) as $text |
    (([($case.tags // [])[] | ascii_downcase]) +
     (if ($case.featured // false) then ["featured"] else [] end) +
     (if ($case.viewer // "" | length) > 0 then ["3d-scene"] else [] end) +
     (if ($case.bie_status == "verified") or ($text | test("\\bbie\\b.*(verified|closure|passed|energy)")) then ["bie-verified"] else [] end) +
     (if ($text | test("4c-|4c |dcb|dcg|dirac-coulomb|relativistic|spinor")) then ["4c-relativistic"] else [] end) +
     (if ($text | test("\\bneo\\b|neoss|multicomponent|quantum nuclei|hdp|hd\\+")) then ["multicomponent-neo"] else [] end) +
     (if ($case.bie_status == "refused" or $case.bie_status == "unavailable") or ($text | test("refus|unavailable|active-only|scoped|withheld|ks-dft|b3lyp|pbe|cholesky|\\bri\\b|x2c|nonstationary")) then ["refused-scoped"] else [] end) +
     (if ($text | test("topolog|population|basin|natural orbital|density")) then ["topology-populations"] else [] end)) | unique;

def inventory_banner($host; $inventory):
    ([$inventory[0]?.programs[]? | select(.host == $host)][0]) as $prog |
    if $prog == null then "" else
        ($prog.tests | group_by(.native.status) |
         map("<span class=\"inv-chip inv-\(.[0].native.status | @html)\">\(.[0].native.status | @html): \(length)</span>") |
         join("")) as $chips |
        "<aside class=\"inventory-banner\" aria-label=\"\(program_label($host) | @html) configured test inventory summary\">" +
        "<p><strong>Configured native test inventory:</strong> \($prog.configured_count) selectors (snapshot <code>\($inventory[0].snapshot_utc | @html)</code>) · <a href=\"test-inventory/index.html#\($host | @html)\">Browse full \(program_label($host) | @html) inventory</a></p>" +
        "<div class=\"inv-chips\">\($chips)</div></aside>"
    end;

def program_notices($program):
    [$program[].versions[] | select(.program_notice != null and .program_notice_path != null)] |
    group_by(.program_notice) | map(sort_by(.publication_sequence // 0)[-1]) |
    map("<aside class=\"program-notice\"><p>\(.program_notice | @html) <a href=\"\((.path + .program_notice_path) | @html)\">Correction details</a></p></aside>") | join("");

def case_article($record):
    $record.latest as $case |
    case_tags($case) as $tags |
    (([$case.host, $case.case_id, $case.title, $case.scope, $case.summary, $case.host_commit, $case.aim_commit] + $tags) | map(. // "") | join(" ") | ascii_downcase) as $search |
    ((($record.versions[0:-1] // []) + ($record.folded_revisions // [])) | sort_by([(.publication_sequence // 0), .manifest_sha256]) | reverse) as $earlier |
    "<article class=\"case-card\" id=\"case-\($case.host | @html)-\($case.case_id | @html)\" data-host=\"\($case.host | @html)\" data-tags=\"\($tags | join(" ") | @html)\" data-search=\"\($search | @html)\"><h3><a href=\"\($case.path | @html)index.html\">\($case.title | @html)</a>" +
    (if ($case.featured // false) then "<span class=\"featured-tag\">Featured</span>" else "" end) +
    (if ($case.viewer // "" | length) > 0 then "<span class=\"viewer-tag\">3D scene</span>" else "" end) + "</h3>" +
    (if ($case.viewer // "" | length) > 0 then "<p class=\"entry-viewer\"><a href=\"\(($case.path + $case.viewer) | @html)\" aria-label=\"Open the interactive 3D scene for \($case.title | @html)\">Open interactive 3D view <span aria-hidden=\"true\">&#8599;</span></a></p>" +
       "<details class=\"entry-embed\"><summary>Rotate the 3D scene here</summary><iframe title=\"Interactive 3D scene for \($case.title | @html)\" data-src=\"\((($case.path + $case.viewer) + "?embed=1") | @html)\" loading=\"lazy\"></iframe><p><a href=\"\(($case.path + $case.viewer) | @html)\">Open the full-page 3D viewer</a></p></details>" else "" end) +
    (if ($case.thumbnail // "" | length) > 0 then "<a href=\"\(($case.path + ($case.viewer // "index.html")) | @html)\"><img src=\"\(($case.path + $case.thumbnail) | @html)\" alt=\"\($case.thumbnail_alt | @html)\"></a>" else "" end) +
    "<p>\($case.scope | @html)</p><p>\($case.summary | @html)</p>" +
    "<p>Host <code>\($case.host_commit | @html)</code> · AIM <code>\($case.aim_commit | @html)</code> · <a href=\"\($case.path | @html)SHA256SUMS\">Entry manifest</a></p>" +
    (if ($earlier | length) > 0 then "<details><summary>Earlier revisions (\($earlier | length))</summary><ul>" +
         ($earlier | map("<li><a href=\"\(.path | @html)index.html\">\(.case_id | @html) · \(.manifest_sha256[0:12] | @html)</a></li>") | join("")) + "</ul></details>" else "" end) + "</article>";

([.entries | group_by([.host, .case_id])[] | case_record] | group_by(.host) | map(fold_aliases(.))) as $programs |
"<nav class=\"program-navigation\" aria-label=\"QC program navigation\"><h2>Browse by QC program</h2><ul>" +
($programs | map(
    . as $program |
    ($program[0].host) as $host |
    ($program | length) as $count |
    "<li><a href=\"#\($host | @html)\"><strong>\(program_label($host) | @html)</strong><span class=\"program-count\">\($count) \(if $count == 1 then "case" else "cases" end)</span></a></li>"
  ) | join("")) +
"</ul></nav>" +
"<section class=\"zoo-controls\" aria-label=\"Filter and search Zoo cases\">" +
"<div class=\"zoo-search-row\"><label for=\"zoo-search\">Search</label><input id=\"zoo-search\" type=\"search\" placeholder=\"Filter by molecule, method, basis, slug, or commit...\">" +
"<span id=\"zoo-visible\" class=\"zoo-status\" aria-live=\"polite\"></span></div>" +
"<div class=\"zoo-chips\" role=\"group\" aria-label=\"Case category filters\">" +
"<button type=\"button\" class=\"zoo-chip\" data-filter=\"all\" aria-pressed=\"true\">All</button>" +
"<button type=\"button\" class=\"zoo-chip\" data-filter=\"featured\" aria-pressed=\"false\">Featured</button>" +
"<button type=\"button\" class=\"zoo-chip\" data-filter=\"bie-verified\" aria-pressed=\"false\">BIE verified</button>" +
"<button type=\"button\" class=\"zoo-chip\" data-filter=\"topology-populations\" aria-pressed=\"false\">Topology/Populations</button>" +
"<button type=\"button\" class=\"zoo-chip\" data-filter=\"4c-relativistic\" aria-pressed=\"false\">4c Relativistic</button>" +
"<button type=\"button\" class=\"zoo-chip\" data-filter=\"multicomponent-neo\" aria-pressed=\"false\">Multicomponent/NEO</button>" +
"<button type=\"button\" class=\"zoo-chip\" data-filter=\"refused-scoped\" aria-pressed=\"false\">Refused/Scoped</button>" +
"<button type=\"button\" class=\"zoo-chip\" data-filter=\"3d-scene\" aria-pressed=\"false\">3D Scene</button>" +
"</div></section><main>" +
($programs | map(
    . as $program |
    ($program[0].host) as $host |
    ($program | length) as $count |
    ($program | map(select(.latest.featured == true)) | sort_by([(.latest.featured_rank // 9999), .case_id])) as $featured |
    ($program | map(select((.latest.featured // false) != true)) | sort_by([.case_id])) as $rest |
    "<section class=\"program-section\" id=\"\($host | @html)\" aria-labelledby=\"program-heading-\($host | @html)\"><header class=\"program-heading\"><h2 id=\"program-heading-\($host | @html)\">\(program_label($host) | @html)</h2><span class=\"program-count\">\($count) \(if $count == 1 then "case" else "cases" end)</span></header>" +
    inventory_banner($host; $inventory) +
    program_notices($program) +
    (if ($featured | length) > 0 then "<div class=\"featured-section\"><h3 class=\"featured-heading\">Featured showcase</h3><div class=\"featured-grid\">" + ($featured | map(case_article(.)) | join("")) + "</div></div>" else "" end) +
    ($rest | map(case_article(.)) | join("")) + "</section>"
  ) | join("")) +
"</main>"
JQ
if [ -f "$rolling/test-inventory/inventory.json" ]; then
    jq -r --slurpfile inventory "$rolling/test-inventory/inventory.json" -f "$lock/render-index.jq" "$lock/catalog.json"
else
    jq -r --argjson inventory '[]' -f "$lock/render-index.jq" "$lock/catalog.json"
fi
cat <<'HTML'
<script>
const searchInput = document.getElementById("zoo-search");
const visibleStatus = document.getElementById("zoo-visible");
const chipButtons = [...document.querySelectorAll(".zoo-chip")];
const cards = [...document.querySelectorAll(".case-card")];
const sections = [...document.querySelectorAll(".program-section")];
let activeFilter = "all";
function applyZooFilter() {
  const query = (searchInput?.value || "").trim().toLowerCase();
  let shown = 0;
  for (const card of cards) {
    const tags = (card.dataset.tags || "").split(/\s+/).filter(Boolean);
    const matchesTag = activeFilter === "all" || tags.includes(activeFilter);
    const matchesQuery = !query || (card.dataset.search || "").includes(query);
    const show = matchesTag && matchesQuery;
    card.hidden = !show;
    if (show) shown++;
  }
  for (const section of sections) {
    const featuredBox = section.querySelector(".featured-section");
    if (featuredBox) featuredBox.hidden = !featuredBox.querySelector(".case-card:not([hidden])");
    section.hidden = !section.querySelector(".case-card:not([hidden])");
  }
  if (visibleStatus) visibleStatus.textContent = `${shown} of ${cards.length} cases shown`;
}
for (const button of chipButtons) {
  button.addEventListener("click", () => {
    activeFilter = button.dataset.filter || "all";
    for (const other of chipButtons) other.setAttribute("aria-pressed", String(other === button));
    applyZooFilter();
  });
}
if (searchInput) searchInput.addEventListener("input", applyZooFilter);
applyZooFilter();
document.querySelectorAll(".entry-embed").forEach((details) => {
  details.addEventListener("toggle", () => {
    if (!details.open) return;
    const frame = details.querySelector("iframe[data-src]");
    if (!frame) return;
    frame.addEventListener("load", () => {
      const resize = () => {
        try {
          const documentHeight = frame.contentDocument?.documentElement?.scrollHeight || 0;
          const nextHeight = Math.max(720, Math.min(1100, documentHeight));
          if (Math.abs(parseFloat(frame.style.height || "0") - nextHeight) > 2) frame.style.height = `${nextHeight}px`;
        } catch { /* Keep the responsive fallback height if the viewer is served cross-origin. */ }
      };
      resize();
      try {
        const ResizeObserverType = frame.contentWindow?.ResizeObserver;
        if (ResizeObserverType) new ResizeObserverType(resize).observe(frame.contentDocument.documentElement);
        else frame.contentWindow?.addEventListener("resize", resize);
      } catch { /* Keep the responsive fallback height if the viewer is served cross-origin. */ }
    });
    frame.src = frame.dataset.src;
    frame.removeAttribute("data-src");
  });
});
</script>
HTML
printf '%s\n' '</body>' '</html>'
} > "$lock/index.html"
(cd "$lock" && sha256sum catalog.json index.html > SHA256SUMS)
mv "$lock/catalog.json" "$catalog"
mv "$lock/index.html" "$rolling/index.html"
mv "$lock/SHA256SUMS" "$rolling/SHA256SUMS"
printf 'zoo/rolling/%s/\n' "$relative"
