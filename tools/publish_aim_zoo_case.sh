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
     ((.program_notice | nonempty) and (.program_notice_path | nonempty)))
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
body{max-width:55rem;margin:2.5rem auto;padding:0 1rem;color:#192d35;font:1rem/1.55 system-ui,sans-serif}
h1{font:2.4rem Georgia,serif}a{color:#126055}p{margin:.4rem 0}code{overflow-wrap:anywhere;font-size:.85em}
.program-navigation{margin:1.2rem 0 2rem;padding:1rem 1.15rem;border:2px solid #126055;border-radius:9px;background:#f1f7f5}
.program-navigation h2{font-size:1.25rem;margin:0 0 .65rem}
.program-navigation ul{display:flex;flex-wrap:wrap;gap:.55rem;list-style:none;margin:0;padding:0}
.program-navigation a{display:flex;flex-direction:column;min-width:8rem;padding:.55rem .75rem;border:1px solid #b4cdc7;border-radius:7px;background:#fff;text-decoration:none}
.program-navigation a:hover{border-color:#126055;background:#e8f3f0}
.program-count{color:#46665e;font-size:.8rem}
.program-section{margin:2rem 0;scroll-margin-top:1rem}
.program-heading{display:flex;align-items:baseline;justify-content:space-between;gap:1rem;border-bottom:2px solid #126055;padding:.15rem 0 .55rem}
.program-heading h2{font:1.75rem Georgia,serif;margin:0}
.program-heading .program-count{font-size:.9rem}
.program-notice{margin:.9rem 0;padding:.65rem .85rem;background:#fff8eb;border:1px solid #dbbd83;border-radius:6px;color:#513c19}
.case-card{border-bottom:1px solid #c9d7d5;padding:1rem 0 1.25rem}
.case-card h3{font-size:1.12rem;margin:0 0 .45rem}
.case-card img{display:block;width:min(100%,240px);height:auto;margin:.8rem 0;border:1px solid #e0e0db}
.entry-viewer{margin:1rem 0 .65rem}
.entry-viewer a{display:inline-flex;align-items:center;gap:.55rem;padding:.72rem 1rem;border-radius:7px;background:#126055;color:#fff;text-decoration:none;font-weight:700;box-shadow:0 2px 5px #173c3526}
.entry-viewer a:hover{background:#0d4c44}
.entry-viewer a:focus-visible{outline:3px solid #d88b35;outline-offset:3px}
.viewer-tag{display:inline-block;margin-left:.45rem;padding:.12rem .45rem;border:1px solid #9ab9b2;border-radius:999px;color:#315c54;font-size:.72rem;font-weight:700;vertical-align:middle}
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
     latest: $versions[-1], versions: $versions};

def program_notices($program):
    [$program[].versions[] | select(.program_notice != null and .program_notice_path != null)] |
    group_by(.program_notice) | map(sort_by(.publication_sequence // 0)[-1]) |
    map("<aside class=\"program-notice\"><p>\(.program_notice | @html) <a href=\"\((.path + .program_notice_path) | @html)\">Correction details</a></p></aside>") | join("");

def case_article($record):
    $record.latest as $case |
    "<article class=\"case-card\" id=\"case-\($case.host | @html)-\($case.case_id | @html)\"><h3><a href=\"\($case.path | @html)index.html\">\($case.title | @html)</a>" +
    (if ($case.viewer // "" | length) > 0 then "<span class=\"viewer-tag\">3D scene</span>" else "" end) + "</h3>" +
    (if ($case.viewer // "" | length) > 0 then "<p class=\"entry-viewer\"><a href=\"\(($case.path + $case.viewer) | @html)\" aria-label=\"Open the interactive 3D scene for \($case.title | @html)\">Open interactive 3D view <span aria-hidden=\"true\">&#8599;</span></a></p>" +
       "<details class=\"entry-embed\"><summary>Rotate the 3D scene here</summary><iframe title=\"Interactive 3D scene for \($case.title | @html)\" data-src=\"\((($case.path + $case.viewer) + "?embed=1") | @html)\" loading=\"lazy\"></iframe><p><a href=\"\(($case.path + $case.viewer) | @html)\">Open the full-page 3D viewer</a></p></details>" else "" end) +
    (if ($case.thumbnail // "" | length) > 0 then "<a href=\"\(($case.path + ($case.viewer // "index.html")) | @html)\"><img src=\"\(($case.path + $case.thumbnail) | @html)\" alt=\"\($case.thumbnail_alt | @html)\"></a>" else "" end) +
    "<p>\($case.scope | @html)</p><p>\($case.summary | @html)</p>" +
    "<p>Host <code>\($case.host_commit | @html)</code> · AIM <code>\($case.aim_commit | @html)</code> · <a href=\"\($case.path | @html)SHA256SUMS\">Entry manifest</a></p>" +
    (if ($record.versions | length) > 1 then "<details><summary>Earlier revisions</summary><ul>" +
         ($record.versions[0:-1] | reverse | map("<li><a href=\"\(.path | @html)index.html\">\(.manifest_sha256[0:12] | @html)</a></li>") | join("")) + "</ul></details>" else "" end) + "</article>";

([.entries | group_by([.host, .case_id])[] | case_record] | sort_by([.host, .case_id])) as $cases |
($cases | group_by(.host)) as $programs |
"<nav class=\"program-navigation\" aria-label=\"QC program navigation\"><h2>Browse by QC program</h2><ul>" +
($programs | map(
    . as $program |
    ($program[0].host) as $host |
    ($program | length) as $count |
    "<li><a href=\"#\($host | @html)\"><strong>\(program_label($host) | @html)</strong><span class=\"program-count\">\($count) \(if $count == 1 then "case" else "cases" end)</span></a></li>"
  ) | join("")) +
"</ul></nav><main>" +
($programs | map(
    . as $program |
    ($program[0].host) as $host |
    ($program | length) as $count |
    "<section class=\"program-section\" id=\"\($host | @html)\" aria-labelledby=\"program-heading-\($host | @html)\"><header class=\"program-heading\"><h2 id=\"program-heading-\($host | @html)\">\(program_label($host) | @html)</h2><span class=\"program-count\">\($count) \(if $count == 1 then "case" else "cases" end)</span></header>" +
    program_notices($program) +
    ($program | map(case_article(.)) | join("")) + "</section>"
  ) | join("")) +
"</main>"
JQ
jq -r -f "$lock/render-index.jq" "$lock/catalog.json"
cat <<'HTML'
<script>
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
