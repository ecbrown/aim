#!/usr/bin/env sh
# Copyright (C) 2026 Eric C. Brown
# SPDX-License-Identifier: MIT

# Build the theory census (CONVENTIONS.md 4.14) from a manifest of exported states: stamp every file with
# `aim inspect --stamp`, one at a time, then write the census document aim.theory-census.v1, the AsciiDoc tables of the
# grid and the page of the rolling Zoo.
#
#   build_theory_census.sh --manifest FILE --out DIR [--aim PATH] [--wrap 'COMMAND PREFIX'] [--cache DIR]
#                          [--expected FILE] [--title TEXT]
#
# The manifest has one state per line, tab separated, '#' lines ignored:
#   host  host_basis  state  set  commit  wfx  aimh5  runs  [group  [run_match]]
# host is a slug of the host (chronusq, dirac, pyscf, ...). host_basis says how the host was named: producer (by a record of
# the file), path (by where the file lay) or filename (by its name); the census reports the three apart and checks the host
# against the producer record. state names the state, set the collection it came from, commit the build of the host that
# wrote the export ('-' if unknown), group the registered unit that holds the state (a test, a case), wfx and aimh5 the
# paths of the host's two exports of the state, runs the comma separated paths of AIM-H5 containers of aim runs of it ('-'
# for none), run_match whether the runs were attached to the state by a record of the campaign (exact) or by the directory of
# the case and the coordinates of the stamp (heuristic, the default). Only the file name and the SHA-256 of a file enter the
# census, never its directory.
# The stamps are cached in DIR/stamps-<identity>.tsv, where the identity is the hash of the hashes of the aim executable and of
# the aim libraries that it loads (the executable of one build can be that of another), so a file is stamped once per build. --wrap is a
# command prefix for the stamping command, for instance a memory cap. --expected lists the states that the census is
# expected to hold: host, state, expected pair density, note (tab separated).
# Output in DIR: census.json, grid.adoc and zoo/ (index.html, census.json, SHA256SUMS).
set -eu

here=$(CDPATH='' cd -- "$(dirname -- "$0")" && pwd)
aim=aim
wrap=
manifest=
out=
cache=
expected=
title='AIM theory census'
while [ "$#" -gt 0 ]; do
    case $1 in
        --aim) aim=$2; shift 2 ;;
        --wrap) wrap=$2; shift 2 ;;
        --manifest) manifest=$2; shift 2 ;;
        --out) out=$2; shift 2 ;;
        --cache) cache=$2; shift 2 ;;
        --expected) expected=$2; shift 2 ;;
        --title) title=$2; shift 2 ;;
        *) printf 'Usage: %s --manifest FILE --out DIR [--aim PATH] [--wrap CMD] [--cache DIR] [--expected FILE] [--title TEXT]\n' "$0" >&2; exit 2 ;;
    esac
done
[ -n "$manifest" ] && [ -n "$out" ] || { printf 'build_theory_census.sh: --manifest and --out are required\n' >&2; exit 2; }
command -v jq >/dev/null 2>&1 || { printf 'build_theory_census.sh: jq is required\n' >&2; exit 2; }
command -v sha256sum >/dev/null 2>&1 || { printf 'build_theory_census.sh: sha256sum is required\n' >&2; exit 2; }
aim_path=$aim
if ! [ -f "$aim_path" ]; then aim_path=$(command -v "$aim" 2>/dev/null || true); fi
[ -n "$aim_path" ] && [ -f "$aim_path" ] || { printf 'build_theory_census.sh: cannot find the aim binary %s\n' "$aim" >&2; exit 2; }
mkdir -p "$out"
[ -n "$cache" ] || cache=$out/cache
mkdir -p "$cache"
tab=$(printf '\t')
# What stamps a file is the aim executable and the shared library that it loads, and the executable of one build can be that of
# another: the identity of the stamping binary is the hash of the hashes of the executable and of every aim library that the
# dynamic linker resolves for it.
aim_libs=
if command -v ldd >/dev/null 2>&1; then
    aim_libs=$(ldd "$aim_path" 2>/dev/null | awk '/=>/ { n = split($3, p, "/"); if (p[n] ~ /^lib.*aim/) print $3 }')
elif command -v otool >/dev/null 2>&1; then
    aim_libs=$(otool -L "$aim_path" 2>/dev/null | awk 'NR > 1 { n = split($1, p, "/"); if (p[n] ~ /^lib.*aim/) print $1 }')
fi
aim_files=$out/.aim_files.tsv
printf '%s\t%s\n' "$(basename -- "$aim_path")" "$(sha256sum "$aim_path" | cut -d ' ' -f 1)" > "$aim_files"
for lib in $aim_libs; do
    [ -f "$lib" ] && printf '%s\t%s\n' "$(basename -- "$lib")" "$(sha256sum "$lib" | cut -d ' ' -f 1)" >> "$aim_files"
done
sort -u "$aim_files" -o "$aim_files"
bin_sha=$(cut -f 2 "$aim_files" | sort | tr -d '\n' | sha256sum | cut -d ' ' -f 1)
stamps=$cache/stamps-$bin_sha.tsv
touch "$stamps"

# 1. every file of the manifest: path, SHA-256, size
paths=$out/.paths.txt
awk -F"$tab" '!/^#/ && NF >= 8 {
    if ($6 != "-") print $6;
    if ($7 != "-") print $7;
    n = split($8, r, ","); for (i = 1; i <= n; i++) if (r[i] != "-" && r[i] != "") print r[i] }' "$manifest" | sort -u > "$paths"
filetable=$out/.filetable.tsv
: > "$filetable"
while IFS= read -r p; do
    [ -f "$p" ] || continue
    printf '%s\t%s\t%s\n' "$p" "$(sha256sum "$p" | cut -d ' ' -f 1)" "$(wc -c < "$p" | tr -d ' ')" >> "$filetable"
done < "$paths"

# 2. stamp each file that this binary has not stamped, one at a time; the key is the format and the SHA-256 of the content
cut -f 1,2 "$filetable" | while IFS="$tab" read -r p sha; do
    ext=${p##*.}
    key=$ext:$sha
    if awk -F"$tab" -v k="$key" '$1 == k { found = 1; exit } END { exit !found }' "$stamps"; then continue; fi
    set +e
    # shellcheck disable=SC2086
    text=$($wrap "$aim_path" inspect --stamp "$p" 2>/dev/null </dev/null)
    rc=$?
    set -e
    cell=$(printf '%s\n' "$text" | sed -n 's/^ *\(THEORY_CELL .*\)$/\1/p' | head -n 1)
    chain=$(printf '%s\n' "$text" | sed -n 's/^ *\(THEORY_CHAIN .*\)$/\1/p' | head -n 1)
    printf '%s\t%s\t%s\t%s\n' "$key" "$rc" "$cell" "$chain" >> "$stamps"
done

# 3. the census document, the AsciiDoc tables and the page of the Zoo
if [ -z "$expected" ] || ! [ -f "$expected" ]; then expected=$out/.expected.tsv; : > "$expected"; fi
cat > "$out/.theory_census.jq" <<'JQ'
# The theory census document (CONVENTIONS.md 4.14), from the text files that tools/build_theory_census.sh writes.
# Named arguments (strings): manifest, filetable, stamps, expected, aim_files (the file contents), bin_sha, title, generated.
#   manifest   host host_basis state set commit wfx aimh5 runs [group [run_match]]   (tab separated; '-' for none; runs comma separated)
#   filetable  path sha256 bytes
#   stamps     key rc THEORY_CELL-line THEORY_CHAIN-line               (key = <wfx|aimh5>:<sha256>)
#   expected   host state expected_pair note
#   aim_files  file sha256                                            (the aim executable and its libraries)

def table($t): $t | split("\n") | map(select(length > 0 and (startswith("#") | not)) | split("\t"));
def kv($line):
    $line | sub("^ *THEORY_(CELL|CHAIN) +"; "") | split(" ") | map(select(length > 0))
    | map((index("=")) as $i | {key: .[0:$i], value: .[$i + 1:]}) | from_entries;
def csv($v): if $v == null or $v == "none" or $v == "" then [] else ($v | split(",")) end;
def cellobj($line):
    kv($line) | {
        corner, picture, terms: csv(.terms),
        species: (.species | split(",") | map(split(":") | {symbol: .[0], mass_me: (.[1] | tonumber? // null), statistics: .[2]})),
        pair_density, time, method, unrecorded: csv(.unrecorded), partition, bie, producer};
def stamp($s):
    if $s == null then {status: "no_stamp"}
    elif $s.rc == "0" and ($s.cell | startswith("THEORY_CELL ")) and ($s.cell | startswith("THEORY_CELL unreadable") | not)
    then {status: "ok", cell: cellobj($s.cell), chain: kv($s.chain)}
    else {status: "unreadable", reason: ($s.cell | sub("^THEORY_CELL unreadable *"; ""))} end;
def base($v): ($v | split(":")[0]);
def counts: group_by(.) | map({key: .[0], value: length}) | from_entries;
def norm: ascii_downcase | gsub("[^a-z0-9]"; "");

# the coordinates that identify a state; two stamps that agree on them describe one state
def core: {corner, picture, species: (.species | map(.symbol)), method};
def coords: {corner, picture, terms, species, pair_density, time, method, unrecorded, producer};
def differs($a; $b): [($a | coords | to_entries[]) as $e | select(($b | coords)[$e.key] != $e.value) | $e.key];

def lattice: [
    {corner: "rho", picture: "nonrel"}, {corner: "rho", picture: "pauli_2c"}, {corner: "rho", picture: "x2c_2c"},
    {corner: "gamma_mc", picture: "nonrel"}, {corner: "gamma_mc", picture: "pauli_2c"}, {corner: "gamma_mc", picture: "x2c_2c"},
    {corner: "j0", picture: "dirac_4c"}, {corner: "gamma_mc_rel", picture: "dirac_4c"}];
def release_hosts: [
    {host: "dirac", label: "DIRAC"}, {host: "chronusq", label: "ChronusQ"}, {host: "openlowdin", label: "openLOWDIN"},
    {host: "bagel", label: "BAGEL"}, {host: "pybertha", label: "PyBERTHA"}, {host: "pyscf", label: "PySCF"},
    {host: "madness", label: "MADNESS"}, {host: "qcmaquis", label: "QCMaquis"}, {host: "elemco", label: "ElemCo.jl"},
    {host: "lsdalton", label: "LSDalton"}, {host: "elk", label: "Elk"}, {host: "quantum-espresso", label: "Quantum ESPRESSO"},
    {host: "cp2k", label: "CP2K"}, {host: "dalton", label: "Dalton"}] | map(. + {in_release_matrix: true});
# the producer record names the host: the normalised name of the producer and the slug of the host
def producer_hosts: {chronusq: "chronusq", dirac: "dirac", pyscf: "pyscf", lsdalton: "lsdalton", dalton: "dalton", madness: "madness",
    bagel: "bagel", openlowdin: "openlowdin", pybertha: "pybertha", qcmaquis: "qcmaquis", elemcojl: "elemco", elemco: "elemco", elk: "elk",
    quantumespresso: "quantum-espresso", cp2k: "cp2k", grasp: "grasp", grasp2018: "grasp"};
def extra_hosts: [{host: "aim", label: "AIM"}, {host: "grasp", label: "GRASP"}, {host: "unattributed", label: "unattributed"}]
    | map(. + {in_release_matrix: false});

# the record that states an entry that an export leaves unrecorded (HOST_SYNC_SPEC.md, "The theory stamp")
def closers: {
    picture: "the orbital structure of the export",
    species: "the electron count; every <Non-BO Quantum Species> entry",
    pair_density: "<AIM Exchange-Correlation Functional Definition>; the rank-two <AIM RDM Coverage Record> of the selected state with its status and the sizes of its active space (active-to-parent map of the RDM basis maps, active electron count; for quantum species the active space of each species); <AIM Pair Density Unavailable>; a Hartree-Fock <Model>",
    method: "<Model>, or the AIM Method of the state catalog",
    coulomb: "<AIM Native Energy Terms> with a two_electron term; <AIM Two-Electron Integral Classes>; <AIM One-Electron Operator>",
    gaunt: "the GT bit of <AIM Two-Electron Integral Classes>; <AIM Native 4C Operator Metadata>",
    breit: "RETARDATION_INCLUDED of <AIM Native 4C Operator Metadata>",
    ssss: "the SS bit of <AIM Two-Electron Integral Classes>",
    finite_nucleus: "<Nuclear Charge Distribution> and <Nuclear Gaussian Exponents>",
    static_E: "an <External Electromagnetic Fields> record, zeros included",
    static_B: "an <External Electromagnetic Fields> record, zeros included, and <London GIAO Flag>",
    ri_cholesky: "<AIM Two-Electron Approximation> when the operator is approximated; no record can state that it is exact",
    qed_vp: "no record exists in AIM-WFX-3.0 or AIM-H5",
    qed_se: "no record exists in AIM-WFX-3.0 or AIM-H5",
    producer: "the second field of <AIM Extended WFX Version> (a host's name; libaim is the converter)"};

# a state realises its cell when aim partitioned it on the field of the corner, the pair density is available, and so are the basin energies
def pair_ok: IN("model", "exact_determinant", "exact_fci", "exact_active_2rdm", "correlated_4c_cumulant", "cc_unrelaxed_pair");
def ran: IN("rho", "j0", "gamma_mc", "gamma_mc_rel");
def reasons($c):
    [ if $c.partition == "unrun" then "unrun" else empty end,
      if $c.partition == "refused" then "run_refused" else empty end,
      if $c.partition == "unrecorded" then "partition_unrecorded" else empty end,
      if ($c.partition | ran) and $c.partition != $c.corner then "partition_not_corner_field" else empty end,
      if (base($c.pair_density) | IN("none", "cc_1rdm_only")) then "pair_density_none" else empty end,
      if base($c.pair_density) == "unrecorded" then "pair_density_unrecorded" else empty end,
      if ($c.partition | ran) and $c.bie != "available" then "bie_not_available" else empty end ];
def run_rank($s): [(if $s.cell.bie == "available" then 0 else 1 end), (if ($s.cell.partition | ran) then 0 else 1 end)];

(table($filetable) | map({key: .[0], value: {sha: .[1], bytes: (.[2] | tonumber)}}) | from_entries) as $FT
| (table($stamps) | map({key: .[0], value: {rc: .[1], cell: (.[2] // ""), chain: (.[3] // "")}}) | from_entries) as $ST
| def finfo($p):
      if $p == "-" or $p == "" or $FT[$p] == null then null
      else {file: ($p | split("/")[-1]), bytes: $FT[$p].bytes, sha256: $FT[$p].sha, key: (($p | split(".")[-1] | ascii_downcase) + ":" + $FT[$p].sha)} end;
  def fstamp($f): if $f == null then null else stamp($ST[$f.key]) + {file: $f.file} end;
  (table($manifest) | map(select(length >= 8)
    | {host: .[0], host_basis: .[1], state: .[2], set: .[3], commit: (if .[4] == "-" then null else .[4] end),
       wfx: finfo(.[5]), aimh5: finfo(.[6]),
       runs: ((.[7] | split(",") | map(finfo(.)) | map(select(. != null)))),
       group: (if (.[8] // "") == "" then .[2] else .[8] end),
       run_match: (if (.[9] // "") == "exact" then "exact" else "heuristic" end)})) as $R
| ($R | map(. as $r
    | fstamp($r.wfx) as $sw | fstamp($r.aimh5) as $sa
    | ([{s: $sw, fmt: "wfx"}, {s: $sa, fmt: "aimh5"}] | map(select(.s != null and .s.status == "ok"))
       | sort_by([(.s.cell.unrecorded | length), (if .s.cell.time == "stationary" then 1 else 0 end), (if .fmt == "aimh5" then 0 else 1 end)])
       | .[0]) as $pick
    | ($pick.s // null) as $e
    | ($r.runs | map(fstamp(.)) | map(select(.status == "ok"))) as $runs_ok
    | (if $e == null then $runs_ok else ($runs_ok | map(select((.cell | core) == ($e.cell | core)))) end) as $match
    | ($match | sort_by(run_rank(.)) | .[0]) as $run
    | ($e // $run) as $p
    | (if $p != null and $p.cell.producer != "unrecorded" then producer_hosts[($p.cell.producer | norm)] else null end) as $ph
    | (if $r.host == "auto" then
         (if $ph != null then {host: $ph, host_basis: "producer"}
          elif $r.host_basis != "-" and $r.host_basis != "" then {host: $r.host_basis, host_basis: "filename"}
          else {host: "unattributed", host_basis: "none"} end)
       elif $ph != null and $ph != $r.host then {host: $ph, host_basis: "producer", named_host: $r.host}
       elif $ph != null then {host: $r.host, host_basis: "producer"}
       else {host: $r.host, host_basis: $r.host_basis} end) as $hb
    | (if $p == null then null
       else $p.cell + {partition: (if $run != null then $run.cell.partition else $e.cell.partition end),
                       bie: (if $run != null then $run.cell.bie else $e.cell.bie end)} end) as $c
    | (if $c == null then null
       else reasons($c) + (if ($r.runs | length) > 0 and ($match | length) == 0 then ["run_unmatched"] else [] end) end) as $why
    | (if $c == null then "outside"
       elif (lattice | any(.corner == $c.corner and .picture == $c.picture)) then ($c.corner + "|" + $c.picture) else "outside" end) as $lc
    | {host: $hb.host, host_basis: $hb.host_basis, named_host: ($hb.named_host // null), state: $r.state, group: $r.group, set: $r.set, commit: $r.commit,
       files: ({} + (if $r.wfx then {wfx: $r.wfx} else {} end) + (if $r.aimh5 then {aimh5: $r.aimh5} else {} end)),
       runs: ($r.runs | length), runs_matching: ($match | length), run_match: (if $run == null then null else $r.run_match end),
       stamp_status: (if $p != null then "ok"
                      elif ([$sw, $sa] | map(select(. != null)) | length) > 0 or ($r.runs | length) > 0 then "unreadable" else "no_export" end),
       stamp_source: (if $e == null then (if $run == null then null else "run" end) else $pick.fmt end),
       cell: $c, chain: (if $p == null then null else $p.chain end), lattice_cell: $lc,
       producer_check: (if $c == null or $c.producer == "unrecorded" then "unrecorded" elif $ph == null then "unmapped" else "agrees" end),
       reasons: $why, realised: ($why != null and ($why | length) == 0 and (base($c.pair_density) | pair_ok)),
       parity: (if $sw != null and $sa != null and $sw.status == "ok" and $sa.status == "ok"
                then (differs($sw.cell; $sa.cell)) as $d | {status: (if ($d | length) == 0 then "equal" else "differs" end), differs: $d,
                     unrecorded_in_wfx_only: ($sw.cell.unrecorded - $sa.cell.unrecorded),
                     unrecorded_in_aimh5_only: ($sa.cell.unrecorded - $sw.cell.unrecorded),
                     unrecorded_in_both: ($sw.cell.unrecorded - ($sw.cell.unrecorded - $sa.cell.unrecorded))}
                else {status: "single_format", differs: []} end),
       run_against_export: (if $run != null and $e != null then differs($run.cell; $e.cell) else null end)})) as $states
| ($states | map(.host) | unique) as $seen
| (release_hosts + extra_hosts) as $known
| ($known + ([$seen[] | select(. as $h | $known | any(.host == $h) | not) | {host: ., label: ., in_release_matrix: false}])) as $hosts
| ($states | map(select(.stamp_status == "ok"))) as $ok
| (table($expected) | map({host: .[0], state: .[1], expected_pair: (.[2] // ""), note: (.[3] // "")}
    | . as $x | ($states | map(select(.host == $x.host and (.state == $x.state or .group == $x.state))) | .[0]) as $f
    | . + (if $f == null then {status: "missing"}
           else {status: "present", stamped_pair: ($f.cell.pair_density // null), stamped_method: ($f.cell.method // null),
                 as_expected: ($f.cell != null and (base($f.cell.pair_density) == base($x.expected_pair)))} end))) as $expected
| {schema: "aim.theory-census.v1", title: $title, generated_utc: $generated,
   aim: {identity_sha256: $bin_sha, files: (table($aim_files) | map({file: .[0], sha256: .[1]}))},
   denominators: {
       states: ($states | length),
       groups: ($states | map(.host + "|" + .group) | unique | length),
       unique_files: ($R | map([.wfx, .aimh5] + .runs | map(select(. != null) | .key)) | flatten | unique | length),
       stamped_ok: ($ok | length),
       unreadable: ($states | map(select(.stamp_status == "unreadable")) | length),
       no_export: ($states | map(select(.stamp_status == "no_export")) | length),
       by_set: ($states | map(.set) | counts),
       by_host: ($states | map(.host) | counts)},
   lattice: (lattice | map(. + {id: (.corner + "|" + .picture)})),
   hosts: ($hosts | map(. as $h
       | ($states | map(select(.host == $h.host))) as $hs
       | ($hs | map(select(.stamp_status == "ok"))) as $hok
       | $h + {
           n_states: ($hs | length), n_groups: ($hs | map(.group) | unique | length), n_stamped: ($hok | length),
           n_no_export: ($hs | map(select(.stamp_status == "no_export")) | length),
           host_basis: ($hs | map(.host_basis) | counts),
           producer_check: ($hok | map(.producer_check) | counts),
           named_otherwise: ($hs | map(select(.named_host != null) | .named_host) | counts),
           host_commits: ($hs | map(.commit // "unrecorded") | counts),
           cells: (lattice | map(. as $l
               | ($hok | map(select(.lattice_cell == ($l.corner + "|" + $l.picture)))) as $in
               | $l + {n_states: ($in | length), n_realised: ($in | map(select(.realised)) | length),
                       status: (if ($in | map(select(.realised)) | length) > 0 then "filled" elif ($in | length) > 0 then "partial" else "empty" end),
                       reasons: ($in | map(select(.realised | not) | .reasons[0] // "none_recorded") | counts),
                       reasons_all: ($in | map(select(.realised | not) | .reasons[]) | counts),
                       realised_by: ($in | map(select(.realised) | {state, group, set, pair_density: .cell.pair_density, partition: .cell.partition,
                                                                     run_match}) | .[0:5]),
                       pair_density: ($in | map(base(.cell.pair_density)) | counts),
                       time: ($in | map(.cell.time) | counts),
                       terms: ($in | map(.cell.terms | join(",") | if . == "" then "none" else . end) | counts),
                       species: ($in | map(.cell.species | map(.symbol) | join("+")) | counts),
                       methods: ($in | map(base(.cell.method)) | counts)})),
           outside_lattice: ($hok | map(select(.lattice_cell == "outside")) | map(.cell.corner + "|" + .cell.picture) | counts),
           unrecorded: {
               states_with_entries: ($hok | map(select((.cell.unrecorded | length) > 0)) | length),
               entries: ($hok | map(.cell.unrecorded[]) | counts),
               total: ($hok | map(.cell.unrecorded | length) | add // 0),
               chain: ($hok | map(.chain | to_entries[] | select(.value == "unrecorded" or (.key == "ops" and (.value | endswith("?"))))
                                  | .key + (if .value == "unrecorded" then "" else "?" end)) | counts)},
           parity: {states: ($hs | map(.parity.status) | counts),
                    differing_coordinates: ($hs | map(.parity.differs[]) | counts),
                    silent_in_wfx_only: ($hs | map((.parity.unrecorded_in_wfx_only // [])[]) | counts),
                    silent_in_aimh5_only: ($hs | map((.parity.unrecorded_in_aimh5_only // [])[]) | counts),
                    silent_in_both: ($hs | map((.parity.unrecorded_in_both // [])[]) | counts)}})),
   grid: (lattice | map(. as $l | {id: ($l.corner + "|" + $l.picture), corner: $l.corner, picture: $l.picture,
          status: ($hosts | map(. as $h | {key: $h.host, value: (($states | map(select(.host == $h.host and .stamp_status == "ok" and .lattice_cell == ($l.corner + "|" + $l.picture)))) as $in
                    | if ($in | map(select(.realised)) | length) > 0 then "filled" elif ($in | length) > 0 then "partial" else "empty" end)}) | from_entries)}
          | . + {open: (.status | to_entries | all(.value != "filled"))})),
   closers: closers,
   expected_states: $expected,
   states: $states}
JQ
cat > "$out/.theory_census_adoc.jq" <<'JQ'
# The AsciiDoc tables of the theory census (CONVENTIONS.md 4.14): the grid of the hosts that have states by the eight cells,
# the states per host, and the entries that the exports leave unrecorded. Input: aim.theory-census.v1.
def mark: if . == "filled" then "F" elif . == "partial" then "P" else "-" end;
def head: "`" + .corner + "` `" + .picture + "`";
def short: if . == "unattributed" then "unattr." else . end;
def weight: ((short | length) / 4 | ceil) as $w | if $w < 1 then 1 else $w end;
. as $c
| ($c.hosts | map(select(.n_states > 0))) as $hosts
| ($c.hosts | map(select(.n_states == 0) | .label)) as $silent
| "// Copyright (C) 2026 Eric C. Brown",
  "// Written by tools/build_theory_census.sh from an aim.theory-census.v1 document; do not edit it by hand.",
  "",
  "[[tbl-theory-census-grid]]",
  ".The theory census of \($c.denominators.states) states in \($c.denominators.groups) registered units, stamped by the aim build whose identity, the SHA-256 of the hashes of its executable and libraries, begins \($c.aim.identity_sha256[0:12]). Each column is a cell, the pair of the corner and the picture. F: the host fills the cell (a state of it is partitioned on the field of the corner, with an available pair density and basin energies). P: the host has states in the cell and none of them fills it. -: the host has no state in the cell. A cell that no host fills is open.",
  "[cols=\"3," + ($c.grid | map("1") | join(",")) + "\",options=\"header\"]",
  "|===",
  ("|Host " + ($c.grid | map("|" + head) | join(" "))),
  ($hosts[] | . as $h | ("|" + ($h.label | short) + " " + ($c.grid | map("|" + ((.status[$h.host]) // "empty" | mark)) | join(" ")))),
  ("|No host fills the cell " + ($c.grid | map("|" + (if .open then "open" else "" end)) | join(" "))),
  "|===",
  "",
  (if ($silent | length) > 0 then "The census holds no state of " + (if ($silent | length) > 1 then ($silent[:-1] | join(", ")) + " or " + $silent[-1] else $silent[0] end) + ". Every cell of these hosts is empty." else empty end),
  "",
  "[[tbl-theory-census-states]]",
  ".The states that each host contributed, and what was read from them.",
  "[cols=\"2,1,1,1,1,2,2\",options=\"header\"]",
  "|===",
  "|Host |States |Units |Stamped |No export |Unrecorded entries |Exports differ",
  ($hosts[] | "|" + (.label | short) + " |" + (.n_states | tostring) + " |" + (.n_groups | tostring) + " |" + (.n_stamped | tostring) + " |" + (.n_no_export | tostring)
      + " |" + (.unrecorded.total | tostring) + " |" + ((.parity.states.differs // 0) | tostring)),
  "|===",
  "",
  "[[tbl-theory-census-unrecorded]]",
  ".The coordinates and terms that the exports of each host leave unrecorded, in states.",
  "[cols=\"2," + ($hosts | map(.label | weight | tostring) | join(",")) + "\",options=\"header\"]",
  "|===",
  ("|Entry " + ($hosts | map("|" + (.label | short)) | join(" "))),
  (["picture", "species", "pair_density", "method", "coulomb", "gaunt", "breit", "ssss", "finite_nucleus", "static_E", "static_B", "ri_cholesky", "qed_vp", "qed_se"][] as $e
     | ("|`" + $e + "` " + ($hosts | map("|" + ((.unrecorded.entries[$e] // 0) | tostring)) | join(" ")))),
  "|==="
JQ
jq -n -f "$out/.theory_census.jq" \
    --rawfile manifest "$manifest" --rawfile filetable "$filetable" --rawfile stamps "$stamps" --rawfile expected "$expected" \
    --arg bin_sha "$bin_sha" --rawfile aim_files "$aim_files" --arg title "$title" --arg generated "$(date -u +%Y-%m-%dT%H:%M:%SZ)" > "$out/census.json"
jq -r -f "$out/.theory_census_adoc.jq" "$out/census.json" > "$out/grid.adoc"
"$here/render_aim_zoo_theory_census.sh" "$out/census.json" "$out/zoo"
rm -f "$paths" "$filetable" "$aim_files" "$out/.expected.tsv" "$out/.theory_census.jq" "$out/.theory_census_adoc.jq"
printf 'census: %s states in %s groups, %s stamped, %s hosts with states\n' \
    "$(jq '.denominators.states' "$out/census.json")" "$(jq '.denominators.groups' "$out/census.json")" \
    "$(jq '.denominators.stamped_ok' "$out/census.json")" "$(jq '[.hosts[] | select(.n_states > 0)] | length' "$out/census.json")"
