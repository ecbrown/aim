#!/bin/sh
# Copyright (C) 2026 Eric C. Brown
# SPDX-License-Identifier: MIT

# The theory census (CONVENTIONS.md 4.14): a census of fixtures, its document, its tables, its Zoo page and its publication.
#   test_theory_census.sh AIM_BINARY SOURCE_DIR SCRATCH_DIR
# Exit status 77 when jq, sha256sum or the HDF5 build of aim is missing.
set -eu
if [ "$#" -ne 3 ]; then
    printf 'Usage: %s AIM_BINARY SOURCE_DIR SCRATCH_DIR\n' "$0" >&2
    exit 2
fi
aim=$1
src=$2
scratch=$3
tools=$src/tools
data=$src/tests/data
for t in jq sha256sum; do
    command -v "$t" >/dev/null 2>&1 || { printf 'SKIP: %s is not installed\n' "$t"; exit 77; }
done
rm -rf "$scratch"
mkdir -p "$scratch"
fail=0
check() { # description, jq filter on census.json
    if jq -e "$2" "$census" >/dev/null 2>&1; then :; else
        printf 'FAIL: %s\n' "$1" >&2
        fail=1
    fi
}

# a stamp needs HDF5: without it the CLI says so and the census has nothing to build
probe=$("$aim" inspect --stamp "$data/h2o_rhf_631gs.wfx" 2>/dev/null || true)
case $probe in
    *"unreadable reason=no_hdf5"*) printf 'SKIP: this build of aim has no HDF5\n'; exit 77 ;;
    *THEORY_CELL*) ;;
    *) printf 'FAIL: aim inspect --stamp printed no THEORY_CELL line\n' >&2; exit 1 ;;
esac

# a run of the NEO fixture: the stamp of its container says what aim partitioned it on
"$aim" run "$data/hdp_mc_species.wfx" --aimh5 "$scratch/hdp.aimh5" --bie off --cpus 2 -q >/dev/null 2>&1 || true
[ -f "$scratch/hdp.aimh5" ] || { printf 'FAIL: aim run wrote no container for the NEO fixture\n' >&2; exit 1; }

# the NEO fixture with a label and the record of the active space of the electrons and of each species (HOST_SYNC_SPEC.md): the
# full CI of every space, which is what the stamp of a state with quantum species needs to call it exact_fci
{
    cat "$data/hdp_mc_species.wfx"
    printf '<Model>\n NEO-FCI\n</Model>\n<AIM Species Active Spaces>\n'
    for rec in "electron 2" "H 1" "D 1"; do
        set -- $rec
        printf '<AIM Species Active Space Record>\n<AIM Species Symbol>\n %s\n</AIM Species Symbol>\n' "$1"
        printf '<AIM Species Orbitals>\n %s\n</AIM Species Orbitals>\n<AIM Species Active Orbitals>\n %s\n</AIM Species Active Orbitals>\n' "$2" "$2"
        printf '<AIM Species Particles>\n 1\n</AIM Species Particles>\n<AIM Species Active Particles>\n 1\n</AIM Species Active Particles>\n'
        printf '</AIM Species Active Space Record>\n'
    done
    printf '</AIM Species Active Spaces>\n'
} > "$scratch/hdp_full.wfx"

manifest=$scratch/manifest.tsv
{
    printf '# host\tbasis\tstate\tset\tcommit\twfx\taimh5\truns\tgroup\trun_match\n'
    printf 'chronusq\tproducer\th2o_4c\tfixture\t-\t%s\t-\t-\th2o_4c\n' "$data/h2o_4c_dcb_sto3g.wfx"
    printf 'chronusq\tproducer\tks_b3lyp\tfixture\t-\t%s\t-\t-\tks_b3lyp\n' "$data/ks_rb3lyp_h2o_sto3g.wfx"
    printf 'grasp\tpath\tu91p\tfixture\t-\t%s\t-\t-\tu91p\n' "$data/fci_u91p_dcb_fullmatrix.wfx"
    printf 'pyscf\tpath\tnah\tfixture\t-\t%s\t-\t-\tnah\n' "$data/nah_ecp_pyscf.wfx"
    printf 'auto\t-\th2o_bare\tfixture\t-\t%s\t-\t-\th2o_bare\n' "$data/h2o_rhf_631gs.wfx"
    printf 'aim\tpath\thdp\tfixture\t-\t%s\t-\t%s\thdp\texact\n' "$data/hdp_mc_species.wfx" "$scratch/hdp.aimh5"
    printf 'chronusq\tproducer\tghost\tfixture\t-\t-\t-\t-\tghost\n'
    printf 'chronusq\tproducer\tccsd\tfixture\t-\t%s\t-\t-\tccsd\n' "$data/cc_rhf_h2_631g_ccsd_pair.wfx"
    printf 'aim\tpath\thdp_full\tfixture\t-\t%s\t-\t-\thdp_full\n' "$scratch/hdp_full.wfx"
} > "$manifest"
expected=$scratch/expected.tsv
{
    printf 'chronusq\tu91p\texact_fci\tthe full CI of the basis\n'
    printf 'chronusq\tno_such_state\texact_fci\ta state that is not in the manifest\n'
    printf 'aim\thdp\texact_fci\ta NEO state\n'
    printf 'aim\thdp_full\texact_fci\ta NEO state with the record of the active space of every species\n'
} > "$expected"

out=$scratch/out
sh "$tools/build_theory_census.sh" --manifest "$manifest" --expected "$expected" --out "$out" --cache "$scratch/cache" --aim "$aim" >/dev/null
census=$out/census.json
[ -f "$census" ] && [ -f "$out/grid.adoc" ] && [ -f "$out/zoo/index.html" ] && [ -f "$out/zoo/SHA256SUMS" ] || { printf 'FAIL: the census output is incomplete\n' >&2; exit 1; }

check "the schema" '.schema == "aim.theory-census.v1"'
check "nine manifest rows, one without an export" '.denominators.states == 9 and .denominators.no_export == 1 and .denominators.stamped_ok == 8'
check "every host of the release matrix has a row" '([.hosts[] | select(.in_release_matrix)] | length) == 14'
check "eight cells per host and eight in the grid" '(.grid | length) == 8 and all(.hosts[]; (.cells | length) == 8)'
check "the producer record outranks the path" '(.states[] | select(.state == "u91p")) as $s | $s.host == "chronusq" and $s.named_host == "grasp" and $s.host_basis == "producer"'
check "the true full CI is exact_fci" '(.states[] | select(.state == "u91p")) | .cell.pair_density == "exact_fci" and .cell.method == "FCI:CASSCF"'
check "a file with no producer and no name is unattributed" '(.states[] | select(.state == "h2o_bare")) | .host == "unattributed" and .host_basis == "none"'
check "a path-named host that the record does not contradict keeps the path" '(.states[] | select(.state == "nah")) | .host == "pyscf" and .host_basis == "producer"'
check "the NEO state is in gamma_mc but aim partitioned it on rho" '(.states[] | select(.state == "hdp")) | .cell.corner == "gamma_mc" and .cell.partition == "rho" and (.reasons | index("partition_not_corner_field")) != null and (.realised | not)'
check "the NEO state makes its cell partial for aim" '(.grid[] | select(.id == "gamma_mc|nonrel")) | .status.aim == "partial" and .open'
check "gamma_mc_rel is open" '(.grid[] | select(.id == "gamma_mc_rel|dirac_4c")) | .open'
check "a stamp alone never fills a cell" 'all(.states[] | select(.cell != null and .cell.partition == "unrun"); .realised | not)'
check "the unrecorded entries are counted per host and coordinate" '(.hosts[] | select(.host == "chronusq") | .unrecorded.entries.qed_vp) == 4'
check "the record that closes an entry is named" '(.closers.qed_vp | length) > 0 and (.closers.pair_density | length) > 0'
check "an expected state that is present, and as expected" '(.expected_states[] | select(.state == "u91p")) | .status == "present" and .as_expected'
check "an expected state that is missing" '(.expected_states[] | select(.state == "no_such_state")) | .status == "missing"'
check "an expected NEO full CI is not stamped exact_fci" '(.expected_states[] | select(.state == "hdp")) | .status == "present" and (.as_expected | not)'
check "a NEO state with the record of every space is the full CI" '(.states[] | select(.state == "hdp_full")) | .cell.pair_density == "exact_fci:species_mixed" and .cell.method == "FCI:NEO-FCI" and .cell.corner == "gamma_mc"'
check "and is the NEO full CI that was expected" '(.expected_states[] | select(.state == "hdp_full")) | .status == "present" and .as_expected'
check "the coupled-cluster pair is a class that a cell can rest on" '(.states[] | select(.state == "ccsd")) | .cell.pair_density == "cc_unrelaxed_pair:cc_lambda" and ((.reasons | index("pair_density_none")) == null) and ((.reasons | index("pair_density_unrecorded")) == null)'
check "no state names a directory" 'all(.states[]; ([.files[]?.file] | all(.[]; (contains("/") | not))))'
for f in "$census" "$out/grid.adoc" "$out/zoo/index.html"; do
    if grep -q -e "$scratch" -e "$src" "$f"; then
        printf 'FAIL: %s holds a path of this machine\n' "$f" >&2
        fail=1
    fi
done
grep -q '^\[\[tbl-theory-census-grid\]\]' "$out/grid.adoc" || { printf 'FAIL: grid.adoc has no grid table\n' >&2; fail=1; }
grep -q 'ChronusQ' "$out/grid.adoc" || { printf 'FAIL: grid.adoc does not name ChronusQ\n' >&2; fail=1; }
(cd "$out/zoo" && sha256sum -c SHA256SUMS >/dev/null 2>&1) || { printf 'FAIL: the Zoo page does not match its checksums\n' >&2; fail=1; }

# a second build stamps nothing new, and writes the same document apart from its time
set -- "$scratch/cache"/stamps-*.tsv
stamps_file=$1
before=$(wc -l < "$stamps_file")
sh "$tools/build_theory_census.sh" --manifest "$manifest" --expected "$expected" --out "$scratch/out2" --cache "$scratch/cache" --aim "$aim" >/dev/null
after=$(wc -l < "$stamps_file")
[ "$before" = "$after" ] || { printf 'FAIL: a second build stamped %s new files\n' "$((after - before))" >&2; fail=1; }
a=$(jq -S 'del(.generated_utc)' "$out/census.json" | sha256sum)
b=$(jq -S 'del(.generated_utc)' "$scratch/out2/census.json" | sha256sum)
[ "$a" = "$b" ] || { printf 'FAIL: two builds of one manifest differ\n' >&2; fail=1; }

# the Zoo: an immutable revision, a stable pointer, and a second publication that changes nothing
root=$scratch/download
mkdir -p "$root/zoo/rolling"
rev1=$(sh "$tools/publish_aim_zoo_theory_census.sh" "$census" "$root")
rev2=$(sh "$tools/publish_aim_zoo_theory_census.sh" "$census" "$root")
[ "$rev1" = "$rev2" ] || { printf 'FAIL: a second publication made another revision\n' >&2; fail=1; }
[ -f "$root/zoo/rolling/${rev1#zoo/rolling/}index.html" ] || { printf 'FAIL: the revision has no page\n' >&2; fail=1; }
jq -e '.schema == "aim.zoo.theory-census.latest.v1"' "$root/zoo/rolling/theory-census/latest.json" >/dev/null || { printf 'FAIL: latest.json\n' >&2; fail=1; }

# a manifest row that names a file that is not there is a state with no export, and a census with no manifest is refused
if sh "$tools/build_theory_census.sh" --out "$scratch/none" >/dev/null 2>&1; then
    printf 'FAIL: the builder ran without a manifest\n' >&2
    fail=1
fi
[ "$fail" = 0 ] || exit 1
printf 'PASS: the theory census builds from stamps, names its hosts by the record, and says what is open\n'
