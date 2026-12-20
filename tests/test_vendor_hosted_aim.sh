#!/bin/sh
# test_vendor_hosted_aim.sh -- tools/vendor_hosted_aim.sh vendors a current bundle and refuses a stale or modified one
# Copyright (C) 2026 Eric C. Brown
# SPDX-License-Identifier: MIT
#
#   test_vendor_hosted_aim.sh SOURCE_DIR BUILD_DIR
#
# Everything happens below BUILD_DIR/vendor_test.<pid>: the bundle of the build is copied out of it, never into a
# host tree. Run it under sh, and under "bash --posix" and "zsh --emulate sh" to check the script's portability.

set -u

if [ $# -ne 2 ]; then
    printf 'usage: %s SOURCE_DIR BUILD_DIR\n' "$0" >&2
    exit 2
fi
src=$1
build=$2
sh_cmd=${AIM_TEST_SH:-sh}   # the shell that runs the tool: sh, or "bash --posix", or "zsh --emulate sh"
tool=$src/tools/vendor_hosted_aim.sh
hosted=$build/hosted
stamp=$hosted/aim_bundle_inputs.txt
[ -f "$tool" ] && [ -f "$hosted/aim.c" ] && [ -f "$hosted/aim.h" ] || {
    printf 'FAIL: need %s and a built bundle in %s\n' "$tool" "$hosted" >&2
    exit 1
}

work=$build/vendor_test.$$
mkdir -p -- "$work" || exit 1
cleanup() {
    case $work in
        "$build"/vendor_test.*) rm -rf -- "$work" ;;
    esac
}
trap cleanup EXIT
trap 'exit 129' HUP
trap 'exit 130' INT
trap 'exit 143' TERM

failures=0
fail() {
    printf 'FAIL: %s\n' "$*" >&2
    failures=$((failures + 1))
}

# run LABEL EXPECTED_STATUS COMMAND...: the command's status must be EXPECTED_STATUS; its output is in $work/out
run() {
    label=$1
    want=$2
    shift 2
    "$@" > "$work/out" 2>&1
    got=$?
    if [ "$got" -ne "$want" ]; then
        fail "$label: exit status $got, expected $want"
        sed 's/^/    /' "$work/out" >&2
        return 1
    fi
    return 0
}

says() {
    grep -F -q -- "$2" "$work/out" || fail "$1: the output does not say \"$2\""
}

vendor() { $sh_cmd "$tool" --build-dir "$build" --source-dir "$src" "$@"; }

# the hexadecimal sha256 of a file
digest() {
    if command -v sha256sum >/dev/null 2>&1; then set -- $(sha256sum "$1")
    elif command -v shasum >/dev/null 2>&1; then set -- $(shasum -a 256 "$1")
    else set -- $(cmake -E sha256sum "$1")
    fi
    printf '%s\n' "$1"
}

# ---- 1. a current bundle is vendored: files, manifest, and the manifest verifies ----
dest=$work/host/src/aim
if run "vendor a current bundle" 0 vendor "$dest"; then
    cmp -s "$hosted/aim.h" "$dest/aim.h" || fail "aim.h is not the bundle's"
    cmp -s "$hosted/aim.c" "$dest/aim.c" || fail "aim.c is not the bundle's"
    cmp -s "$src/LICENSE" "$dest/aim.LICENSE" || fail "aim.LICENSE is not the license text of aim"
    [ -f "$dest/aim.manifest" ] || fail "no aim.manifest"
    [ ! -e "$dest/LICENSE" ] || fail "the license text was written as LICENSE, which a host tree has already"
    for name in aim.c aim.h aim.LICENSE; do
        want=$(digest "$dest/$name")
        grep -q -- "^$want  $name\$" "$dest/aim.manifest" || fail "the manifest has no line '$want  $name'"
    done
    grep -q '^aim_version=[0-9][0-9.]*$' "$dest/aim.manifest" || fail "the manifest names no aim_version"
    grep -E -q '^aim_int_model=(ILP64|LP64)$' "$dest/aim.manifest" || fail "the manifest names no integer model"
    for left in "$dest"/.aim_vendor.*; do
        [ ! -e "$left" ] || fail "a temporary file was left in the destination: $left"
    done
    run "verify the vendored copy" 0 $sh_cmd "$tool" --verify "$dest"
    says "verify the vendored copy" "as vendored"
fi

# The manifest's integer model must describe the default encoded in aim.h.
if [ -f "$dest/aim.manifest" ]; then
    cp -- "$dest/aim.manifest" "$work/aim.manifest.keep"
    declared_model=$(sed -n 's/^aim_int_model=//p' "$dest/aim.manifest" | sed -n 1p)
    if [ "$declared_model" = ILP64 ]; then other_model=LP64; else other_model=ILP64; fi
    sed "s/^aim_int_model=$declared_model$/aim_int_model=$other_model/" "$work/aim.manifest.keep" > "$dest/aim.manifest"
    run "verify a mismatched integer model" 2 $sh_cmd "$tool" --verify "$dest" &&
        says "verify a mismatched integer model" "defaults to $declared_model"
    sed '/^aim_int_model=/d' "$work/aim.manifest.keep" > "$dest/aim.manifest"
    run "verify a missing integer model" 2 $sh_cmd "$tool" --verify "$dest" &&
        says "verify a missing integer model" "names no aim_int_model"
    cp -- "$work/aim.manifest.keep" "$dest/aim.manifest"
    run "verify the restored integer model" 0 $sh_cmd "$tool" --verify "$dest"

    cp -- "$dest/aim.h" "$work/aim.h.keep"
    old_h_digest=$(digest "$dest/aim.h")
    sed '/#  define AIM_DEFAULT_INT_BITS 64/d' "$dest/aim.h" > "$work/aim.h.no-model"
    mv -- "$work/aim.h.no-model" "$dest/aim.h"
    new_h_digest=$(digest "$dest/aim.h")
    sed "s/^$old_h_digest  aim.h\$/$new_h_digest  aim.h/" "$dest/aim.manifest" > "$work/aim.manifest.no-header-model"
    mv -- "$work/aim.manifest.no-header-model" "$dest/aim.manifest"
    run "verify a header without integer-width declarations" 2 $sh_cmd "$tool" --verify "$dest" &&
        says "verify a header without integer-width declarations" "no complete AIM_DEFAULT_INT_BITS declaration"
    cp -- "$work/aim.h.keep" "$dest/aim.h"
    cp -- "$work/aim.manifest.keep" "$dest/aim.manifest"
    run "verify the restored header model" 0 $sh_cmd "$tool" --verify "$dest"
fi

# A failed stage must leave the prior bundle and its manifest intact.
mkdir -p -- "$work/fail-cp-bin"
cp_dest=$work/copy-failure/aim
mkdir -p -- "$cp_dest"
cp -- "$dest/aim.h" "$dest/aim.c" "$dest/aim.LICENSE" "$dest/aim.manifest" "$cp_dest/"
printf '\n/* older but internally consistent hosted source */\n' >> "$cp_dest/aim.c"
old_c_digest=$(digest "$dest/aim.c")
new_c_digest=$(digest "$cp_dest/aim.c")
sed "s/^$old_c_digest  aim.c\$/$new_c_digest  aim.c/" "$cp_dest/aim.manifest" > "$work/manifest.old-c"
mv -- "$work/manifest.old-c" "$cp_dest/aim.manifest"
cp -- "$cp_dest/aim.c" "$work/aim.c.old-valid"
cp -- "$cp_dest/aim.manifest" "$work/aim.manifest.old-valid"
run "verify the prior copy-failure fixture" 0 $sh_cmd "$tool" --verify "$cp_dest"
real_cp=$(command -v cp)
cat > "$work/fail-cp-bin/cp" <<'EOF'
#!/bin/sh
for arg do
    if [ "$arg" = "$AIM_FAIL_CP_SOURCE" ]; then exit 97; fi
done
exec "$AIM_TEST_REAL_CP" "$@"
EOF
chmod +x "$work/fail-cp-bin/cp"
vendor_fail_cp() {
    AIM_FAIL_CP_SOURCE="$hosted/aim.c" AIM_TEST_REAL_CP="$real_cp" PATH="$work/fail-cp-bin:$PATH" \
        $sh_cmd "$tool" --build-dir "$build" --source-dir "$src" "$cp_dest"
}
run "a failed aim.c stage" 1 vendor_fail_cp && says "a failed aim.c stage" "cannot stage aim.c"
cmp -s "$cp_dest/aim.c" "$work/aim.c.old-valid" || fail "failed staging changed the prior aim.c"
cmp -s "$cp_dest/aim.manifest" "$work/aim.manifest.old-valid" || fail "failed staging changed the prior manifest"
run "verify after failed staging" 0 $sh_cmd "$tool" --verify "$cp_dest"

# If publication fails after one file moved, no manifest may certify the mixed directory.
printf '\n/* older hosted header */\n' >> "$dest/aim.h"
printf '\n/* older hosted source */\n' >> "$dest/aim.c"
real_mv=$(command -v mv)
mkdir -p -- "$work/fail-mv-bin"
cat > "$work/fail-mv-bin/mv" <<'EOF'
#!/bin/sh
last=
for arg do last=$arg; done
if [ "$last" = "$AIM_FAIL_MV_DEST" ]; then exit 98; fi
exec "$AIM_TEST_REAL_MV" "$@"
EOF
chmod +x "$work/fail-mv-bin/mv"
vendor_fail_mv() {
    AIM_FAIL_MV_DEST="$dest/aim.c" AIM_TEST_REAL_MV="$real_mv" PATH="$work/fail-mv-bin:$PATH" \
        $sh_cmd "$tool" --build-dir "$build" --source-dir "$src" "$dest"
}
run "a failed partial publication" 1 vendor_fail_mv && says "a failed partial publication" "cannot publish aim.c"
[ ! -e "$dest/aim.manifest" ] || fail "a manifest certifies a partial hosted bundle"
cmp -s "$hosted/aim.h" "$dest/aim.h" || fail "the first staged file was not published"
cmp -s "$hosted/aim.c" "$dest/aim.c" && fail "the failed second file was published"
run "verify refuses a partial publication" 2 $sh_cmd "$tool" --verify "$dest" &&
    says "verify refuses a partial publication" "aim.manifest does not exist"
run "restore after partial publication" 0 vendor "$dest"
run "verify the restored bundle" 0 $sh_cmd "$tool" --verify "$dest"

# ---- 2. vendoring again changes nothing ----
run "vendor again" 0 vendor "$dest" && says "vendor again" "unchanged"
run "--check of the current bundle" 0 vendor --check && says "--check" "is current"

# ---- 3. a vendored copy that differs from its manifest is refused by --verify ----
cp "$dest/aim.c" "$work/aim.c.keep"
printf '\n/* edited by hand */\n' >> "$dest/aim.c"
run "verify an edited aim.c" 2 $sh_cmd "$tool" --verify "$dest" && says "verify an edited aim.c" "aim.c"
cp "$work/aim.c.keep" "$dest/aim.c"
run "verify the restored copy" 0 $sh_cmd "$tool" --verify "$dest"
rm -f "$dest/aim.LICENSE"
run "verify without the license text" 2 $sh_cmd "$tool" --verify "$dest" && says "verify without the license text" "aim.LICENSE"
run "vendor restores the license text" 0 vendor "$dest" && says "vendor restores the license text" "updated"
rm -f "$dest/aim.manifest"
run "verify without a manifest" 2 $sh_cmd "$tool" --verify "$dest" && says "verify without a manifest" "aim.manifest"
run "vendor writes the manifest again" 0 vendor "$dest"

# ---- 4. a bundle that is stale relative to its sources is refused, and nothing is copied ----
# a scratch source tree holds exactly the files that the generator read, taken from the stamp
if [ -f "$stamp" ]; then
    scratch=$work/src
    mkdir -p -- "$scratch"
    n_inputs=0
    while read -r kind digest name; do
        case $kind in
            input)
                mkdir -p -- "$scratch/$(dirname -- "$name")"
                cp -- "$src/$name" "$scratch/$name"
                n_inputs=$((n_inputs + 1))
                ;;
        esac
    done < "$stamp"
    [ "$n_inputs" -gt 20 ] || fail "the stamp lists only $n_inputs input files"
    stale() { $sh_cmd "$tool" --build-dir "$build" --source-dir "$scratch" "$@"; }

    run "a scratch tree equal to the sources is current" 0 stale --check

    printf '\n' >> "$scratch/src/aim_ctx.c"
    run "a module that changed" 2 stale "$work/should_not_exist" && {
        says "a module that changed" "stale"
        says "a module that changed" "src/aim_ctx.c changed"
        says "a module that changed" "aim_hosted_bundle"
    }
    [ ! -e "$work/should_not_exist" ] || fail "a stale bundle was copied"
    cp -- "$src/src/aim_ctx.c" "$scratch/src/aim_ctx.c"

    printf '\n' >> "$scratch/include/aim/export.h"
    run "a public header that changed" 2 stale --check && says "a public header that changed" "include/aim/export.h changed"
    cp -- "$src/include/aim/export.h" "$scratch/include/aim/export.h"

    sed 's/src\/aim_fci.c/src\/aim_audit_fixture.c/' "$scratch/CMakeLists.txt" > "$work/CMakeLists.changed"
    mv -- "$work/CMakeLists.changed" "$scratch/CMakeLists.txt"
    run "hosted module selection changed" 2 stale --check && {
        says "hosted module selection changed" "CMakeLists.txt changed"
        says "hosted module selection changed" "aim_hosted_bundle"
    }
    cp -- "$src/CMakeLists.txt" "$scratch/CMakeLists.txt"

    mv -- "$scratch/src/aim_ctx.c" "$work/aim_ctx.c.moved"
    run "a module that is missing" 2 stale --check && says "a module that is missing" "src/aim_ctx.c is missing"
    mv -- "$work/aim_ctx.c.moved" "$scratch/src/aim_ctx.c"

    printf '/* a header added after the bundle */\n' > "$scratch/include/aim/zz_added.h"
    run "a public header that was added" 2 stale --check && says "a public header that was added" "zz_added.h"
    rm -f -- "$scratch/include/aim/zz_added.h"

    printf 'changed\n' > "$scratch/LICENSE"
    run "a license text that changed" 2 stale --check && says "a license text that changed" "LICENSE changed"
    cp -- "$src/LICENSE" "$scratch/LICENSE"

    run "restored scratch tree is current again" 0 stale --check

    # touching a source changes no content, so it does not make the bundle stale (the check reads files, not times)
    touch "$scratch/src/aim_ctx.c"
    run "a touched but unchanged source" 0 stale --check

    nested_dest=$work/nested-source/vendor
    run "vendor from a non-checkout nested source" 0 stale "$nested_dest"
    grep -q '^aim_source_commit=unknown$' "$nested_dest/aim.manifest" || fail "nested source inherited an ancestor Git commit"
    grep -q '^aim_source_tree=unknown$' "$nested_dest/aim.manifest" || fail "nested source inherited an ancestor Git state"
else
    fail "the build has no $stamp: rebuild the target aim_hosted_bundle"
fi

# ---- 5. a bundle that was modified after it was generated, or has no stamp ----
mkdir -p -- "$work/b2/hosted" "$work/b3/hosted"
cp -- "$hosted/aim.h" "$work/b2/hosted/aim.h"
cp -- "$hosted/aim.c" "$work/b2/hosted/aim.c"
[ -f "$stamp" ] && cp -- "$stamp" "$work/b2/hosted/aim_bundle_inputs.txt"
printf '/* edited */\n' >> "$work/b2/hosted/aim.c"
run "an aim.c edited after generation" 2 $sh_cmd "$tool" --build-dir "$work/b2" --source-dir "$src" --check &&
    says "an aim.c edited after generation" "aim.c in"
cp -- "$hosted/aim.h" "$work/b3/hosted/aim.h"
cp -- "$hosted/aim.c" "$work/b3/hosted/aim.c"
run "a bundle without a stamp" 2 $sh_cmd "$tool" --build-dir "$work/b3" --source-dir "$src" --check &&
    says "a bundle without a stamp" "aim_bundle_inputs.txt"

# ---- 6. usage ----
run "no destination" 1 vendor
run "an unknown option" 1 vendor --nosuchoption "$work/x"
run "two destinations" 1 vendor "$work/x" "$work/y"
run "a build directory that does not exist" 1 $sh_cmd "$tool" --build-dir "$work/nosuchbuild" --source-dir "$src" "$work/x"
[ ! -e "$work/x" ] || fail "a destination was created for a failed request"
run "--help" 0 $sh_cmd "$tool" --help
says "--help" "vendor_hosted_aim.sh"

if [ "$failures" -ne 0 ]; then
    printf '%d check(s) failed\n' "$failures" >&2
    exit 1
fi
printf 'PASS: vendor_hosted_aim.sh verifies bundle bytes and ABI metadata, rejects stale sources, and never certifies a partial publication.\n'
