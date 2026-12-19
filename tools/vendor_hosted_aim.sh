#!/bin/sh
# vendor_hosted_aim.sh -- vendor the hosted aim bundle into a host program's source tree
# Copyright (C) 2026 Eric C. Brown
# SPDX-License-Identifier: MIT
#
#   vendor_hosted_aim.sh [--build-dir DIR] [--source-dir DIR] DEST_DIR
#       copy hosted/aim.h and hosted/aim.c of an aim build, the MIT license text of aim, and a manifest into DEST_DIR
#   vendor_hosted_aim.sh --check [--build-dir DIR] [--source-dir DIR]
#       only check that the bundle of the build is current with its sources
#   vendor_hosted_aim.sh --verify DEST_DIR
#       check a vendored copy against its manifest
#
# Every host takes the same path: the files in DEST_DIR are
#   aim.h  aim.c   the bundle, byte for byte
#   aim.LICENSE    LICENSE of aim (MIT); it is not called LICENSE, which a host tree already has
#   aim.manifest   the aim version, the integer model, the source commit, and the sha256 of the three files above
#
# The bundle is refused, with exit status 2 and nothing copied, when it is stale: the build directory holds the list of
# files that tools/bundle_hosted_aim.cmake read, with their sha256 (hosted/aim_bundle_inputs.txt), and the bundle is
# stale when the digest of any of them differs from the digest in the list, when one is missing, when a public header
# has been added, or when aim.h or aim.c is not what the generator wrote. The cure is to rebuild the target
# aim_hosted_bundle. The check reads the files; it does not trust modification times.
#
# --build-dir defaults to AIM_BUILD_DIR, else build-dev or build below the tree this script is in; --source-dir defaults
# to the tree the build was configured from (CMAKE_HOME_DIRECTORY of its CMakeCache.txt), else to the tree this script is
# in. Exit status: 0 done, 1 usage or environment error, 2 refused.
#
# POSIX sh only. Needs one of sha256sum, shasum, cmake or openssl for the digests.

set -eu

PROG=vendor_hosted_aim.sh

usage() {
    sed -n '2,/^# POSIX sh only/p' "$0" | sed 's/^# \{0,1\}//' >&2
    exit "${1:-1}"
}

die() {
    printf '%s: %s\n' "$PROG" "$*" >&2
    exit 1
}

refuse() {
    printf '%s: refused: %s\n' "$PROG" "$*" >&2
    exit 2
}

# the sha256 of the file $1, in hexadecimal
sha256_of() {
    if command -v sha256sum >/dev/null 2>&1; then set -- $(sha256sum "$1")
    elif command -v shasum >/dev/null 2>&1; then set -- $(shasum -a 256 "$1")
    elif command -v cmake >/dev/null 2>&1; then set -- $(cmake -E sha256sum "$1")
    elif command -v openssl >/dev/null 2>&1; then set -- $(openssl dgst -sha256 -r "$1")
    else die "no sha256sum, shasum, cmake or openssl to compute digests with"
    fi
    printf '%s\n' "$1"
}

physical_dir() {
    (CDPATH= cd -P -- "$1" 2>/dev/null && pwd -P)
}

# the value of one AIM_VERSION_* macro of the header $1 (an integer; 0 when the header has none)
header_part() {
    v=$(sed -n "s/^#define AIM_VERSION_$2[ 	][ 	]*\([0-9][0-9]*\).*/\1/p" "$1" | sed -n 1p)
    printf '%s\n' "${v:-0}"
}

# major.minor.patch, with .tweak when it is not 0, of the header $1
header_version() {
    v="$(header_part "$1" MAJOR).$(header_part "$1" MINOR).$(header_part "$1" PATCH)"
    t=$(header_part "$1" TWEAK)
    if [ "$t" != 0 ]; then v="$v.$t"; fi
    printf '%s\n' "$v"
}

# a missing digest tool is an environment error now, not a mismatch later (the digests are taken in subshells)
sha256_of "$0" >/dev/null

mode=vendor
build=${AIM_BUILD_DIR:-}
src=
dest=
while [ $# -gt 0 ]; do
    case $1 in
        --build-dir) [ $# -ge 2 ] || usage 1; build=$2; shift 2 ;;
        --build-dir=*) build=${1#--build-dir=}; shift ;;
        --source-dir) [ $# -ge 2 ] || usage 1; src=$2; shift 2 ;;
        --source-dir=*) src=${1#--source-dir=}; shift ;;
        --check) mode=check; shift ;;
        --verify) mode=verify; shift ;;
        -h|--help) usage 0 ;;
        --) shift; break ;;
        -*) printf '%s: unknown option %s\n' "$PROG" "$1" >&2; usage 1 ;;
        *) [ -z "$dest" ] || usage 1; dest=$1; shift ;;
    esac
done
if [ $# -gt 0 ]; then
    [ -z "$dest" ] && [ $# -eq 1 ] || usage 1
    dest=$1
fi

if [ "$mode" = vendor ] && [ -z "$dest" ]; then usage 1; fi

# ---- --verify: a vendored copy against its manifest ----
if [ "$mode" = verify ]; then
    [ -n "$dest" ] || usage 1
    manifest=$dest/aim.manifest
    [ -f "$manifest" ] || refuse "$manifest does not exist; this directory was not vendored by $PROG"
    declared_version=
    seen=
    bad=
    while IFS= read -r line; do
        case $line in
            ''|'#'*) ;;
            aim_version=*) declared_version=${line#aim_version=} ;;
            *=*) ;;
            *)
                set -- $line
                [ $# -eq 2 ] || continue
                want=$1
                name=$2
                seen="$seen $name"
                if [ ! -f "$dest/$name" ]; then
                    bad="$bad $name(missing)"
                elif [ "$(sha256_of "$dest/$name")" != "$want" ]; then
                    bad="$bad $name"
                fi
                ;;
        esac
    done < "$manifest"
    for name in aim.c aim.h aim.LICENSE; do
        case " $seen " in *" $name "*) ;; *) bad="$bad $name(not listed)" ;; esac
    done
    [ -z "$bad" ] || refuse "differs from $manifest:$bad"
    [ -n "$declared_version" ] || refuse "$manifest names no aim_version"
    actual_version=$(header_version "$dest/aim.h")
    [ "$declared_version" = "$actual_version" ] ||
        refuse "$manifest says aim $declared_version but $dest/aim.h is aim $actual_version"
    printf '%s: %s is aim %s as vendored\n' "$PROG" "$dest" "$declared_version"
    exit 0
fi

# ---- the build, its source tree, and the stamp of the generator ----
script_dir=$(physical_dir "$(dirname -- "$0")") || die "cannot find the directory of $0"
script_tree=$(dirname -- "$script_dir")
if [ -z "$build" ]; then
    for candidate in "$script_tree/build-dev" "$script_tree/build"; do
        if [ -f "$candidate/hosted/aim.c" ]; then build=$candidate; break; fi
    done
fi
[ -n "$build" ] || die "no build directory: pass --build-dir (an aim build with hosted/aim.c and hosted/aim.h)"
build=$(physical_dir "$build") || die "no build directory $build"
if [ -z "$src" ]; then
    home=
    if [ -f "$build/CMakeCache.txt" ]; then
        home=$(sed -n 's/^CMAKE_HOME_DIRECTORY:INTERNAL=//p' "$build/CMakeCache.txt" | sed -n 1p)
    fi
    if [ -n "$home" ] && [ -d "$home" ]; then src=$home; else src=$script_tree; fi
fi
src=$(physical_dir "$src") || die "no source directory $src"
hosted=$build/hosted
stamp=$hosted/aim_bundle_inputs.txt
[ -f "$hosted/aim.c" ] && [ -f "$hosted/aim.h" ] ||
    refuse "$hosted has no aim.c and aim.h: build the target aim_hosted_bundle"
[ -f "$stamp" ] ||
    refuse "$stamp does not exist: this bundle was generated before the stamp was written; rebuild the target aim_hosted_bundle"

# ---- is the bundle current with its sources? ----
version=
int_model=
inputs=
stale=
n_stale=0
add_stale() {
    n_stale=$((n_stale + 1))
    if [ "$n_stale" -le 8 ]; then stale="$stale
  $1"; fi
}
while read -r kind digest name; do
    case $kind in
        ''|'#'*) ;;
        format) [ "$digest" = 1 ] || refuse "$stamp has format $digest; this script reads format 1" ;;
        version) version=$digest ;;
        int_model) int_model=$digest ;;
        output)
            have=$(sha256_of "$hosted/$name")
            [ "$have" = "$digest" ] || add_stale "$name in $hosted was modified after it was generated"
            ;;
        input)
            inputs="$inputs
$name"
            if [ ! -f "$src/$name" ]; then
                add_stale "$name is missing from $src"
            else
                have=$(sha256_of "$src/$name")
                [ "$have" = "$digest" ] || add_stale "$name changed after the bundle was generated"
            fi
            ;;
        *) ;;
    esac
done < "$stamp"
[ -n "$version" ] && [ -n "$int_model" ] || refuse "$stamp names no version or integer model"
for header in "$src"/include/aim.h "$src"/include/aim/*.h; do
    [ -f "$header" ] || continue
    rel=${header#"$src"/}
    case "
$inputs
" in
        *"
$rel
"*) ;;
        *) add_stale "$rel is a public header that the bundle was not generated from" ;;
    esac
done
if [ "$n_stale" -gt 0 ]; then
    [ "$n_stale" -le 8 ] || stale="$stale
  ... and $((n_stale - 8)) more"
    refuse "the bundle in $hosted is stale:$stale
rebuild it with: cmake --build $build --target aim_hosted_bundle"
fi
if [ "$mode" = check ]; then
    printf '%s: the bundle in %s is current (aim %s, %s)\n' "$PROG" "$hosted" "$version" "$int_model"
    exit 0
fi

# ---- copy ----
[ -n "$dest" ] || usage 1
mkdir -p -- "$dest" || die "cannot create $dest"
dest=$(physical_dir "$dest") || die "no destination directory $dest"
license=$src/LICENSE
[ -f "$license" ] || refuse "$license does not exist: the MIT license text must travel with the bundle"
header_ver=$(header_version "$hosted/aim.h")
[ "$header_ver" = "$version" ] || refuse "hosted/aim.h is aim $header_ver but the stamp says $version"

tmp=$dest/.aim_vendor.$$
trap 'rm -f -- "$tmp".*' EXIT
trap 'exit 129' HUP
trap 'exit 130' INT
trap 'exit 143' TERM
copy_file() {
    if [ -f "$dest/$3" ] && cmp -s "$1" "$dest/$3"; then
        printf '%s: %s unchanged\n' "$PROG" "$dest/$3"
        return 0
    fi
    cp -- "$1" "$tmp.$2" && mv -f -- "$tmp.$2" "$dest/$3"
    printf '%s: %s updated\n' "$PROG" "$dest/$3"
}
copy_file "$hosted/aim.h" h aim.h
copy_file "$hosted/aim.c" c aim.c
copy_file "$license" l aim.LICENSE

commit=unknown
tree_state=unknown
if command -v git >/dev/null 2>&1 && git -C "$src" rev-parse --git-dir >/dev/null 2>&1; then
    commit=$(git -C "$src" rev-parse HEAD 2>/dev/null || printf unknown)
    if [ -z "$(git -C "$src" status --porcelain --untracked-files=no 2>/dev/null)" ]; then tree_state=clean; else tree_state=dirty; fi
fi
{
    printf '# aim hosted bundle, vendored by tools/%s; check it with: %s --verify <this directory>\n' "$PROG" "$PROG"
    printf 'aim_version=%s\n' "$version"
    printf 'aim_int_model=%s\n' "$int_model"
    printf 'aim_source_commit=%s\n' "$commit"
    printf 'aim_source_tree=%s\n' "$tree_state"
    printf '%s  aim.c\n' "$(sha256_of "$dest/aim.c")"
    printf '%s  aim.h\n' "$(sha256_of "$dest/aim.h")"
    printf '%s  aim.LICENSE\n' "$(sha256_of "$dest/aim.LICENSE")"
} > "$tmp.m"
mv -f -- "$tmp.m" "$dest/aim.manifest"
printf '%s: vendored aim %s (%s, commit %s, tree %s) into %s\n' "$PROG" "$version" "$int_model" "$commit" "$tree_state" "$dest"
