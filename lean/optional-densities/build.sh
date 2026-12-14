#!/bin/sh
# Copyright (C) 2026 Eric Brown
# Builds the optional H3+ and LiH certificates in a scratch copy of lean/, replays them with leanchecker and prints the
# axioms of their end results. usage: sh optional-densities/build.sh <new scratch directory>
# Needs lean/.lake already fetched (it is copied, several gigabytes; a copy-on-write disk makes this cheap).
# Long: about 20 minutes of single-thread build as measured, and the replay again. Does not compile Mathlib.
set -e
SRC=$(cd "$(dirname "$0")/.." && pwd)
[ -n "$1" ] || { echo "usage: $0 <new scratch directory>"; exit 1; }
[ -e "$1" ] && { echo "exists: $1"; exit 1; }
mkdir -p "$1/.lake"
D=$(cd "$1" && pwd)
cp -R "$SRC/AimProofs" "$SRC/AimProofs.lean" "$SRC/lakefile.toml" "$SRC/lake-manifest.json" "$SRC/lean-toolchain" "$D/"
cp -a --reflink=auto "$SRC/.lake/." "$D/.lake/"
cp "$SRC"/optional-densities/Densities*.lean "$D/AimProofs/"
cd "$D"
export LEAN_NUM_THREADS="${LEAN_NUM_THREADS:-1}"
mods=""
for f in "$SRC"/optional-densities/Densities*.lean; do mods="$mods AimProofs.$(basename "$f" .lean)"; done
# one module at a time, so that only one Lean process (about 4 GB for a tree piece) runs
dep="AimProofs.DensitiesDataH3 AimProofs.DensitiesDataLiH"
trees=$(for m in $mods; do case $m in *Tree*) echo $m;; esac; done)
for m in $dep $trees AimProofs.DensitiesH3 AimProofs.DensitiesLiH; do echo "build $m"; lake build "$m"; done
for m in $mods; do echo "replay $m"; lake env leanchecker "$m"; done
{
  echo "import AimProofs.DensitiesH3"
  echo "import AimProofs.DensitiesLiH"
  for t in H3.topology H3.census LiH.three_critical_points LiH.complete_in_cylinder LiH.inwardAtInfinity LiH.rho_ae_pos LiH.rho_tendsto_zero; do
    echo "#print axioms AimProofs.Densities.$t"
  done
} > OptionalAxioms.lean
lake env lean OptionalAxioms.lean
echo "optional certificates: built and replayed"
