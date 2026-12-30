#!/bin/sh
set -eu

root=$(CDPATH= cd -- "$(dirname -- "$0")/../.." && pwd)
scratch=$(mktemp -d "${TMPDIR:-/tmp}/s72-capfive-lean.XXXXXX")
trap 'rm -f "$scratch/Mm/CapFive/Challenge.olean"; rmdir "$scratch/Mm/CapFive" "$scratch/Mm" "$scratch"' EXIT
mkdir -p "$scratch/Mm/CapFive"

cd "$root/lean/mm"
export LEAN_NUM_THREADS=1
nice -n 18 lake env sh -eu -c '
    lean -j 1 -o "$1/Mm/CapFive/Challenge.olean" Mm/CapFive/Challenge.lean
    LEAN_PATH="$1:$LEAN_PATH" lean -j 1 Mm/CapFive/Main.lean
' sh "$scratch"
