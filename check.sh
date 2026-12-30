#!/bin/sh
set -eu
cd "$(dirname "$0")"
shasum -a 256 -c SHA256SUMS
mkdir -p build
nice -n 19 node small.mjs >build/small.txt
cmp build/small.txt checks/small.txt
for name in large alternate operators;do
    file="$name.py"
    record="$name"
    if [ "$name" = operators ]; then file=checks/operators.py; fi
    if [ "$name" = alternate ]; then record=second; fi
    nice -n 19 uv run --offline --no-project python -B "$file" >build/$name.txt
    cmp build/$name.txt checks/$record.txt
done
if [ "${CHECK_LEAN:-0}" = 1 ]; then
    sh verify/s72-capfive-lean/replay.sh >build/axioms.txt
    cmp build/axioms.txt checks/axioms.txt
fi
cat build/small.txt build/alternate.txt
echo 'Scalar checks and finite operator tests agree.'
