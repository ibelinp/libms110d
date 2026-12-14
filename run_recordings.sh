#!/bin/bash
# Run the C receiver over the whole off-air corpus and print one line per file.
#
# Rung 4 of the conformance ladder (see README.md): these were recorded by
# third parties and share no ancestry with any code here, so the reported
# rate/interleave must match the filename. The Swift baseline is 13/14 —
# recordings/README.md has the per-file table.
set -u
cd "$(dirname "$0")"
BIN=libms110/build/ms110file
[ -x "$BIN" ] || { echo "build libms110 first"; exit 1; }
[ -d recordings/wav ] || { echo "run recordings/convert.sh first"; exit 1; }

for f in recordings/wav/*.wav; do
    printf '%-42s ' "$(basename "$f")"
    out=$("$BIN" "$f" 2>&1 | tail -n +2 | tr '\n' '|')
    [ -z "$out" ] && out="(nothing)"
    echo "$out"
done
