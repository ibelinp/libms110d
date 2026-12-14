#!/bin/bash
# Convert the corpus to 48 kHz mono WAV (20 samples per 2400-baud symbol).
set -e
cd "$(dirname "$0")"
mkdir -p wav
for f in *.mp3 *.wav; do
    [ -e "$f" ] || continue
    case "$f" in wav/*) continue;; esac
    b=$(basename "$f" | sed 's/\.[^.]*$//' | tr ' ().' '____')
    afconvert -f WAVE -d LEI16@48000 -c 1 "$f" "wav/$b.wav" 2>/dev/null \
        && echo "  $b.wav"
done
echo "done -> $(ls wav | wc -l | tr -d ' ') files in wav/"
