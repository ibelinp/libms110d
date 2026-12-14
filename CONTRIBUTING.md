# Contributing

## The one rule that cannot be relaxed

**Do not consult, copy from, or paste from any GPL implementation of
MIL-STD-188-110.** They exist and they are easy to find. This library is MIT
so that it can be used in commercial and permissively licensed work, and that
depends entirely on its provenance being clean. A single contaminated patch
cannot be undone by reverting it — the claim is about what was *read*, not
only what was written.

Patches will be declined if their provenance is unclear. Please say in the PR
what you worked from.

### What IS fine

- **MIL-STD-188-110D itself** (public, Distribution A), and its published
  worked examples and check values. This is the intended source.
- **Papers and textbooks** describing algorithms — equalization, channel
  estimation, Viterbi decoding. Algorithms are facts, not expression.
- **Running a GPL decoder as a black-box oracle**: feed it a file, diff its
  output against ours, act on the disagreement. Observing behaviour is not
  copying expression. Reading its source to find out *why* it disagreed is.

## Show the measurement

This project's history is that measurement discipline, not any single DSP
idea, is what moved the numbers. A change that claims an improvement should
come with the before and after, produced by the existing benches
(`ms110chan`, `ms110diff`, `run_recordings.sh`).

Say which rung of the conformance ladder a claim stands on — the ladder is in
`README.md`. "Our receiver decodes our transmitter" is rung 1 and proves the
port, not the waveform. Real off-air recordings are rung 4. Table XVI is
rung 5 and is the only one that cannot be gamed by a matched pair of mistakes.

Results that measured *worse* are wanted too: say so in the pull request and
leave a comment in the code. Knowing what was tried and failed saves the
next person the same detour.

## Build and test

    cmake -B build -DCMAKE_BUILD_TYPE=Release
    cmake --build build
    ctest --test-dir build --output-on-failure

The differential test needs `testfiles/` and is the strongest routine check
here: it compares the recovered on-air symbol stream against the transmitted
one, which exercises FEC, interleaving, modified-Gray, framing, probe
insertion and scrambling at once.
