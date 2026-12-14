# libms110

MIL-STD-188-110 serial (single-tone) HF modem receiver in C99: real SSB audio
or complex baseband in, decoded frames out. No dependencies.

**Status: transmit and receive; all 11 Table XVI rows pass — see
`../README.md`.** Acquisition, carrier and sideband recovery, preamble and
countdown, equalization, soft-decision decoding, a turbo (decision-feedback)
second pass, and the full transmit chain are all implemented. Every one of
the 15 clean reference bursts is reproduced and decoded **symbol-exact and
byte-exact**, all 14 labelled off-air recordings are identified, and a real
off-air payload has been read. No row is open; the next test is two radios on the air.

## Why this exists

8-PSK on an 1800 Hz carrier at a constant 2400 baud, seven user rates from 75
to 4800 bps, both interleave settings. Permissively licensed implementations
of this demodulator do not exist; the ones that do are GPL.

## Clean-room

Built from MIL-STD-188-110A and -110D themselves (public, Distribution A),
their published check values, and measurements of off-air recordings. **No GPL
implementation was consulted.** An independently written Swift implementation by the same author (not part
of this repository) is the differential-test oracle for this port: its
transmitted symbol streams are in `../testfiles/`.

## Build

    cmake -B build -DCMAKE_BUILD_TYPE=Release
    cmake --build build
    ctest --test-dir build --output-on-failure

## What the tests cover

`ctest` runs two kinds of test.

**The differential test** (`tests/ms110diff.c`, one case per clean reference
burst) decodes a burst and compares the recovered on-air symbol stream against
the transmitted one from the generator. Reproducing that stream proves FEC,
interleaving, modified-Gray, framing, probe insertion and scrambling are all
correct at once, and points at the first disagreeing symbol when they are not.
It needs `../testfiles/` and is skipped when that is absent.

Note which rung of the conformance ladder this stands on: the reference
transmitter and this receiver are a co-developed pair, so the differential test
proves the PORT, not the waveform. The waveform is proved by the off-air
recordings and, eventually, by Table XVI.

**The self-test** covers constants only — no DSP required, deliberately:

- Table XII's own worked example (count 23 → C1,C2,C3 = 5,5,7), which
  resolves a contradiction between that table's rows and its prose
- all 14 Table XI codes in both directions, including 2400's two codes for
  one waveform, and rejection of unassigned codes
- the Figure 6 data scrambler: maximal length (4095), never all-zero, and
  repeating over the mandated 160-symbol reset
- Table XIII / X Walsh patterns distinct and BPSK-only; modified-Gray tables
  are permutations
- Table VI interleaver load and fetch are bijections at every matrix, and —
  the strongest check available without the DSP — each rate's matrix,
  bits-per-symbol and frame shape together produce the **published**
  transmitted-block length of 1440 or 11520 symbols
