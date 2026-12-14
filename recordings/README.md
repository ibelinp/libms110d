# Recordings — third-party off-air corpus

Real MIL-STD-188-110A serial transmissions, recorded off air by third parties
and published on sigidwiki, plus three examples of the "188-110 MOD" hybrid
variant. **They share no ancestry with any code in this project**, which is
what makes them the strongest routine evidence available here (rung 4 of the
conformance ladder in ../README.md).

Each standard file is labelled with its mode, so it is self-checking: the
decoder's reported rate and interleave must match the filename.

## Baseline — Swift reference, 11 Aug 2026

13 of 14 identified correctly, nearly all at 0/10 preamble pattern errors.
Carrier offsets ran −16…+10 Hz (receiver tuning error).

| File | Expected | Decoded D1/D2 | Result |
|---|---|---|---|
| MIL188-110A_75S / 75L | 75 short / long | 7/5, 5/5 | ok |
| 150S.wav / 150L.wav | 150 short / long | 7/4, 5/4 | ok |
| MIL188-110A_300S / 300L | 300 short / long | 6/7, 4/7 | ok |
| MIL188-110A_600S / 600L | 600 short / long | 6/6, 4/6 | ok |
| MIL188-110A_1200S / 1200L | 1200 short / long | 6/5, 4/5 | ok |
| MIL188-110A_2400L | 2400 long | 4/4 | ok |
| MIL188-110A_2400S | 2400 short | — | 1.39 s excerpt, **no preamble in it** (correlation 4.7 vs 150–225 elsewhere). Not a decode failure. |
| MIL188-110A_4800_No_Interleave.wav | 4800, zero interleave | 7/6 | ok — and confirms zero interleave signals with the SHORT code |
| MIL188-110A_DIGI-VX | 2400 digital voice | **7/7** | ok — the 14th Table XI code, in the wild |
| 188-110A_(serial)-1 / -2 | unlabelled | — | general samples |

## Hybrid variant ("188-110 MOD")

`INHM_6425k`, `3746.08_lsb`, `Flipradio...Hybridmodem`. Structure per
sigidwiki: optional 1000 Hz tone (233 ms) → 4/6-tone preamble → 18-tone QPSK
parallel → standard 110 serial.

Measured here: the tone preamble sits on a **450 Hz grid at 450·n** —
900/1350/1800/2250 Hz for the 4-tone variant, extending to 2700/3150 for the
6-tone one. 1800 Hz (the serial carrier) is itself a grid point and the
spacing is exactly 1800/4. The 1000 Hz pilot is in none of the three files.

`3746.08_lsb` is **LSB** — a spectrum-inverted capture, and a useful test that
sideband handling works. The Flipradio file runs ~0.7% slow, which shows up
as 447 Hz apparent spacing; treat it as a clock reference too.

Two of these carry a 110 serial burst that the reference receiver locks onto
but whose D1/D2 is not an assigned Table XI code — correctly rejected rather
than guessed.

## Use

MP3 for compactness; convert before use:

    ./convert.sh          # -> wav/ at 48 kHz mono, the reference rate

48 kHz is used because it is an integer 20 samples per 2400-baud symbol.
44.1 kHz files are resampled by the script for the same reason.

MP3 is lossy, and these were recorded through unknown receivers with unknown
AGC. They are excellent for **acquisition, mode identification and regression**
and unsuitable as absolute sensitivity references — for that, use ground-truthed
generator files.
