# captures — own off-air recordings

Recorded here with an SDR, unlike `recordings/` (third-party, sigidwiki).
The `.wav` files are gitignored: the repo carries the analysis, not the media.

All are complex IQ, 16-bit stereo (I = ch0, Q = ch1). 62500 Hz is exactly
96/125 of 48000, so the resample to the library's rate is clean.

| file | what it is |
|---|---|
| `IQ_20260811_230334_7711000Hz_62500sps.wav` | **The "never locks → 0/10" file.** Would not produce a preamble until soft decisions, turbo, carrier refinement and countdown verification landed; then read 600 bps long, D1/D2 4/6, 0/10 pattern errors, q=117. lab note 2aq. |
| `IQ_20260814_223006_7711000Hz_62500sps.wav` | **The conclusive one.** Same station, 26 dB peak / 19 dB median SNR, three preambles all 0/10 at countdown 23 (link starts, ~20-24 s apart), all 600 bps long at −7.5 Hz — and the payload still at the random floor. Eliminates SNR as an explanation for the payload not decoding. |
| `IQ_20260811_151357_14364000Hz_48000sps.wav` | Only capture taken natively at 48 kHz, so it feeds `ms110file` with no resampling step. Useful as a plain test input. |
| `IQ_20260811_221725_14716500Hz_62500sps.wav` | The **unproven** lock: 0/10 pattern errors but only LSB at −114 Hz with q=31 — implausible on both counts, the DIGI-VX signature, and nothing USB-forced. Kept as an open question, not as evidence. |

## The standing result

Eleven preambles across five captures and two frequencies, every one read at
0/10 pattern errors, all announcing 600 bps long interleave — and none
yielding 110-coded data. The modem layer is fully recovered on real signals;
whatever sits above it is not this standard's coding. At 26 dB that is no
longer an SNR question.

## Frequencies checked and dismissed

13031.5, 8312.5, 8082, 8408.5, 8463.5, 8488 (×2), 8552.5 kHz — all STANAG
4285 (256-symbol frame), out of scope. 14390.5 kHz likewise. 6986.5 kHz IS
110 but was captured too weak to be useful (q=9).

## Reproducing an analysis

```
python3 identify.py captures/FILE.wav     # frame period: 160 = 110, 256 = 4285
python3 appdetect.py captures/FILE.wav    # harmonic series; rejects the App C artifact
```
Then resample to 48 kHz mono and run `libms110/build/ms110file --range 250`.
