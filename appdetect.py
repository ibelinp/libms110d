#!/usr/bin/env python3
"""
appdetect.py — which MIL-STD-188-110D waveform is this, including the
appendices that libms110 does NOT implement.

`identify.py` separates the body waveform (160-symbol frame) from STANAG 4285
(256). That is the right first cut, but it silently lumps two OTHER 3 kHz
waveforms in with "unknown", and both are in 110D:

    Body  5.3.2   serial single-tone 75-4800     160 sym frame   IMPLEMENTED
    App B          39-tone parallel               44.44 baud      not implemented
    App C          serial, >2400 bps in 3 kHz     287 sym frame   not implemented

App C matters most, because it is serial single-tone at 1800 Hz and 2400 baud
just like the body waveform: same carrier, same baud, same occupied bandwidth,
and it will pass every front-end test the body waveform passes while never
matching a body probe. That is exactly the signature of the unlocked captures
(lab-note task 17). App C is essentially STANAG 4539.

Numbers below are read out of MIL-STD-188-110D itself, not remembered:

  App C  C.5.2   "An initial 287 symbol preamble is followed by 72 frames of
                 alternating data and known symbols. Each data frame shall
                 consist of a data block consisting of 256 data symbols,
                 followed by a mini-probe consisting of 31 symbols of known
                 data. After 72 data frames, a 72 symbol subset of the initial
                 preamble is reinserted..."
                 => frame  256 + 31 = 287 sym = 119.583 ms
                 => superframe 72*287 + 72 = 20736 sym = 8.64 s

  App B  B.5     39 data tones, 675.00 Hz to 2812.50 Hz, spacing 56.25 Hz,
                 plus an UNMODULATED Doppler tone at 393.75 Hz carried 6 dB
                 above the data tones. Composite rate 44.44 baud.

Two detectors, deliberately different in kind:

  * ACF at a target lag, for the serial waveforms. Same machinery as
    identify.py, but evaluated at named lags with a search window, so it
    reports the MEASURED symbol count rather than a yes/no.
  * A spectral comb score, for App B. A parallel-tone waveform has no useful
    frame ACF but an unmistakable 40-line comb.

Usage:  python3 appdetect.py FILE [FILE ...]
        python3 appdetect.py --wide FILE     # search the whole sampled span
"""

import sys
import numpy as np

from identify import read_iq, coarse_spectrum, find_band

SYMBOL_RATE = 2400.0

# FUNDAMENTAL frame periods only. Harmonics are tested by harmonic_score(),
# never listed here as candidates in their own right: 480 is 3x160, so a body
# waveform makes 480 the STRONGEST lag in the file with no preamble present
# anywhere. Listing 480 separately invites reading a harmonic as a preamble.
FRAMES = [
    (160, "110D body 5.3.2 serial (scrambler reset)"),
    (256, "STANAG 4285"),
    (287, "110D App C frame (256 data + 31 mini-probe)"),
]

# App B, from Table B-IV.
APPB_TONE0, APPB_SPACING, APPB_NTONES = 675.00, 56.25, 39
APPB_DOPPLER = 393.75


def acf_at(s, fs, sym, win_sym=2.0):
    """Peak |ACF| within +/-win_sym symbols of a target lag, and where it fell.

    The window matters: a real link has a sample-clock offset, so the true lag
    is never exactly the nominal one. Reporting the MEASURED symbol count is
    what makes a hit believable -- 287.0 is a result, 284.3 is a coincidence.

    NOT sufficient on its own -- see harmonic_score(). Testing this lag alone
    called App C on seven 8 MHz captures that are nothing of the kind.
    """
    tgt = sym * fs / SYMBOL_RATE
    lo = max(4, int(tgt - win_sym * fs / SYMBOL_RATE))
    hi = int(tgt + win_sym * fs / SYMBOL_RATE)
    if hi >= len(s) // 3:
        return None
    best, bestD = 0.0, lo
    for D in range(lo, hi + 1):
        r = abs(np.mean(s[:-D] * np.conj(s[D:])))
        if r > best:
            best, bestD = r, D
    return best, bestD * SYMBOL_RATE / fs


def acf_floor(s, fs):
    """Median |ACF| over a broad lag range -- the 'is this special' yardstick."""
    out = []
    for D in range(int(0.003 * fs), min(int(0.30 * fs), len(s) // 3), 37):
        out.append(abs(np.mean(s[:-D] * np.conj(s[D:]))))
    return float(np.median(out)) if out else 1.0


def harmonic_score(s, fs, sym, floor, nharm=3):
    """Score a candidate frame period by its HARMONIC SERIES, not one lag.

    This exists because the single-lag test produced a confident false
    positive. Seven 8 MHz captures scored 5-9x at a lag measuring exactly
    287.00 -- App C's frame length to the hundredth of a symbol. A full ACF
    peak scan showed why: their peaks sat at 225.0, 287.0, 481.0 and 543.0,
    which are 256-31, 256+31, 512-31 and 512+31, around a 256-symbol frame
    that scored 23x. A repeated 31-symbol structure beating against a
    256-symbol frame throws sidebands, and one of them lands on 287 exactly.

    A real frame period puts energy at P, 2P, 3P. A beat sideband does not:
    it has a mirror partner on the other side of the dominant period and its
    "harmonics" decay away. Requiring the series is what separates them --
    synthetic App C scores 35x at both 287 and 574; those captures decay from
    9x to 4x and have a 225 partner they cannot explain.
    """
    vals = []
    for k in range(1, nharm + 1):
        r = acf_at(s, fs, sym * k, win_sym=2.0 * k)
        if r is None:
            break
        vals.append(r[0] / floor)
    if not vals:
        return 0.0, []
    # geometric mean: one strong lag cannot carry a missing series
    g = float(np.exp(np.mean(np.log(np.maximum(vals, 1e-6)))))
    return g, vals


def bandpass(iq, fs, lo, hi):
    N = len(iq)
    f = np.fft.fftfreq(N, 1 / fs)
    F = np.fft.fft(iq)
    F[(f < lo - 300) | (f > hi + 300)] = 0
    s = np.fft.ifft(F)
    p = np.sqrt(np.mean(np.abs(s) ** 2))
    return s / p if p > 0 else s


def hires_spectrum(iq, fs, n=1 << 15, nblk=24):
    """Averaged periodogram fine enough to resolve a 56.25 Hz comb."""
    nblk = min(nblk, max(1, len(iq) // n))
    acc = np.zeros(n)
    w = np.hanning(n)
    for b in range(nblk):
        acc += np.abs(np.fft.fft(iq[b * n:(b + 1) * n] * w)) ** 2
    return np.fft.fftfreq(n, 1 / fs), acc / nblk


def appb_score(f, S, fs):
    """Best 39-tone comb score over carrier offset, plus the Doppler-tone test.

    Score is comb power over local median power: a 39-tone signal concentrates
    essentially all of its energy into 40 lines, so a genuine hit is large and
    a modulated serial waveform scores near 1.
    """
    order = np.argsort(f)
    f, S = f[order], S[order]
    df = f[1] - f[0]
    win = max(3, int(400 / df))
    med = np.convolve(S, np.ones(win) / win, "same")
    med[med <= 0] = 1e-30

    best = None
    for off in np.arange(-4000, 4000, 5.0):
        idx = np.searchsorted(
            f, off + APPB_TONE0 + APPB_SPACING * np.arange(APPB_NTONES))
        idx = idx[(idx > 0) & (idx < len(f) - 1)]
        if len(idx) < APPB_NTONES:
            continue
        # take the local max: a 3.8 Hz grid will not land exactly on a tone
        pk = np.maximum.reduce([S[idx - 1], S[idx], S[idx + 1]])
        sc = float(np.mean(pk / med[idx]))
        if best is None or sc > best[0]:
            best = (sc, off)
    if best is None:
        return None
    sc, off = best
    j = int(np.searchsorted(f, off + APPB_DOPPLER))
    dop = float('nan')
    if 1 < j < len(f) - 1:
        dop = 10 * np.log10(max(S[j - 1:j + 2].max(), 1e-30) / med[j])
    return sc, off, dop


def main(paths, search_hz=12000.0):
    for path in paths:
        print(f"\n=== {path.split('/')[-1]} ===")
        try:
            iq, fs = read_iq(path)
        except SystemExit as e:
            print(f"  skipped: {e}")
            continue
        print(f"  {len(iq)/fs:.1f} s at {fs:.0f} sps")

        f, S = coarse_spectrum(iq, fs)
        band = find_band(f, S, fs, search_hz)
        if band is None:
            print("  no band found")
            continue
        lo, hi, centre = band
        print(f"  band {lo:+.0f}..{hi:+.0f} Hz (centre {centre:+.0f})")

        # --- App B: parallel tone. Spectral, so it needs no band decision.
        fh, Sh = hires_spectrum(iq, fs)
        b = appb_score(fh, Sh, fs)
        if b:
            sc, off, dop = b
            verdict = "  <== 39-TONE" if sc > 4.0 and dop > 3.0 else ""
            print(f"  App B comb: {sc:5.2f}x at offset {off:+.0f} Hz, "
                  f"Doppler tone {dop:+.1f} dB{verdict}")

        # --- serial waveforms: ACF at named lags, on the longest active chunk
        seg = iq[:int(min(len(iq), 30 * fs))]
        s = bandpass(seg, fs, lo, hi)
        floor = acf_floor(s, fs)
        rows = []
        for sym, label in FRAMES:
            r = acf_at(s, fs, sym)
            if r is None:
                continue
            g, vals = harmonic_score(s, fs, sym, floor)
            rows.append((g, r[0] / floor, sym, r[1], vals, label))
        rows.sort(reverse=True)
        print("  frame period, harmonic series (x median):")
        for g, first, sym, meas, vals, label in rows:
            series = " ".join(f"{v:5.1f}" for v in vals)
            flag = " <==" if g > 5.0 and abs(meas - sym) < 0.6 else ""
            print(f"    {sym:4d} sym  geo {g:6.2f}x  [{series}]"
                  f"  measured {meas:7.2f}  {label}{flag}")


if __name__ == "__main__":
    a = sys.argv[1:]
    wide = "--wide" in a
    a = [x for x in a if x != "--wide"]
    if not a:
        raise SystemExit(__doc__)
    main(a, 31000.0 if wide else 12000.0)
