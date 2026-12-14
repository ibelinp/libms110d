#!/usr/bin/env python3
"""
identify.py — what waveform is in this IQ capture?

Answers, for each file, in a few seconds and without attempting a decode:

  * where the signal actually is, and how wide
  * how strong it is, and what fraction of the capture it occupies
  * its FRAME PERIOD, which names the waveform

The frame period is the useful part. At 2400 baud:

    160 symbols =  66.67 ms   MIL-STD-188-110 serial (data scrambler reset)
    256 symbols = 106.67 ms   STANAG 4285          (80 known + 176 data)

Those two dominate HF utility traffic and look nearly identical on a
waterfall. One autocorrelation separates them, and it keeps working far below
the threshold where a decoder could do anything — measured down to 6.1 dB
in-band SNR on a real capture, where the frame period still came out at
256.0 symbols and 18.8x the median.

Only 160-symbol signals are worth handing to libms110.

TWO TRAPS, both paid for:

  * Choose the analysis band from the SPECTRUM, never from an argmax. On a
    signal a few dB above the floor, "strongest bin" wanders into noise; on
    one capture that produced a phantom peak at +5899 Hz, a 7557 Hz occupancy
    and a meaningless 6 ms frame period.
  * Never brick-wall filter before a cyclostationary (|x|^2) symbol-rate test.
    The filter removes the band edges whose spectral overlap creates the baud
    line, and the test then reports "no symbol rate" for a perfectly ordinary
    2400-baud signal.

Usage:  python3 identify.py [--wide] FILE.wav [FILE.wav ...]

  --wide  search the whole sampled span rather than +/-12 kHz of the tuned
          frequency. Off by default: an SSB capture puts the wanted signal
          near DC, and searching the full span lets the picker wander onto
          unrelated traffic.
"""

import sys
import struct
import numpy as np

SYMBOL_RATE = 2400.0
KNOWN = [(160, "MIL-STD-188-110 serial"), (256, "STANAG 4285")]


def read_iq(path):
    raw = open(path, "rb").read()
    off, fs, ch, bits = 12, None, 2, 16
    while off + 8 <= len(raw):
        cid = raw[off:off + 4]
        sz = struct.unpack("<I", raw[off + 4:off + 8])[0]
        if cid == b"fmt ":
            ch = struct.unpack("<H", raw[off + 10:off + 12])[0]
            fs = struct.unpack("<I", raw[off + 12:off + 16])[0]
            bits = struct.unpack("<H", raw[off + 22:off + 24])[0]
        elif cid == b"data":
            d = raw[off + 8:off + 8 + sz]
            break
        off += 8 + sz + (sz & 1)
    else:
        raise SystemExit(f"{path}: no data chunk")
    if bits != 16:
        raise SystemExit(f"{path}: need 16-bit PCM")
    x = np.frombuffer(d, dtype="<i2").astype(np.float64) / 32768.0
    return (x[0::2] + 1j * x[1::2]) if ch >= 2 else x.astype(complex), float(fs)


def coarse_spectrum(iq, fs, nbins=128):
    """Averaged periodogram on CONTIGUOUS blocks (striding would alias)."""
    n = 1 << 14
    nblk = min(16, max(1, len(iq) // n))
    acc = np.zeros(n)
    for b in range(nblk):
        acc += np.abs(np.fft.fft(iq[b * n:(b + 1) * n] * np.hanning(n))) ** 2
    f = np.fft.fftfreq(n, 1 / fs)
    o = np.argsort(f)
    return f[o], acc[o] / nblk


def find_band(f, S, fs, search_hz=12000.0):
    """
    Pick the band from smoothed spectral shape, not from a single bin, and
    only within `search_hz` of DC.

    An SSB-tuned capture puts the wanted signal within a few kHz of the tuned
    frequency; the rest of a 62.5 kHz span is other traffic and noise. Without
    the limit the search wandered to +15 kHz on a weak file and reported "no
    frame structure" for a signal that sits at +1.4 kHz and is plainly STANAG
    4285. Widen it deliberately if you are surveying the whole span — and note
    a capture can hold SEVERAL signals; this reports only the strongest.
    """
    w = max(3, int(len(f) * 400 / fs))
    sm = np.convolve(S, np.ones(w) / w, "same")
    pos = (f > 200) & (f < search_hz)
    if not pos.any():
        return None
    centre = f[pos][np.argmax(sm[pos])]
    sel = (f > centre - 3000) & (f < centre + 3000)
    c = np.cumsum(S[sel]) / S[sel].sum()
    lo = f[sel][np.searchsorted(c, 0.02)]
    hi = f[sel][np.searchsorted(c, 0.98)]
    return lo, hi, centre


def activity(iq, fs, lo, hi):
    B = int(fs * 0.05)
    n = len(iq) // B
    f = np.fft.fftfreq(B, 1 / fs)
    mb = (f >= lo) & (f <= hi)
    mn = (f >= -0.42 * fs) & (f <= -0.26 * fs)
    a = np.empty(n)
    for k in range(n):
        P = np.abs(np.fft.fft(iq[k * B:(k + 1) * B])) ** 2
        a[k] = 10 * np.log10(P[mb].mean() / P[mn].mean())
    return a


def frame_period(seg, fs, lo, hi):
    N = len(seg)
    f = np.fft.fftfreq(N, 1 / fs)
    F = np.fft.fft(seg)
    F[(f < lo - 300) | (f > hi + 300)] = 0
    s = np.fft.ifft(F)
    s /= np.sqrt(np.mean(np.abs(s) ** 2))
    out = []
    for D in range(int(0.003 * fs), min(int(0.20 * fs), N // 3), 8):
        out.append((abs(np.mean(s[:-D] * np.conj(s[D:]))), D))
    out.sort(reverse=True)
    med = np.median([r for r, _ in out])
    return out[:5], med


def main(paths, search_hz=12000.0):
    for path in paths:
        iq, fs = read_iq(path)
        name = path.split("/")[-1]
        print(f"\n{name}")
        print(f"  {fs:.0f} Hz, {len(iq)/fs:.1f} s")

        f, S = coarse_spectrum(iq, fs)
        band = find_band(f, S, fs, search_hz)
        if band is None:
            print("  no signal found")
            continue
        lo, hi, centre = band
        print(f"  band {lo:+.0f} .. {hi:+.0f} Hz   width {hi-lo:.0f} Hz   centre {(lo+hi)/2:+.0f}")

        a = activity(iq, fs, lo, hi)
        print(f"  in-band SNR max {a.max():.1f} dB, median {np.median(a):.1f} dB")

        # Use the WHOLE capture, not the strongest window. Picking the loudest
        # 20 s let a transient dominate on one file and produced a spurious
        # 287-symbol frame, where the full record gives 256 at 16.4x with its
        # 512-symbol harmonic right behind it.
        seg = iq[:int(min(len(iq) / fs, 120.0) * fs)]
        peaks, med = frame_period(seg, fs, lo, hi)

        # Score the known frame periods directly, and their harmonics — a real
        # frame shows its 2x lag too, which noise does not.
        N = len(seg)
        ff = np.fft.fftfreq(N, 1 / fs)
        FF = np.fft.fft(seg)
        FF[(ff < lo - 300) | (ff > hi + 300)] = 0
        ss = np.fft.ifft(FF)
        ss /= np.sqrt(np.mean(np.abs(ss) ** 2))

        def rat(ms):
            D = int(round(ms / 1000 * fs))
            if D <= 0 or D >= len(ss) // 3:
                return 0.0
            return abs(np.mean(ss[:-D] * np.conj(ss[D:]))) / med

        best = None
        for nsym, name in KNOWN:
            ms = nsym / SYMBOL_RATE * 1000
            r1, r2 = rat(ms), rat(2 * ms)
            print(f"  {ms:7.2f} ms ({nsym:3d} sym, {name}): {r1:5.1f}x"
                  f"   harmonic {r2:5.1f}x")
            if best is None or r1 > best[0]:
                best = (r1, nsym, name, r2)

        r, D = peaks[0]
        ms = D / fs * 1000
        print(f"  strongest lag overall: {ms:.2f} ms = "
              f"{ms/1000*SYMBOL_RATE:.1f} symbols ({r/med:.1f}x)")

        conf, nsym, name, harm = best
        if conf < 5:
            print("  => NO known frame structure (below 5x is noise)")
        else:
            print(f"  => {name}" + ("   <-- worth decoding" if nsym == 160 else ""))


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    wide = "--wide" in sys.argv[1:]
    if not args:
        raise SystemExit(__doc__)
    main(args, 31000.0 if wide else 12000.0)
