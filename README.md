# libms110d

**A MIL-STD-188-110D serial-tone HF modem in plain C99 — built with amateur
HF in mind, and not limited to it. Transmit and receive, 75 to 4800 bps, no
dependencies, MIT.**

The standard is a public document: MIL-STD-188-110D is Distribution A —
approved for public release, distribution unlimited. This is a modem for that
waveform and nothing else: audio in, bytes out, and bytes in, audio out.
Nothing in it is amateur-specific — it is the standard waveform, so it works
wherever that waveform is used — but if you are going to *transmit* on the
amateur bands, read [Amateur bands and the FCC bandwidth
limit](#amateur-bands-and-the-fcc-bandwidth-limit) first.

This is the single-tone PSK waveform you hear all over HF as a steady
2.4 kHz-wide hiss: 8-PSK at 2400 baud on an 1800 Hz audio carrier, built to
get data through an ionosphere that fades, smears and drifts. Until now the
only open implementations were GPL. This one was written clean-room from the
standard, small enough to read in an evening (about 5 800 lines), and tested
against the standard's own performance table rather than against itself.

Feed it SSB audio or complex baseband. It finds the burst, reads the mode out
of the preamble, and hands back bytes.

![A 110 burst: spectrogram, the transmitted constellation, and the same symbols after fading](docs/ms110_signal.png)

*Left: one burst — 2400 baud 8-PSK on an 1800 Hz carrier, which is all a
waterfall ever shows you, at any of the seven rates. Middle: the eight
transmitted phases. Right: the same symbols arriving over two paths 2 ms
apart, fading at 1 Hz, at 18 dB SNR — a simulated channel, and roughly what
the receiver is handed before it does anything. Turning the right-hand cloud
back into the middle picture is the whole job.*

```
$ ms110file capture.wav
   0.06 s   600 bps long   D1/D2 4/6    +4.9 Hz  USB
           preamble pattern errors 0/10, countdown 23
           frame: 1440 bytes
```

## What you get

- **All seven rates** — 75, 150, 300, 600, 1200, 2400 bps coded and 4800
  uncoded — with short, long and zero interleave, plus the 2400 bps
  digital-voice announcement.
- **A transmitter and a receiver.** The transmitter reproduces an independent
  reference implementation's symbol stream exactly at every setting.
- **Two transmit filters.** The default, and a narrow one that is 2.77 kHz
  wide at −26 dB for when the signal must fit 2.8 kHz by itself — which is
  what US amateur HF requires, so [turn it on
  there](#amateur-bands-and-the-fcc-bandwidth-limit).
- **Real audio or IQ**, upper or lower sideband, any sample rate. The
  receiver searches ±250 Hz for the carrier by itself.
- **A receiver built for bad channels**: soft-decision Viterbi, an equalizer
  that works out where the propagation paths are before it models them, a
  second decode pass that feeds its own answer back in, and a RAKE combiner
  at 75 bps.
- **Late entry.** It can lock onto a transmission mid-stream, with no
  preamble, from the known symbols sprinkled through the data.
- **No dependencies.** C99 and `libm`. No SDR drivers, no networking, no
  crypto. It does one thing so it stays small enough to audit.

## Why you might want it

- **It runs wherever a C compiler does.** Linux, macOS, Windows, a Raspberry
  Pi, a phone, a microcontroller with enough memory. Nothing to install, no
  runtime, no emulation layer.
- **It is one-way by design.** This is forward error correction, not a
  handshake, so one transmitter reaches any number of listeners, including
  ones that cannot transmit. With the 4.8-second interleaver a burst rides
  through fades that would wipe out several seconds of signal. That suits
  bulletins, nets and telemetry.
- **It is a published standard, not a private protocol.** The specification
  is public, and the same waveform is implemented by HF data equipment from
  several vendors, so something written to it can interoperate instead of
  talking only to itself. Receiving is checked against third-party
  recordings; transmitting to another implementation should work and has not
  been tested yet.
- **You can read it.** Every table traces to a paragraph of the standard, and
  every design choice to a measurement quoted in the comment beside it.

## Quick start

```
cd libms110
cmake -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
ctest --test-dir build --output-on-failure

./build/ms110file ../testfiles/ms110_ref_2400L.audio.wav
```

Receiving, in code:

```c
#include "ms110.h"

static void on_frame(const ms110_frame_t *f, void *user) {
    fwrite(f->data, 1, f->len, stdout);
}

ms110_rx_t *rx = ms110_rx_create(48000.0);
ms110_rx_set_frame_callback(rx, on_frame, NULL);
while (read_audio(buf, N))
    ms110_rx_process_f32(rx, buf, N);      /* or ms110_rx_process_cf32 for IQ */
ms110_rx_flush(rx);
ms110_rx_destroy(rx);
```

Transmitting is two calls, `ms110_tx_symbols` (payload to on-air symbols) and
`ms110_tx_modulate` (symbols to audio). [`libms110/include/ms110.h`](libms110/include/ms110.h)
is the whole API and is written to be read.

## Does it actually work?

The standard publishes the bar: Table XVI, bit error rate against
signal-to-noise ratio over simulated ionospheric channels (two fading paths,
up to 5 ms apart, fading at up to 5 Hz). It is the one test a transmitter and
receiver written by the same person cannot pass by agreeing with each other.

| rate | channel | SNR | allowed BER | measured | |
|---|---|---|---|---|---|
| 4800 (uncoded) | fixed, no fading | 17 dB | 1e-3 | 4.2e-5 | **pass** |
| 4800 (uncoded) | 2 ms / 0.5 Hz fading | 27 dB | 1e-3 | 4.7e-4 | **pass** |
| 2400 | fixed, no fading | 10 dB | 1e-5 | 0 errors | **pass** |
| 2400 | 2 ms / 1 Hz | 18 dB | 1e-5 | 0 errors | **pass** |
| 2400 | 2 ms / 5 Hz | 30 dB | 1e-3 | 0 errors | **pass** |
| 2400 | 5 ms / 1 Hz | 30 dB | 1e-5 | 0 errors | **pass** |
| 1200 | 2 ms / 1 Hz | 11 dB | 1e-5 | 0 errors | **pass** |
| 600 | 2 ms / 1 Hz | 7 dB | 1e-5 | 0 errors | **pass** |
| 300 | 5 ms / 5 Hz | 7 dB | 1e-5 | 0 errors | **pass** |
| 150 | 5 ms / 5 Hz | 5 dB | 1e-5 | 0 errors | **pass** |
| 75 | 5 ms / 5 Hz | 2 dB | 1e-5 | 0 errors | **pass** |

SNR is measured in 3 kHz, as the standard specifies. Every row was run to at
least 300 000 bits. "0 errors" means none in the
300 000 bits, which is as far as that budget can resolve (a 95% bound of
1e-5). The uncoded 4800 fading row is the tight one, so it was run on four
independent sets of random channels: 572 errors in 1.23 million bits pooled,
three sets comfortably inside the limit and one sitting on it (9.2e-4)
because it drew a fade deep enough that no receiver could have read through
it. Uncoded means exactly that: nothing to repair an error once it is made.

Beyond the table:

- **Real signals.** All 14 mode-labelled recordings in the public off-air
  corpus — collected and published by third parties, sharing no ancestry with
  this code — are identified correctly, and one payload has been read end to
  end (3920 bytes, valid end-of-message, all 144 mandated flush bits).
- **Bit-exact against an independent implementation.** All 15 reference
  bursts decode symbol-for-symbol and byte-for-byte, and the transmitter
  reproduces them exactly in the other direction.
- **The channel simulator is itself audited** against the standard's
  Appendix E, so the table above is not graded on a friendly curve.
- **Clock error** is clean through 50 ppm between the two ends.

What has not been done yet: two radios and a real ionosphere. Everything
above is recordings and simulation. That test is next, and the result will be
written here whichever way it goes.

## How wide is it?

The standard calls this the "3 kHz" waveform, which makes people with 2.8 kHz
radios nervous. So it was measured rather than argued about.

Measured from the library's own transmitter (Welch PSD of 20 s bursts at each
of the seven rates). Every rate puts the same 2400 baud 8-PSK on the air, so
there is one spectrum, not seven:

![Transmit spectrum against a 2.8 kHz SSB passband](docs/occupied_bandwidth.png)

The grey band is a 2.8 kHz passband centred on the 1800 Hz carrier. The
narrow filter reaches −26 dB right at its edges.

| measure | default filter | narrow filter |
|---|---|---|
| **99% of power (occupied bandwidth)** | **2.64 kHz** (462 – 3104 Hz) | **2.51 kHz** (545 – 3055 Hz) |
| −20 dB | 2.93 kHz | 2.72 kHz |
| **−26 dB** | **2.99 kHz** (285 – 3273 Hz) | **2.77 kHz** (388 – 3163 Hz) |
| −60 dB (computed from the filter) | 8.6 kHz | 2.9 kHz |
| peak-to-average power | 4.7 dB | 5.3 dB |

Regulators do not all measure bandwidth the same way. Some use the width
holding 99% of the power; others, including the US amateur rules, use the
width between the −26 dB points. Both are in the table so you can apply your
own rules.

**Two transmit filters, one switch.** The standard requires the transmitter
to filter but does not say how, so the pulse shape is a free choice. The
default is a root-raised-cosine with roll-off 0.25. The narrow option
(`ms110_tx_cfg_narrow()`: roll-off 0.15, a longer pulse, Kaiser-windowed) is
inside 2.8 kHz at −26 dB on its own, without leaning on the radio's filter,
and its skirts fall away cleanly instead of trailing out for kilohertz. It
is a transmit-only setting; any receiver of this waveform decodes either.

What the narrow filter costs, measured: 0.7 dB more peak-to-average power,
2 ms more latency, and nothing in error rate. Eight rows of the performance
table were re-run through it (4800 down to 600 bps, 300 000 bits each) and
matched the default to within noise: 10 errors against 13 on the uncoded
fixed row, 93 against 94 on the uncoded fading row, zero everywhere else.
The three slowest rows (300, 150 and 75 bps) were not re-run with it.

**Does it survive a 2.8 kHz filter?** Each burst was passed twice through a
steep filter (once for the transmitting radio, once for the receiving one)
and scored for symbol error rate against the known transmitted symbols, same
noise in every column:

| filter passband (×2) | power kept | 2400 bps, AWGN 10 dB | 2400 bps, 2 ms / 1 Hz fading, 18 dB | 4800 bps uncoded, AWGN 17 dB |
|---|---|---|---|---|
| none | 100% | 4.6% | 4.0% | 0.19% |
| 400 – 3200 Hz (2.8 kHz) | 99.8% | 4.6% | 3.9% | 0.08% |
| 300 – 3100 Hz (2.8 kHz) | 99.4% | 4.7% | 4.1% | 0.22% |
| 200 – 3000 Hz (2.8 kHz) | 98.0% | 5.2% | 4.7% | 0.15% |
| 100 – 2900 Hz (2.8 kHz) | 94.8% | 6.5% | 5.6% | 0.54% |
| 0 – 2800 Hz (2.8 kHz) | — | 8.7% | 7.8% | 0.67% |
| 300 – 2700 Hz (2.4 kHz) | — | 12.2% | 10.9% | 1.7% |

These are raw symbol error rates before the FEC; at 2400 bps the payload
decoded byte-exact in every trial of every row, the 2.4 kHz filter included.
A 2.8 kHz filter whose passband runs from about 300 to 3100 Hz costs nothing
measurable. The same width slid down to 100–2900 Hz cuts into the upper edge
of the signal and costs roughly a decibel; set the radio's passband so its
centre is near the 1800 Hz carrier.

What this does not cover: the filters above are linear-phase, as in a DSP
radio. A deliberately harsh analog model (two cascaded 8th-order elliptic
filters, with their group-delay peaks at the band edges) raised the 2400 bps
error rate from 4.6% to 7.8% even at 300–3100 Hz, and the payload still
decoded in every noise-only trial. Real crystal filters sit somewhere
between; that is a number for two radios on the air, not for a simulation.


## Amateur bands and the FCC bandwidth limit

**Turn the narrow filter on before you transmit.**

Since 8 January 2024 the FCC has limited amateur data emissions on the HF
bands to 2.8 kHz of authorized bandwidth (47 CFR 97.307). 47 CFR 97.3(a)(8)
defines that bandwidth as the width outside which the signal is attenuated at
least 26 dB below the mean power within the band — so the **−26 dB** figure is
the one that counts here, not the 99% occupied bandwidth.

Measured on this library's own transmitter:

| transmit filter | −26 dB width | against a 2.8 kHz limit |
|---|---|---|
| default (root-raised-cosine, roll-off 0.25) | 2.99 kHz | **does not fit** |
| `ms110_tx_cfg_narrow()` | **2.77 kHz** | fits |

So the narrow filter is not a nicety for US amateur use — it is the
difference between fitting the limit and not. It costs 0.7 dB of
peak-to-average power and 2 ms of latency, and nothing measurable in error
rate (eight rows of the performance table were re-run through it). It is a
transmit-only setting: any receiver of this waveform decodes either, so none
of this affects receiving.

Two things this is not. It is **not a legal opinion and not a type
acceptance** — these are this project's measurements of its own transmitter,
and you should satisfy yourself independently before keying a transmitter.
And it is **US-specific**: other administrations set other limits. What you
put on the air is your responsibility.

## How the receiver gets there

A few of the ideas that moved the numbers. Each one was kept because it
measured better, and the code comments beside it say by how much:

- **Read the whole preamble, not one piece of it.** The preamble repeats the
  mode and a countdown up to 24 times. Under fast fading any single copy can
  be wrong. Scoring every copy jointly, without needing a phase reference,
  took three failing rows to zero errors at once.
- **Find the paths before modelling them.** On a two-path channel the
  receiver locks onto whichever path is stronger at that moment, which is the
  later one about half the time. The equalizer used to assume it was the
  first, and so modelled half a channel. Measuring the delay profile from the
  preamble first was worth a factor of 30 on the hardest rows.
- **Equalize in both directions.** A decision-feedback equalizer's mistakes
  run forward in time from a fade. Run it backwards over the same samples and
  they run the other way. Averaging the two halves the errors on the uncoded
  mode.
- **Use the known symbols for everything.** A third to a half of the airtime
  is symbols the receiver already knows. They train the equalizer, grade its
  own output stretch by stretch so the decoder knows what to distrust, choose
  between equalizer geometries per burst, and make late entry possible.
- **Decode twice.** The first decode is re-encoded and fed back as if it were
  known symbols, which gives the channel estimator ten times the training.

Just as useful are the things that measured worse and were taken back out.
The source comments record those too, so nobody has to rediscover them.

## The waveform in five minutes

**On the air there is exactly one modulation**: 8-PSK at 2400 baud on an
1800 Hz audio carrier, at every user rate. A waterfall cannot tell 75 bps
from 4800 bps. The seven rates differ before the scrambler, in the bit
domain:

| rate | data constellation | FEC | eff. rate | frame |
|---|---|---|---|---|
| 4800 | 8-PSK, 3 bits/sym | none | 1 | 32 data + 16 known |
| 2400 | 8-PSK | K=7 rate ½ | ½ | 32 + 16 |
| 1200 | QPSK subset | K=7 rate ½ | ½ | 20 + 20 |
| 600 | BPSK subset | K=7 rate ½ | ½ | 20 + 20 |
| 300 | BPSK subset | rate ½ + repeat ×2 | ¼ | 20 + 20 |
| 150 | BPSK subset | rate ½ + repeat ×4 | ⅛ | 20 + 20 |
| 75 | 32-symbol Walsh sets | rate ½ + 32× spreading | ~1/21 | no probes |

One convolutional code for the whole family — the same K=7 rate-½ code
(polynomials 0133/0171) everywhere; lower rates stack repetition or Walsh
spreading on top of it rather than switching codes. Dropping rate buys a
quieter decision (8 phases → 4 → 2), more redundancy on the same code, and
at 75 bps about 15 dB of processing gain — which is why 75 bps decodes at
0 dB SNR while uncoded 4800 needs 17.

**Probes.** Interleaved with the data, the transmitter keeps sending short
runs of symbols whose values the receiver already knows — a third of the
airtime at the high rates, half at the mid rates. That looks wasteful until
you remember the ionosphere is a moving target: the difference between what
a probe should be and what actually arrived IS the channel, measured fresh
every 20 ms. The equalizer tracks fading with them; this receiver also uses
them to weight its soft decisions, to select equalizer geometry per burst,
and to lock onto a transmission mid-stream with no preamble at all. 75 bps
sends none — its spreading is robust enough not to need channel tracking.

**The interleaver** shuffles coded bits over 0.6 s (short) or 4.8 s (long)
before transmission. A fade wipes out a contiguous stretch on air; after
de-shuffling those losses land scattered — a few per codeword instead of
hundreds in a row, which is exactly the damage a convolutional code absorbs.
Fades kill bursts; the interleaver turns bursts into sprinkles.

**Mode announcement.** Two symbols in the preamble (D1/D2, Table XI) name
the rate and interleave setting — 14 assigned codes, and anything else means
"do not sync", which is how hybrid variants get rejected rather than
guessed. Zero interleave announces with the short code, and 2400 bps has a
second code, (7,7), that changes nothing on air — it only tells the far end
the payload is digitised voice rather than data.


## Scope

MIL-STD-188-110D, **3 kHz, SSB, serial single-tone**: section 5.3.2 at
75–4800 bps, plus 5.3.4, which turns out to *be* the 75 bps waveform with a
tougher performance bar rather than a separate waveform. It interoperates
with -110A and -110B serial-tone equipment at these rates.

Not here: Appendix B (39-tone parallel), Appendix C (higher rates in 3 kHz,
essentially STANAG 4539), Appendix D (wideband to 48 kHz), Appendix F
(multi-channel) and 5.3.3 (frequency hopping). Appendix C is the one to know
about: it is also a single tone at 1800 Hz and 2400 baud, so it looks
identical on a waterfall, but shares nothing above the carrier. This library
will see it and decline to sync.

## What it does not do

As above: a modem for a waveform specified in a public document, and nothing
more. Spelled out, because it is the first thing anyone reasonably asks about
a decoder for a defence standard.

- **No decryption, and no key handling of any kind.** Where this waveform
  carries traffic that matters, that traffic is encrypted *above* the modem,
  so any conformant receiver — this one included — recovers framing, not
  readable content. Nothing here changes that, and nothing here attempts
  to.
- **Nothing is done with what it decodes.** The bytes are handed to the
  caller and that is the end of it. No payload interpretation, no station
  identification, no direction finding, no logging, no traffic analysis.
- **No link layer.** No packets, addresses, checksums or retries. Those
  belong to a layer above, such as STANAG 5066 or AX.25, and this library is
  the part either of them would sit on. For amateur use, where encryption is
  not permitted anyway, the payload is whatever you put in.

This is an implementation of a published modulation standard, in the same
sense that an MP3 decoder is an implementation of a published audio standard.
What is legal to *receive* where you live, and what licence *transmitting*
requires, differ by country. This repository makes no claim about either, and
both are the operator's responsibility.

## Clean-room

Built from MIL-STD-188-110D itself (Distribution A: approved for public
release, distribution unlimited), its published
check values, and measurements of off-air recordings. **No GPL implementation
was read.** That provenance is what makes the MIT licence mean something, and
it cannot be repaired after the fact — see [CONTRIBUTING.md](CONTRIBUTING.md),
where it is the one rule that cannot be relaxed.

## How claims are graded

A modem's transmitter and receiver can agree with each other perfectly and
both be wrong. So every correctness claim in this repository says which rung
it stands on:

1. **Self-consistency** — our receiver decodes our transmitter. Necessary,
   proves nothing.
2. **Published check values** — the standard's own worked examples.
3. **On-air observables** — timing figures third parties measured from real
   transmissions.
4. **Real recordings** — mode-labelled, third-party, no shared ancestry.
5. **Table XVI** — the published performance table. The release gate.

## What's next

- **Two radios and a real ionosphere.** Everything so far is recordings and
  simulation.
- **A continuous receiver.** Today it handles one burst per stream and
  decodes when the stream is flushed.
- **Operating it.** Push-to-talk, sound-card input and output and a display
  are an application's job and are not here yet.

## What's in the repository

| | |
|---|---|
| [`libms110/`](libms110/) | the library, its tests and the `ms110file` example |
| [`testfiles/`](testfiles/) | reference bursts at every rate with their transmitted symbol streams |
| `recordings/` | third-party off-air corpus. **Not redistributed** — see [recordings/README.md](recordings/README.md) for what they are and where they came from |
| [`identify.py`](identify.py), [`appdetect.py`](appdetect.py) | what waveform is in this capture? Tells 110 from STANAG 4285 and from the appendices this library does not implement |
| [`REFERENCES.md`](REFERENCES.md), [`CONTRIBUTING.md`](CONTRIBUTING.md) | sources, and the rules for changes |

Source comments cite "lab note 2ax" and the like. Those are entries in the
author's working notebook, which is not published; the measurement that
matters is quoted in the comment itself.

To reproduce the table: `libms110/build/ms110xvi --bits 300000`.

## License

MIT — see [LICENSE](LICENSE). Copyright (c) 2026 Pieter Ibelings.
