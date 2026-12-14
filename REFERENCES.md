# References

Ranked by how much they can actually settle an argument.

## 1. The standards themselves — the only authority

- **MIL-STD-188-110D** (29 Dec 2017,
  Distribution A). `pdftotext` works; **figures need `pdftoppm -r 250`** and
  reading — Figure 6 (the data scrambler) is a diagram, not text.
- **MIL-STD-188-110A / B / C** — PDFs linked from the sigidwiki serial page.
  110A is a scanned image PDF (no text layer). Worth having: 110A's Figure 6
  independently confirmed the scrambler taps, two typesettings decades apart
  describing one circuit.
- **Appendix letters are revision-scoped.** In the 110A era Appendix A was the
  16-tone DPSK mode; in 110D Appendix A is the LAN interface. Citing
  "Appendix C" without a revision letter is ambiguous, and the wrong reading
  produces a coherent, self-consistent, completely wrong waveform.

## 2. Directly useful for the receiver

- **MathWorks, "Defense Communications: US MIL-STD-188-110B Baseband Link
  Level"** —
  https://www.mathworks.com/help/comm/ug/defense-communications-us-mil-std-188-110b-baseband-link-level.html

  The most actionable pointer found so far, because it names the algorithm:
  **an RLS equalizer**, not LMS. That matters — lab-note item 1 documents
  an NLMS DFE that tracked static multipath fine (SER 0.0007) and collapsed
  on fading (0.22–0.55). RLS converges in roughly 2N samples instead of
  needing many passes, which is what 16–20 training symbols per frame
  demands. **Try RLS before anything more exotic.**

  Also states: the training sequence is scrambled so corresponding data sets
  can be compared, delays align frame boundaries, the equalized signal is
  descrambled after; and **the Viterbi decoder needs a reset port** because it
  must be reset after an initial delay. Testing uses a Watterson channel with
  a Gaussian Doppler spectrum — which is what `WattersonChannel` implements.

  **SECOND-HAND, NOT VERIFIED AGAINST THE PAGE.** Relayed via an LLM (11 Aug
  2026) and recorded as a lead, not a fact — the page itself has not been read
  for these numbers. Treat accordingly, and delete this block once someone
  checks it:

  - 20 feedforward + 20 feedback taps, RLS adapted
  - forgetting factor typically 0.90–0.99, 0.95–0.98 for "average" conditions
  - feedback length ≈ channel memory in symbols (2 ms ≈ 5, 5 ms ≈ 12);
    feedforward 1.5–3× the feedback length
  - decision delay near or just past the middle of the feedforward taps, and
    it must be re-optimised whenever tap counts or spacing change
  - 4× oversampling upstream, re-buffered to symbol-spaced frames for the DFE
  - equalizer state runs CONTINUOUSLY across frames; full reset only at
    acquisition

  Measured here against that, all at 5 ms / 1 Hz, 2400 bps, data SER:

  - **20/20 gives 0.2777**, 24/12 gives 0.2760, 16/8 gives 0.4779. The 20/20
    geometry is confirmed a good choice and the exact split barely matters
    once the span covers the multipath.
  - Decision delay being high-leverage is **confirmed** independently
    (0.032 → 0.0000 under a perfect estimate at 2 ms).
  - **T/2 fractional spacing was implemented and measured: 0.276 → 0.258.**
    Real, but marginal — and NOT the fix. With a perfect channel estimate the
    same T-spaced equalizer reaches **0.0082**, so at 5 ms the binding
    constraint is channel estimation, not the feedforward section. See
    lab-note item 1. The recommendation was sound engineering advice and
    still pointed at the wrong half of the receiver; the oracle test is what
    settles that question, not the literature.

- **Hunt, Farhang-Boroujeny, Haab, Moradi, Holschuh, Sego**, *Examining the
  Performance of MIL-STD-188-110D Waveform 0 Against FBMCSS Over Skywave HF
  Channels*, INL/JOU-22-65793, July 2022.
  https://www.osti.gov/servlets/purl/1895365

  Appendix D (wideband Walsh/DSSS) versus filter-bank multicarrier. Useful
  here for one specific confirmation: Watterson is **valid for narrowband
  3 kHz** and becomes inaccurate only when the symbol/chip interval
  approaches the delay spread — i.e. the shared channel block is right for
  this work and would need replacing only for the wideband appendices. Also
  notes ITU-R's largest test delay spread is 7 ms (≈17 symbols at 2400 baud).

## 3. Identification and observables — not implementation sources

- **sigidwiki**: MIL-STD-188-110 Serial, and Israeli Navy Hybrid Modem
  (188-110 MOD). Source of the `recordings/` corpus, and of two on-air
  observables the generator reproduces: header ACF 200 ms, body ACF 66.66 ms.
  The body figure is rate-dependent in a way the page does not say — it is
  LCM(frame length, 160 symbols), so 66.66 ms for the 20U+20K rates and
  200 ms for the 32U+16K ones.
- **rapidm** waveform pages (110B and 110D):
  https://www.rapidm.com/standard/mil-std-188-110b/ and `.../mil-std-188-110d/`
  Vendor overview plots and rate/bandwidth tables — handy for orientation and
  for sanity-checking which waveform families exist in which revision. Vendor
  material, so treat numbers as indicative, not normative.

**Rule for all of section 3:** good for identifying a waveform on air and for
observables to test against; never a source for implementation constants.
And per `CONTRIBUTING.md`, never read GPL implementations at all.
