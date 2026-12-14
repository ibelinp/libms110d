/*
 * libms110 — internal DSP declarations.
 * Copyright (c) 2026 Pieter Ibelings. SPDX-License-Identifier: MIT
 *
 * Ported from the author's verified Swift reference implementation (not
 * part of this repository). Each function names the
 * reference function it mirrors so the two can be diffed by eye; the
 * differential test (tests/ms110diff.c) diffs them by measurement.
 */

#ifndef MS110_DSP_H
#define MS110_DSP_H

#include <complex.h>
#include <stddef.h>
#include "internal.h"

typedef double complex ms110_cpx;

/*
 * The standard mandates filtering (§5.3.2.3.9 note) but does not specify the
 * filter. alpha = 0.25 puts 2400 baud inside 3000 Hz (300...3300 Hz), which is
 * what the generator uses, so the matched filter matches.
 */
#define MS110_RRC_SPAN   8
#define MS110_RRC_ALPHA  0.25

/* Acquisition anchor: the first 288 transmitted tribits of EVERY sync segment
 * are known for every rate and interleave (§5.3.2.3.7.2.1 channel symbols
 * 0,1,3,0,1,3,1,2,0, Table XIII expanded, sync-scrambled). */
#define MS110_ACQ_SYMS   288
#define MS110_SEG_SYMS   480    /* 15 channel symbols x 32 tribits */

/*
 * Rational resampler, for SDRs whose rate is not a multiple of the 2400 baud
 * symbol rate. 62500 -> 48000 is exactly 96/125, so the conversion is a fixed
 * rational ratio with no accumulating drift — which matters here, because a
 * drifting clock is already a known open problem and adding a second source of
 * it would be untraceable. Returns a malloc'd buffer the caller frees, or NULL.
 */
ms110_cpx *ms110_resample(const ms110_cpx *in, size_t n, long fs_in, long fs_out,
                          size_t *n_out);

int  ms110_rrc_taps(int sps);                       /* 2*span*sps + 1 */
void ms110_rrc(double alpha, int sps, int span, double *h);

/* MS110Rx.toSymbols, split in two so acquisition can reuse the filtered
 * record. Mix down by carrier_hz, then apply the real matched filter. */
void ms110_mix_and_filter(const ms110_cpx *x, size_t n,
                          double carrier_hz, double fs,
                          const double *h, int hlen, ms110_cpx *out);

/* Sample the filtered record at 2400 baud: symbol k peaks at k*sps + 2*gd.
 * Scaled GLOBALLY to unit mean power — never per symbol (see the trap note in
 * the lab notes: per-symbol normalisation is invisible to a phase slicer
 * and fatal to an equalizer). Returns the symbol count written. */
size_t ms110_sample_symbols(const ms110_cpx *y, size_t n, int sps, int gd,
                            ms110_cpx *out, size_t out_cap);

/* Convenience: mix, filter and sample in one step (== MS110Rx.toSymbols). */
size_t ms110_to_symbols(const ms110_cpx *x, size_t n, double carrier_hz,
                        double fs, int sps, ms110_cpx *out, size_t out_cap);

/*
 * Same, but also returning the HALF-SYMBOL-OFFSET stream, for a T/2
 * fractionally-spaced equalizer. Both streams share ONE global power scale —
 * separate scaling would destroy their relative amplitude, which is the whole
 * point of having them. Requires an even sps.
 */
size_t ms110_to_symbols2(const ms110_cpx *x, size_t n, double carrier_hz,
                         double fs, int sps, ms110_cpx *even, ms110_cpx *odd,
                         size_t out_cap);

int  ms110_tribit(ms110_cpx c);                     /* MS110Rx.tribit */
/* Slice a data symbol to the legal phases for `order` (2/4/8) given the
 * scrambler rotation `scr`. order <= 0 or >= 8 slices 8-ary. */
int  ms110_slice_data(ms110_cpx y, int scr, int order, ms110_cpx *hard);

const ms110_cpx *ms110_acq_ref(void);               /* MS110Rx.ACQ_REF */

/* ------------------------------------------------------------ acquisition */

typedef struct {
    long   start_sample;    /* matched-filter peak index of symbol 0 */
    double freq_hz;         /* carrier error relative to carrier_hz */
    double score;           /* summed block correlation magnitude */
} ms110_sync_result_t;

/*
 * MS110Rx.findSync. Correlation is accumulated in blocks of 32 symbols and the
 * block MAGNITUDES summed, which tolerates a residual frequency error of about
 * +/-(2400 / 2*32) ~ +/-37 Hz inside each grid point; the grid covers the rest.
 * Fine frequency comes from the phase advance BETWEEN consecutive blocks.
 *
 * Returns the number of candidates written to `out` (at most out_cap), ranked
 * best first. Ranking rather than taking the global maximum is deliberate: a
 * strong tonal burst can outscore a genuine preamble (the lab notes).
 */
int ms110_find_sync(const ms110_cpx *x, size_t n, double carrier_hz, double fs,
                    int sps, double freq_range_hz, double freq_step_hz,
                    ms110_sync_result_t *out, int out_cap);

/* Multiply a record by exp(-j 2 pi hz t) in place (MS110Rx.derotate). */
void ms110_derotate(ms110_cpx *x, size_t n, double hz, double fs);

/* --------------------------------------------------------------- decoding */

typedef struct {
    int    d1, d2;
    int    countdown;
    int    pattern_errors;   /* of the 10 fixed preamble channel symbols */
} ms110_preamble_t;

/* MS110Rx.readPreamble — reads the 480-symbol segment at syms[0]. */
int ms110_read_preamble(const ms110_cpx *syms, size_t n, ms110_preamble_t *out);

/* Carrier PHASE recovery from the 288 known acquisition symbols. The two-
 * stream form applies the SAME rotation to both polyphase branches. */
void ms110_derotate_phase(ms110_cpx *syms, size_t n);
void ms110_derotate_phase2(ms110_cpx *even, ms110_cpx *odd, size_t n);

/* The transmitted tribit at every position the receiver can know in advance:
 * the sync segments still to come, and every probe symbol in the data phase.
 * Writes -1 for a data symbol. == MS110Rx.knownSymbolMap, except that this
 * takes the countdown as read from the preamble instead of assuming the record
 * starts at segment 0 — acquisition locks onto an arbitrary segment, so the
 * reference's assumption only holds for a loopback. d1/d2 are the codes
 * actually received, which is also what the probe patterns use. */
void ms110_known_symbol_map(int d1, int d2, ms110_rate_t rate,
                            ms110_interleave_t il, int countdown,
                            int8_t *map, size_t count);

/* The data-scrambler tribit at every position from `preamble_syms` on (the
 * LFSR resets every 160 symbols of the data phase). Positions inside the
 * preamble are filled with 0 and are not meaningful. */
void ms110_data_scrambler_seq(size_t preamble_syms, uint8_t *out, size_t count);

/* lab-note item 1 lives here. Recovers one tribit per symbol. */

typedef enum {
    MS110_EQ_NLMS  = 0,  /* the Swift reference: gain tracking + NLMS DFE */
    MS110_EQ_RLS   = 1,  /* RLS-adapted DFE */
    MS110_EQ_LSDFE = 2   /* LS channel estimate, interpolated, + MMSE-DFE */
} ms110_eq_algo_t;

typedef struct {
    ms110_eq_algo_t algo;
    int    ff_taps;      /* feedforward, T-spaced */
    int    fb_taps;      /* feedback */
    double lambda;       /* RLS forgetting factor */
    double delta;        /* RLS inverse-correlation initialisation */
    int    gain_track;   /* run probe-snapshot gain tracking first */
    int    dd_adapt;     /* adapt on decisions too, not only on known symbols */
    int    lag_pre;      /* LSDFE: precursor taps modelled */
    int    lag_post;     /* LSDFE: postcursor taps modelled (17 ~ ITU's 7 ms) */
    int    iters;        /* LSDFE: estimate/equalize iterations */
    int    est_step;     /* LSDFE: symbols between channel estimates */
    int    est_win;      /* LSDFE: half-width of the estimation window */
    int    probe_only;   /* LSDFE: never widen the estimate with decisions */
    int    dfe_delay;    /* LSDFE: decision delay in symbols (0 = auto) */
    int    ff_taps_fixed;/* bench: pin the geometry instead of trying profiles */
    int    frac;         /* LSDFE: T/2 fractionally-spaced feedforward */
    /*
     * Allowed constellation size for DATA symbols, before scrambling: 2 at
     * 75/150/300/600 (BPSK, tribits 0 and 4), 4 at 1200 (tribits 0,2,4,6),
     * 8 at 2400/4800. Scrambling rotates the allowed pair/quad to a different
     * place at every symbol, but the receiver knows the scrambler, so it knows
     * exactly which two (or four) phases are legal. Slicing 8-ary throws that
     * away. 0 means unconstrained.
     */
    int    constel_order;
} ms110_eq_cfg_t;

/* LS channel estimation + MMSE-DFE (src/chanest.c). `initial` supplies the
 * tentative decisions the first channel estimate is built from. */
void ms110_ls_dfe(const ms110_cpx *syms, const ms110_cpx *odd, size_t n,
                  const int8_t *map, const int8_t *full_map, const uint8_t *scr,
                  const ms110_eq_cfg_t *cfg,
                  const uint8_t *initial, double initial_score, uint8_t *out,
                  ms110_cpx *out_soft, double *out_rel);
/* Probe-symbol error rate of the result kept — the receiver's own estimate of
 * how well it did, with no truth involved. */
double ms110_ls_last_score(void);
/* Returned when no LS pass produced a result at all. */
#define MS110_EQ_NO_SCORE 1e9
/* The scorer itself. Every candidate MUST be scored with this same function:
 * scoring the seed over all known positions and the passes over data-phase
 * probes only makes the seed look artificially good and it never gets beaten. */
double ms110_probe_error_rate(const uint8_t *raw, const int8_t *map,
                              const int8_t *train, size_t n);
/* Blank every stride-th data-phase probe block, for held-out scoring. */
void ms110_build_train_map(const int8_t *map, int8_t *train, size_t n, int stride);
/* Bench hooks — see chanest.c. Not for use by a receiver. */
void ms110_ls_set_oracle(const uint8_t *truth, size_t n);
void ms110_ls_set_debug(int on);
/* Diagnostics only — changes no behaviour, prints truth beside each score. */
void ms110_ls_set_truth(const uint8_t *truth, size_t n);
void ms110_ls_stats(long *anchors, long *fail, double *resid);

/*
 * Candidate evaluator. The probe-symbol score cannot compare a probe-only
 * estimate against a decision-aided one: the aided estimator leans on the very
 * probes it is graded on, so it scores well precisely when it has overfitted.
 * Measured at 5 ms — aided passes scored 0.05 against pass0's 0.24 while being
 * twice as bad in truth. Grading instead on the RE-ENCODE BER of the decoded
 * data path measures what actually matters and cannot be gamed this way.
 * Return < 0 if the candidate cannot be evaluated (an uncoded rate), and the
 * probe score is used instead.
 */
typedef double (*ms110_eq_eval_fn)(const uint8_t *tribits, size_t n, void *user);
void   ms110_eq_set_eval(ms110_eq_eval_fn fn, void *user);
double ms110_eq_eval(const uint8_t *tribits, size_t n);   /* < 0 if unset */

void ms110_eq_default(ms110_eq_cfg_t *c);
/* Process-wide default, so the bench can sweep without an API change.
 * The library is documented single-threaded; this is part of that contract. */
void ms110_eq_set_default(const ms110_eq_cfg_t *c);
void ms110_eq_get_default(ms110_eq_cfg_t *c);

void ms110_equalize(const ms110_cpx *syms, const ms110_cpx *odd, size_t n,
                    const int8_t *map, uint8_t *tribits_out);
/* `scr` holds the data-scrambler tribit at every position, so the slicer can
 * restrict data decisions to the phases the rate can actually produce. May be
 * NULL, in which case slicing is 8-ary. */
/* `soft_out`, when non-NULL, receives the EQUALIZED symbol at every position
 * -- what the slicer saw before reducing it to a tribit. That is the input the
 * soft-decision back end needs; see src/soft.c. */
void ms110_equalize_cfg(const ms110_cpx *syms, const ms110_cpx *odd, size_t n,
                        const int8_t *map, const uint8_t *scr,
                        const ms110_eq_cfg_t *cfg, uint8_t *tribits_out,
                        ms110_cpx *soft_out, double *rel_out);

/* Back end: on-air tribits (from symbol 0 of the burst) -> user bytes.
 * Returns the byte count, or -1. *saw_eom is set when a real EOM terminated
 * the frame. */
void ms110_set_soft_decisions(int on);

long ms110_bits_to_bytes(const uint8_t *info, size_t ninfo,
                         uint8_t *out, size_t out_cap,
                         int *saw_eom, int *flush_zeros, int *flush_len);

/* Soft-decision back end: equalized COMPLEX symbols in, user bytes out. Same
 * chain as ms110_backend() carrying LLRs; see src/soft.c. */
long ms110_backend_soft(const ms110_cpx *soft, const double *rel,
                        size_t n, size_t preamble_syms,
                        ms110_rate_t rate, ms110_interleave_t il,
                        uint8_t *out, size_t out_cap, int *saw_eom,
                        int *flush_zeros, int *flush_len, double *ber_est);
long ms110_backend_soft_w75(const ms110_cpx *soft, const double *rel,
                            size_t n, size_t preamble_syms,
                            ms110_rate_t rate, ms110_interleave_t il,
                            uint8_t *out, size_t out_cap, int *saw_eom,
                            int *flush_zeros, int *flush_len, double *ber_est,
                            const double *w75, size_t w75_sets);
/* 75 bps non-coherent RAKE: per-set Walsh LLRs combined across delay fingers.
 * Returns sets written (two LLRs each), 0 if it cannot run. See soft.c. */
size_t ms110_w75_rake(const ms110_cpx *even, const ms110_cpx *odd, size_t n,
                      size_t preamble_syms, ms110_interleave_t il,
                      double *llr, size_t llr_cap_sets);

long ms110_backend(const uint8_t *onair, size_t n, size_t preamble_syms,
                   ms110_rate_t rate, ms110_interleave_t il,
                   uint8_t *out, size_t out_cap, int *saw_eom,
                   int *flush_zeros, int *flush_len, double *ber_est);

/* ----------------------------------------------------- decode one record */

typedef struct {
    ms110_preamble_t   pre;
    ms110_rate_t       rate;
    ms110_interleave_t il;
    int                digital_voice;
    size_t             preamble_syms;   /* (countdown + 1) * 480 */
    uint8_t           *onair;           /* recovered on-air tribits, symbol 0 up */
    size_t             n_onair;
    uint8_t           *bytes;
    size_t             n_bytes;
    int                saw_eom;
    /*
     * Corroboration for an EOM found in a real signal. Section 5.3.2.3.2 sends
     * 144 coder-flush ZERO bits immediately after the marker, so a genuine EOM
     * is followed by 144 zeros and a chance 32-bit match is followed by
     * roughly half that. This is the difference between "found the bit
     * pattern" and "read the end of a transmission".
     */
    int                flush_zeros, flush_len;
    /* Re-encode disagreement rate: ~0 on a good decode, ~0.25 on noise.
     * The only corroboration available when there is no EOM. */
    double             ber_estimate;
} ms110_decode_t;

/*
 * MS110Rx.decode: a record starting at the burst (frequency already corrected)
 * in, one decoded frame out. `equalize` selects the probe-aided equalizer over
 * a plain slicer. Returns 0 on success, -1 if the preamble is unreadable or
 * carries an unassigned Table XI code.
 *
 * `onair` is kept because it is the differential test against the Swift
 * reference: reproducing the transmitted symbol stream proves FEC,
 * interleaving, modified-Gray, framing, probe insertion and scrambling are all
 * correct at once (see tests/ms110diff.c).
 */
int  ms110_decode_record(const ms110_cpx *x, size_t n, double carrier_hz,
                         double fs, int sps, int equalize, ms110_decode_t *out);
void ms110_decode_free(ms110_decode_t *d);

/*
 * Decode from an acquisition candidate, re-anchoring to the true burst start.
 *
 * Every sync segment begins with the same 288 symbols, so acquisition ties
 * between them and lands on an arbitrary one. The countdown says which:
 * segments-1-countdown segments were missed. Backing up recovers them, which
 * matters twice over — the reported burst time becomes the real one, and the
 * WHOLE preamble becomes free equalizer training (1440 or 11520 known symbols)
 * instead of just the tail of it.
 *
 * The back-up is only kept if it reads as segment zero with no more pattern
 * errors than before, so a capture that genuinely starts mid-preamble, or one
 * whose lead-in is another station, falls back to the original anchor.
 *
 * `x` is the raw record; this applies the frequency correction itself.
 * Returns 0 on success and writes the burst start sample to *burst_start.
 */
int  ms110_decode_from(const ms110_cpx *x, size_t n, long from, double freq_hz,
                       double carrier_hz, double fs, int sps, int equalize,
                       ms110_decode_t *out, long *burst_start);

#endif /* MS110_DSP_H */
