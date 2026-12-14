/*
 * libms110 — internal declarations.
 * Copyright (c) 2026 Pieter Ibelings. SPDX-License-Identifier: MIT
 *
 * Every constant here cites its section in MIL-STD-188-110D (29 Dec 2017).
 * They are the expensive part of this waveform: each was established from
 * the standard's text and figures, with documentation conflicts resolved
 * against published check values and off-air recordings (the lab notes).
 * Change nothing here without a test that would have caught the change.
 */

#ifndef MS110_INTERNAL_H
#define MS110_INTERNAL_H

#include <stdint.h>
#include <stddef.h>
#include "ms110.h"

#define MS110_SYMBOL_RATE   2400.0
#define MS110_CARRIER_HZ    1800.0

/* ---- Table XV: data-phase frame, unknown + known symbols per rate ------- */
typedef struct { int unknown, known; } ms110_frame_shape_t;
ms110_frame_shape_t ms110_frame_shape(ms110_rate_t r);

/* Table VII: bits fetched per channel symbol. */
int ms110_bits_per_symbol(ms110_rate_t r);

/* §5.3.2.3.7.1.2: transmitted symbols per interleaver block. */
int ms110_block_symbols(ms110_interleave_t il);

/* §5.3.2.3.7.2.1: sync segments (each 15 channel symbols x 32 tribits). */
int ms110_sync_segments(ms110_interleave_t il);

/* ---- Table XI: D1/D2 <-> rate + interleave ----------------------------- */
/* Forward. Zero interleave signals with the SHORT code (no zero column
 * exists in Table XI; confirmed by a real 4800 no-interleave recording). */
void ms110_d1d2(ms110_rate_t r, ms110_interleave_t il, int *d1, int *d2);
/* Same, but able to announce 2400 bps as digital voice (7,7). */
void ms110_d1d2_dv(ms110_rate_t r, ms110_interleave_t il, int digital_voice,
                   int *d1, int *d2);
/*
 * Reverse. Returns 0 on success, -1 for an unassigned code — which
 * §5.3.2.3.7.2.1 requires a demodulator to treat as "do not synchronise,
 * keep searching", NOT as a guess.
 *
 * NOTE 2400 has TWO codes for ONE on-air waveform: (7,7) digital voice and
 * (6,4) data. Both must be accepted. A real off-air recording uses (7,7).
 */
int ms110_rate_for(int d1, int d2, ms110_rate_t *r, ms110_interleave_t *il,
                   int *digital_voice);

/* ---- Table XII: two-bit count value -> three-bit sync symbol ------------
 * The table's rows list 10->5 and 01->6, contradicting its own prose
 * ("prefix a 1 as the MSB"). The standard's worked example — count 23
 * (010111) -> C1,C2,C3 = 5,5,7 — agrees with the PROSE, so the prose wins
 * and the example is the check value (see tests).
 */
int  ms110_count_symbol(int two_bits);
void ms110_count_symbols(int count, int *c1, int *c2, int *c3);

/* ---- Table XIII: channel symbol -> 32 tribits (Walsh, values 0 and 4) --- */
extern const uint8_t ms110_sync_pattern[8][32];
/* Table X: 75 bps dibit -> 32 tribits, (a) normal and (b) exceptional sets. */
extern const uint8_t ms110_w75_normal[4][32];
extern const uint8_t ms110_w75_except[4][32];

/* §5.3.2.3.8.2: sync scrambler, period 32, starts 7 and ends 6. */
extern const uint8_t ms110_sync_scramble[32];

/* Tables VIII / IX: modified-Gray decode. */
extern const uint8_t ms110_mgd3[8];
extern const uint8_t ms110_mgd2[4];

/* ---- §5.3.2.3.8.1 + Figure 6: data scrambler ---------------------------
 * Galois LFSR, x^12 + x^6 + x^4 + x + 1, initial state 0xBAD, eight shifts
 * per output, output = reg & 7, register reset to 0xBAD every 160 symbols.
 *
 * The taps came from reading Figure 6 at 400 dpi and were confirmed against
 * the SAME figure in MIL-STD-188-110A — a different revision, different
 * typesetting, identical circuit. The printed cell values spell 0xBAD, which
 * cross-checks the cell ordering, and the polynomial is maximal length.
 *
 * TRAP: the spec's note "produces a periodic pattern 160 transmit symbols in
 * length" describes the mandated RESET, not the LFSR's own cycle.
 */
#define MS110_SCRAMBLER_INIT  0x0BADu
#define MS110_SCRAMBLER_POLY  0x0053u   /* bits 6,4,1,0 */
#define MS110_SCRAMBLER_RESET 160       /* symbols */

typedef struct { uint16_t reg; } ms110_scrambler_t;
void    ms110_scrambler_reset(ms110_scrambler_t *s);
void    ms110_scrambler_step(ms110_scrambler_t *s);   /* one shift */
uint8_t ms110_scrambler_next(ms110_scrambler_t *s);   /* eight shifts -> tribit */

/* ---- Table VI: interleaver ---------------------------------------------
 * Load: row += 9 (mod rows). Fetch: col -= 17 (mod cols), row += 1; on
 * wrapping the row, restart with the column one greater than at the last
 * row-zero. At 75 bps both steps are 7.
 */
typedef struct { int rows, cols, load_step, fetch_dec; } ms110_interleaver_t;
void ms110_interleaver_init(ms110_interleaver_t *il, ms110_rate_t r,
                            ms110_interleave_t setting);
/* Fill `order` (size rows*cols) with cell indices in load / fetch order. */
void ms110_interleaver_load_order (const ms110_interleaver_t *il, int *order);
void ms110_interleaver_fetch_order(const ms110_interleaver_t *il, int *order);

/* ---- Table V: FEC ------------------------------------------------------
 * K=7 rate 1/2, T1 = 0133, T2 = 0171, T1 emitted first. Pair-repeat x2 at
 * 300 and x4 at 150. 4800 is uncoded.
 */
#define MS110_FEC_G1 0133
#define MS110_FEC_G2 0171
void ms110_coding(ms110_rate_t r, int *coded, int *repeat_pairs);

/*
 * One encoder step: shift `bit` in, emit the two code bits. T1 (0133) is
 * emitted first.
 *
 * The transmitter and the receiver's re-encode check BOTH call this, so the
 * code's definition lives in exactly one place. That is deliberate: two
 * hand-written copies that must agree is the shape of the AIS CRC bug. The
 * Viterbi keeps its own inlined parity for speed, but it computes branch
 * outputs for all 64 states, which is a different computation from encoding a
 * stream — and it is the DEcoder, so it is not the definition.
 *
 * Sharing is safe here because the independent oracle is elsewhere: the
 * transmitter is checked against testfiles tribits files, which this code did
 * not produce.
 */
void ms110_fec_step(int *reg, int bit, int *t1, int *t2);

/* §5.3.2.3.1: end-of-message marker, sent MSB first. */
#define MS110_EOM 0x4B65A5B2u

#endif /* MS110_INTERNAL_H */
