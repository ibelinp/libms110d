/*
 * libms110 — preamble read and the back end.
 * Copyright (c) 2026 Pieter Ibelings. SPDX-License-Identifier: MIT
 *
 * Ported from MS110Rx.swift (readPreamble / knownSymbolMap / decode).
 *
 *   on-air tribits -> descramble -> deframe -> inverse MGD -> deinterleave
 *                  -> de-repeat -> Viterbi -> strip EOM -> bytes
 */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "dsp.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ------------------------------------------------------- preamble reading */

/* MS110Rx.matchSyncSymbol: correlate 32 symbols against the eight Table XIII
 * Walsh patterns and return the best-matching channel symbol. The real part is
 * used, so the caller must have removed the carrier phase first. */
static int match_sync_symbol(const ms110_cpx *block)
{
    int best = 0, cand, j;
    double best_score = -1e300;
    for (cand = 0; cand < 8; cand++) {
        double re = 0.0;
        for (j = 0; j < 32; j++) {
            double ph = (double)ms110_sync_pattern[cand][j] * M_PI / 4.0;
            re += creal(block[j]) * cos(ph) + cimag(block[j]) * sin(ph);
        }
        if (re > best_score) { best_score = re; best = cand; }
    }
    return best;
}

void ms110_derotate_phase(ms110_cpx *syms, size_t n)
{
    const ms110_cpx *ref = ms110_acq_ref();
    double cr = 0.0, ci = 0.0, theta, c, s;
    size_t i;
    if (n < MS110_ACQ_SYMS) return;
    for (i = 0; i < MS110_ACQ_SYMS; i++) {
        double yr = creal(syms[i]), yi = cimag(syms[i]);
        double rr = creal(ref[i]), ri = cimag(ref[i]);
        cr += yr * rr + yi * ri;
        ci += yi * rr - yr * ri;
    }
    theta = atan2(ci, cr);
    c = cos(-theta); s = sin(-theta);
    for (i = 0; i < n; i++) {
        double yr = creal(syms[i]), yi = cimag(syms[i]);
        syms[i] = (yr * c - yi * s) + (yr * s + yi * c) * I;
    }
}

void ms110_derotate_phase2(ms110_cpx *even, ms110_cpx *odd, size_t n)
{
    const ms110_cpx *ref = ms110_acq_ref();
    double cr = 0.0, ci = 0.0, theta, c, s;
    size_t i;
    if (n < MS110_ACQ_SYMS) return;
    for (i = 0; i < MS110_ACQ_SYMS; i++) {
        double yr = creal(even[i]), yi = cimag(even[i]);
        double rr = creal(ref[i]), ri = cimag(ref[i]);
        cr += yr * rr + yi * ri;
        ci += yi * rr - yr * ri;
    }
    theta = atan2(ci, cr);
    c = cos(-theta); s = sin(-theta);
    for (i = 0; i < n; i++) {
        double yr = creal(even[i]), yi = cimag(even[i]);
        even[i] = (yr * c - yi * s) + (yr * s + yi * c) * I;
        yr = creal(odd[i]); yi = cimag(odd[i]);
        odd[i] = (yr * c - yi * s) + (yr * s + yi * c) * I;
    }
}

/* Symbols from the start of the record handed to ms110_decode_record() to the
 * segment acquisition locked on. Set by ms110_decode_from() around its call;
 * zero means the record starts at the lock, which is the historical case. */
static size_t g_lock_syms = 0;

/*
 * JOINT preamble read (lab note 2aw).
 *
 * ms110_read_preamble() reads D1, D2 and the C1-C3 countdown from ONE
 * segment, coherently. But the preamble says the same thing up to 24 times:
 * D1/D2 repeat in every segment and the countdown is a deterministic
 * sequence, so "the segment at the lock point carries count c" predicts all
 * three count symbols of every later preamble segment. On a fading channel
 * the single-segment read is three 13 ms symbols that one fade can take out,
 * and a wrong count starts the data phase whole segments off -- which the
 * block-edge checks further down then have to notice and undo from far
 * weaker evidence. Measured on Table XVI's 5 ms / 5 Hz rows: about one burst
 * in ten was lost this way at 75 and at 300 bps.
 *
 * Here every hypothesis for the count at the lock point is scored against
 * all the segments it predicts. Per 32-symbol channel symbol the correlation
 * is NON-coherent (the channel is steady over 13 ms, not over 200 ms), and
 * each count symbol contributes
 *
 *     E[expected value] - mean(E[the other three values])
 *
 * which is zero-mean wherever the hypothesis is wrong or the segment is not
 * preamble at all, so hypotheses that span different numbers of segments
 * compare fairly. D1 and D2 are then the Walsh symbols with the most energy
 * summed over the segments the winning count says are preamble.
 *
 * Overwrites d1, d2 and countdown in *pre; leaves pattern_errors (a property
 * of the lock segment, and what acquisition's accept/reject was tuned on).
 */
static double read_preamble_joint(const ms110_cpx *syms, size_t n,
                                  ms110_preamble_t *pre, double *runner_up)
{
    enum { MAXSEG = 24 };
    float e[MAXSEG][5][8];               /* [slot][D1,D2,C1,C2,C3][pattern] */
    int nslots = (int)(n / MS110_SEG_SYMS), j, c, v, i, cd, best_cd = -1;
    double best = -1e300, second = -1e300;

    if (nslots > MAXSEG) nslots = MAXSEG;
    if (nslots < 1) return 0.0;

    for (j = 0; j < nslots; j++)
        for (c = 0; c < 5; c++) {
            const ms110_cpx *blk = syms + (size_t)j * MS110_SEG_SYMS + (size_t)(9 + c) * 32;
            for (v = 0; v < 8; v++) {
                ms110_cpx acc = 0.0;
                for (i = 0; i < 32; i++) {
                    double ph = -(double)((ms110_sync_pattern[v][i] + ms110_sync_scramble[i]) & 7)
                                * M_PI / 4.0;
                    acc += blk[i] * (cos(ph) + sin(ph) * I);
                }
                e[j][c][v] = (float)(creal(acc) * creal(acc) + cimag(acc) * cimag(acc));
            }
        }

    for (cd = 0; cd < MAXSEG; cd++) {
        double sc = 0.0;
        for (j = 0; j <= cd && j < nslots; j++) {
            int cs[3];
            ms110_count_symbols(cd - j, &cs[0], &cs[1], &cs[2]);
            for (c = 0; c < 3; c++) {
                double others = 0.0;
                for (v = 4; v < 8; v++) if (v != cs[c]) others += e[j][2 + c][v];
                sc += e[j][2 + c][cs[c]] - others / 3.0;
            }
        }
        if (sc > best) { second = best; best = sc; best_cd = cd; }
        else if (sc > second) second = sc;
    }
    if (best_cd < 0 || !(best > 0.0)) return 0.0;

    {
        double d1e[8] = {0}, d2e[8] = {0};
        int b1 = 0, b2 = 0;
        for (j = 0; j <= best_cd && j < nslots; j++)
            for (v = 0; v < 8; v++) { d1e[v] += e[j][0][v]; d2e[v] += e[j][1][v]; }
        for (v = 1; v < 8; v++) {
            if (d1e[v] > d1e[b1]) b1 = v;
            if (d2e[v] > d2e[b2]) b2 = v;
        }
        if (getenv("MS110_EQ_VERBOSE"))
            fprintf(stderr, "      joint preamble: D1/D2 %d/%d -> %d/%d, countdown %d -> %d "
                    "(score %.3g, runner-up %.3g, %d slots)\n",
                    pre->d1, pre->d2, b1, b2, pre->countdown, best_cd,
                    best, second, nslots);
        pre->d1 = b1;
        pre->d2 = b2;
        pre->countdown = best_cd;
    }
    if (runner_up) *runner_up = second;
    return best;
}

int ms110_read_preamble(const ms110_cpx *syms, size_t n, ms110_preamble_t *out)
{
    static const int fixed[9] = { 0, 1, 3, 0, 1, 3, 1, 2, 0 };
    ms110_cpx d[MS110_SEG_SYMS];
    int chan[15], i, errs = 0;

    if (n < MS110_SEG_SYMS) return -1;

    /* Descramble the sync phase (period 32). Magnitude now carries channel
     * information, so the pattern match uses phase only via the correlation
     * above — nothing is normalised here. */
    for (i = 0; i < MS110_SEG_SYMS; i++) {
        double ph = -(double)ms110_sync_scramble[i % 32] * M_PI / 4.0;
        double c = cos(ph), s = sin(ph);
        double yr = creal(syms[i]), yi = cimag(syms[i]);
        d[i] = (yr * c - yi * s) + (yr * s + yi * c) * I;
    }
    for (i = 0; i < 15; i++) chan[i] = match_sync_symbol(d + i * 32);

    for (i = 0; i < 9; i++) if (chan[i] != fixed[i]) errs++;
    if (chan[14] != 0) errs++;

    out->d1 = chan[9];
    out->d2 = chan[10];
    /* C1-C3 are three-bit symbols 4..7; the count is their low two bits. */
    out->countdown = ((chan[11] & 3) << 4) | ((chan[12] & 3) << 2) | (chan[13] & 3);
    out->pattern_errors = errs;
    return 0;
}

/* ------------------------------------------------------ known-symbol map */

void ms110_known_symbol_map(int d1, int d2, ms110_rate_t rate,
                            ms110_interleave_t il, int countdown,
                            int8_t *map, size_t count)
{
    ms110_frame_shape_t fr = ms110_frame_shape(rate);
    int frame_len = fr.unknown + fr.known;
    int frames_per_block;
    size_t pre_len = (size_t)(countdown + 1) * MS110_SEG_SYMS;
    size_t i;
    int seg, frame_no;
    ms110_scrambler_t ds;

    memset(map, -1, count);

    /* Sync segments still to come: countdown, countdown-1, ... 0. Each is
     * 480 symbols and 480 % 32 == 0, so the sync scrambler phase restarts at
     * every segment boundary — a mid-preamble lock still aligns. */
    for (seg = countdown; seg >= 0; seg--) {
        int c1, c2, c3, k;
        int chan[15];
        size_t base = (size_t)(countdown - seg) * MS110_SEG_SYMS;
        ms110_count_symbols(seg, &c1, &c2, &c3);
        chan[0] = 0; chan[1] = 1; chan[2] = 3; chan[3] = 0; chan[4] = 1;
        chan[5] = 3; chan[6] = 1; chan[7] = 2; chan[8] = 0;
        chan[9] = d1; chan[10] = d2;
        chan[11] = c1; chan[12] = c2; chan[13] = c3; chan[14] = 0;
        for (k = 0; k < 15; k++) {
            int j;
            for (j = 0; j < 32; j++) {
                size_t pos = base + (size_t)k * 32 + (size_t)j;
                if (pos >= count) return;
                map[pos] = (int8_t)((ms110_sync_pattern[chan[k]][j]
                                     + ms110_sync_scramble[pos % 32]) % 8);
            }
        }
    }

    if (rate == MS110_RATE_75) return;             /* 75 bps sends no probes */
    if (pre_len >= count) return;

    frames_per_block = ms110_block_symbols(il) / frame_len;
    ms110_scrambler_reset(&ds);
    frame_no = 0;
    i = 0;
    while (pre_len + i < count) {
        int j;
        for (j = 0; j < frame_len; j++) {
            size_t pos = pre_len + i + (size_t)j;
            uint8_t scr;
            if (pos >= count) break;
            if ((i + (size_t)j) % MS110_SCRAMBLER_RESET == 0) ms110_scrambler_reset(&ds);
            scr = ms110_scrambler_next(&ds);
            if (j >= fr.unknown) {                 /* the probe half */
                int pi = j - fr.unknown;
                int pos_in_block = frame_no % frames_per_block;
                int probe = 0;
                if (pos_in_block == frames_per_block - 2 && pi < 16)
                    probe = ms110_sync_pattern[d1][pi];
                else if (pos_in_block == frames_per_block - 1 && pi < 16)
                    probe = ms110_sync_pattern[d2][pi];
                map[pos] = (int8_t)((probe + scr) % 8);
            }
        }
        i += (size_t)frame_len;
        frame_no++;
    }
}

void ms110_data_scrambler_seq(size_t preamble_syms, uint8_t *out, size_t count)
{
    ms110_scrambler_t ds;
    size_t i;
    memset(out, 0, count);
    if (preamble_syms >= count) return;
    ms110_scrambler_reset(&ds);
    for (i = 0; preamble_syms + i < count; i++) {
        if (i % MS110_SCRAMBLER_RESET == 0) ms110_scrambler_reset(&ds);
        out[preamble_syms + i] = ms110_scrambler_next(&ds);
    }
}

/* -------------------------------------------------------------- Viterbi */

static int parity7(int x)
{
    int p = 0;
    while (x) { p ^= x & 1; x >>= 1; }
    return p;
}

/*
 * Hard-decision Viterbi over the K=7 rate-1/2 (0133/0171) code. States are the
 * last six input bits; the survivor array holds the predecessor state, and the
 * decoded bit at each step is the low bit of the state entered.
 *
 * lab-note item 2 replaces this with soft decisions (~2 dB).
 */
static long viterbi_hard(const uint8_t *t1, const uint8_t *t2, size_t npairs,
                         uint8_t *out_bits)
{
    enum { S = 64, BIG = 1 << 28 };
    int *cost = malloc(S * sizeof *cost);
    int *ncost = malloc(S * sizeof *ncost);
    uint8_t *surv = malloc(npairs * S);
    size_t t;
    int s, b, best;
    long i;

    if (!cost || !ncost || !surv) { free(cost); free(ncost); free(surv); return -1; }

    for (s = 0; s < S; s++) cost[s] = BIG;
    cost[0] = 0;

    for (t = 0; t < npairs; t++) {
        for (s = 0; s < S; s++) ncost[s] = BIG;
        for (s = 0; s < S; s++) {
            if (cost[s] >= BIG) continue;
            for (b = 0; b < 2; b++) {
                int reg = ((s << 1) | b) & 0x7F;
                int e1 = parity7(reg & MS110_FEC_G1) ^ t1[t];
                int e2 = parity7(reg & MS110_FEC_G2) ^ t2[t];
                int ns = reg & 0x3F;
                int c  = cost[s] + e1 + e2;
                if (c < ncost[ns]) { ncost[ns] = c; surv[t * S + ns] = (uint8_t)s; }
            }
        }
        memcpy(cost, ncost, S * sizeof *cost);
    }

    best = 0;
    for (s = 1; s < S; s++) if (cost[s] < cost[best]) best = s;
    for (i = (long)npairs - 1; i >= 0; i--) {
        out_bits[i] = (uint8_t)(best & 1);
        best = surv[(size_t)i * S + best];
    }
    free(cost); free(ncost); free(surv);
    return (long)npairs;
}

/* ------------------------------------------------------------- back end */

static void deinterleave(const uint8_t *bits, const ms110_interleaver_t *il,
                         const int *load, const int *fetch, uint8_t *out)
{
    int size = il->rows * il->cols, j;
    uint8_t *cells = malloc((size_t)size);
    if (!cells) return;
    for (j = 0; j < size; j++) cells[fetch[j]] = bits[j];
    for (j = 0; j < size; j++) out[j] = cells[load[j]];
    free(cells);
}

/*
 * Decoded bits are user | EOM(32) | flush(144) | pad. Cut at the EOM.
 *
 * Shared by the hard and soft back ends so the two produce byte-identical
 * output whenever they decode to the same bits -- which is the high-SNR test
 * in tests/ms110soft.c, and would be meaningless if each had its own copy.
 */
long ms110_bits_to_bytes(const uint8_t *info, size_t ninfo,
                         uint8_t *out, size_t out_cap,
                         int *saw_eom, int *flush_zeros, int *flush_len)
{
    uint8_t eom[32];
    size_t cut = ninfo, j;
    long nbytes;

    for (j = 0; j < 32; j++) eom[j] = (uint8_t)((MS110_EOM >> (31 - j)) & 1u);
    *saw_eom = 0;
    *flush_zeros = *flush_len = 0;
    if (ninfo >= 32) {
        for (j = 0; j + 32 <= ninfo; j++) {
            if (!memcmp(info + j, eom, 32)) { cut = j; *saw_eom = 1; break; }
        }
    }
    if (*saw_eom) {
        /* Count the coder-flush zeros the standard sends after the EOM. */
        size_t q, a = cut + 32;
        for (q = a; q < ninfo && q < a + 144; q++) {
            (*flush_len)++;
            if (info[q] == 0) (*flush_zeros)++;
        }
    }
    nbytes = 0;
    for (j = 0; j + 8 <= cut && (size_t)nbytes < out_cap; j += 8) {
        int v = 0, q;
        for (q = 0; q < 8; q++) v = (v << 1) | info[j + q];
        out[nbytes++] = (uint8_t)v;
    }
    return nbytes;
}

long ms110_backend(const uint8_t *onair, size_t n, size_t preamble_syms,
                   ms110_rate_t rate, ms110_interleave_t il,
                   uint8_t *out, size_t out_cap, int *saw_eom,
                   int *flush_zeros, int *flush_len, double *ber_est)
{
    ms110_frame_shape_t fr = ms110_frame_shape(rate);
    int frame_len = fr.unknown + fr.known;
    int block_syms = ms110_block_symbols(il);
    int bps = ms110_bits_per_symbol(rate);
    int use_il = !(rate == MS110_RATE_4800 || il == MS110_INTERLEAVE_ZERO);
    int is_coded, reps;
    uint8_t mgd3_inv[8], mgd2_inv[4];
    ms110_interleaver_t iv;
    int *load = NULL, *fetch = NULL;
    uint8_t *tribits = NULL, *data_syms = NULL, *coded = NULL, *info = NULL;
    uint8_t *t1 = NULL, *t2 = NULL, *blockbits = NULL, *dibuf = NULL;
    size_t ndata_syms = 0, ncoded = 0, ninfo = 0, ndata, i;
    ms110_scrambler_t ds;
    long nbytes = -1;
    int k;

    *ber_est = -1.0;

    if (n <= preamble_syms) return -1;
    ndata = n - preamble_syms;

    for (k = 0; k < 8; k++) mgd3_inv[ms110_mgd3[k]] = (uint8_t)k;
    for (k = 0; k < 4; k++) mgd2_inv[ms110_mgd2[k]] = (uint8_t)k;

    ms110_coding(rate, &is_coded, &reps);
    ms110_interleaver_init(&iv, rate, il);

    tribits   = malloc(ndata);
    data_syms = malloc(ndata);
    coded     = malloc(ndata * (size_t)(bps > 0 ? bps : 1) + 8);
    if (!tribits || !data_syms || !coded) goto done;

    /* Descramble the data phase (LFSR reset every 160 symbols). */
    ms110_scrambler_reset(&ds);
    for (i = 0; i < ndata; i++) {
        uint8_t scr;
        if (i % MS110_SCRAMBLER_RESET == 0) ms110_scrambler_reset(&ds);
        scr = ms110_scrambler_next(&ds);
        tribits[i] = (uint8_t)(((int)onair[preamble_syms + i] - (int)scr + 8) % 8);
    }

    /* Deframe: keep the `unknown` data tribits of each frame. 75 bps has no
     * probes, so every symbol is data. */
    if (rate == MS110_RATE_75) {
        memcpy(data_syms, tribits, ndata);
        ndata_syms = ndata;
    } else {
        size_t p = 0;
        while (p + (size_t)fr.unknown <= ndata) {
            memcpy(data_syms + ndata_syms, tribits + p, (size_t)fr.unknown);
            ndata_syms += (size_t)fr.unknown;
            p += (size_t)frame_len;
        }
    }

    if (use_il) {
        load  = malloc((size_t)(iv.rows * iv.cols) * sizeof *load);
        fetch = malloc((size_t)(iv.rows * iv.cols) * sizeof *fetch);
        if (!load || !fetch) goto done;
        ms110_interleaver_load_order(&iv, load);
        ms110_interleaver_fetch_order(&iv, fetch);
    }

    if (rate == MS110_RATE_75) {
        /* Every 32 tribits is ONE dibit sent as a Walsh set from Table Xa —
         * except the last set of each interleaver block, which uses Table Xb. */
        int sets_per_block = block_syms / 32;
        int set_idx = 0, nbb = 0;
        int size = iv.rows * iv.cols;
        blockbits = malloc((size_t)size);
        dibuf     = malloc((size_t)size);
        if (!blockbits || !dibuf) goto done;
        i = 0;
        while (i + 32 <= ndata_syms) {
            const uint8_t *set = data_syms + i;
            int is_last = (set_idx % sets_per_block) == sets_per_block - 1;
            int best = 0, best_score = -1, pi, j, v;
            i += 32;
            for (pi = 0; pi < 4; pi++) {
                const uint8_t *pat = is_last ? ms110_w75_except[pi] : ms110_w75_normal[pi];
                int sc = 0;
                for (j = 0; j < 32; j++) if (pat[j] == set[j]) sc++;
                if (sc > best_score) { best_score = sc; best = pi; }
            }
            v = mgd2_inv[best];
            blockbits[nbb++] = (uint8_t)((v >> 1) & 1);
            blockbits[nbb++] = (uint8_t)(v & 1);
            set_idx++;
            if (nbb == size) {
                if (use_il) {
                    deinterleave(blockbits, &iv, load, fetch, dibuf);
                    memcpy(coded + ncoded, dibuf, (size_t)size);
                } else {
                    memcpy(coded + ncoded, blockbits, (size_t)size);
                }
                ncoded += (size_t)size;
                nbb = 0;
            }
        }
    } else {
        size_t spb = (size_t)((block_syms / frame_len) * fr.unknown);
        size_t chunk_bits, s = 0;
        /*
         * With NO interleaver there is no permutation to complete, so the
         * trailing partial block must still be decoded. Processing only whole
         * blocks silently DROPPED it, and the two sides do not even agree on
         * the block size here: the transmitter treats block_syms (1440) as
         * DATA symbols at zero interleave, while this computes 960 of them
         * per block. Nothing downstream noticed, because with no interleaver
         * the stream is continuous and only the TAIL was lost.
         *
         * Found by Table XVI, and invisible to everything before it: at 4800
         * the differential test and the closed-loop test both use a 96-byte
         * payload, whose EOM lands inside the first block. It took a 4800-byte
         * payload to push the EOM into the dropped tail -- 120 bytes lost per
         * burst, a BER floor of 2.5e-2 that did not move between 17 and 50 dB.
         */
        if (!use_il) spb = ndata_syms;
        chunk_bits = spb * (size_t)bps;
        if (spb == 0) goto done;
        blockbits = malloc(chunk_bits);
        dibuf     = malloc(chunk_bits);
        if (!blockbits || !dibuf) goto done;
        while (s + spb <= ndata_syms) {
            size_t nb = 0, j;
            for (j = 0; j < spb; j++) {
                int t = data_syms[s + j], v;
                switch (bps) {
                case 3:
                    v = mgd3_inv[t];
                    blockbits[nb++] = (uint8_t)((v >> 2) & 1);
                    blockbits[nb++] = (uint8_t)((v >> 1) & 1);
                    blockbits[nb++] = (uint8_t)(v & 1);
                    break;
                case 2:
                    v = mgd2_inv[(t / 2) % 4];
                    blockbits[nb++] = (uint8_t)((v >> 1) & 1);
                    blockbits[nb++] = (uint8_t)(v & 1);
                    break;
                default:
                    blockbits[nb++] = (uint8_t)((t / 4) & 1);
                    break;
                }
            }
            s += spb;
            if (use_il) {
                deinterleave(blockbits, &iv, load, fetch, dibuf);
                memcpy(coded + ncoded, dibuf, nb);
            } else {
                memcpy(coded + ncoded, blockbits, nb);
            }
            ncoded += nb;
        }
    }

    /* De-repeat (300/150) then Viterbi (4800 is uncoded). */
    if (!is_coded) {
        info = coded; ninfo = ncoded; coded = NULL;
    } else {
        size_t stride = 2u * (size_t)reps, p = 0, np = 0;
        t1 = malloc(ncoded / stride + 1);
        t2 = malloc(ncoded / stride + 1);
        info = malloc(ncoded / stride + 1);
        if (!t1 || !t2 || !info) goto done;
        while (p + stride <= ncoded) {
            int a = 0, b = 0, r;
            for (r = 0; r < reps; r++) { a += coded[p + 2 * r]; b += coded[p + 2 * r + 1]; }
            t1[np] = (uint8_t)(a * 2 >= reps ? 1 : 0);
            t2[np] = (uint8_t)(b * 2 >= reps ? 1 : 0);
            np++;
            p += stride;
        }
        if (viterbi_hard(t1, t2, np, info) < 0) goto done;
        ninfo = np;
        /*
         * Re-encode and compare. The Viterbi decoder always emits SOME valid
         * codeword, so a plausible byte count proves nothing on its own; what
         * distinguishes a real decode is how close the received sequence was
         * to the codeword chosen. On a clean signal this runs at essentially
         * zero. On noise it settles near the ~0.25 a random sequence gives
         * against its nearest codeword. This is the only corroboration
         * available when a capture contains no EOM — which is the normal case
         * for a continuous link entered mid-transmission.
         */
        {
            int reg = 0; size_t q, bad = 0;
            for (q = 0; q < np; q++) {
                int e1, e2;
                ms110_fec_step(&reg, info[q], &e1, &e2);
                if (e1 != t1[q]) bad++;
                if (e2 != t2[q]) bad++;
            }
            if (np) *ber_est = (double)bad / (double)(2 * np);
        }
    }

    nbytes = ms110_bits_to_bytes(info, ninfo, out, out_cap,
                                 saw_eom, flush_zeros, flush_len);

done:
    free(tribits); free(data_syms); free(coded); free(info);
    free(t1); free(t2); free(load); free(fetch);
    free(blockbits); free(dibuf);
    return nbytes;
}

/* -------------------------------------------------- decode a whole record */

void ms110_decode_free(ms110_decode_t *d)
{
    if (!d) return;
    free(d->onair); free(d->bytes);
    d->onair = NULL; d->bytes = NULL;
    d->n_onair = d->n_bytes = 0;
}

/* Evaluate an equalizer candidate by decoding it and measuring how far the
 * received sequence sat from the codeword the Viterbi decoder chose. */
typedef struct {
    size_t             preamble_syms;
    ms110_rate_t       rate;
    ms110_interleave_t il;
} eval_ctx_t;

static double eval_candidate(const uint8_t *tribits, size_t n, void *user)
{
    eval_ctx_t *c = user;
    uint8_t *bytes = malloc(n + 8);
    int eom = 0, fz = 0, fl = 0;
    double ber = -1.0;
    if (!bytes) return -1.0;
    ms110_backend(tribits, n, c->preamble_syms, c->rate, c->il,
                  bytes, n + 8, &eom, &fz, &fl, &ber);
    free(bytes);
    return ber;
}

/*
 * Soft decisions, on by default. The hard back end is kept and reachable, not
 * because it is a fallback but because it is the control: every measurement in
 * the lab notes before 12 Aug 2026 was made with it, and the two paths must
 * agree byte-for-byte at high SNR (tests/ms110soft.c) or the soft plumbing is
 * wrong. MS110_HARD=1 in the environment forces it, for A/B measurement.
 */
static int g_soft_decisions = -1;

void ms110_set_soft_decisions(int on) { g_soft_decisions = on ? 1 : 0; }

static int soft_enabled(void)
{
    if (g_soft_decisions < 0) g_soft_decisions = getenv("MS110_HARD") ? 0 : 1;
    return g_soft_decisions;
}

int ms110_decode_record(const ms110_cpx *x, size_t n, double carrier_hz,
                        double fs, int sps, int equalize, ms110_decode_t *out)
{
    size_t cap = n / (size_t)sps + 2, nsyms, i;
    ms110_cpx *syms = malloc(cap * sizeof *syms);
    ms110_cpx *odd  = malloc(cap * sizeof *odd);
    ms110_cpx *soft = NULL;
    double *rel = NULL;
    ms110_preamble_t pre;
    ms110_rate_t rate;
    ms110_interleave_t il;
    int dv = 0, rc = -1, joint_sure = 0;
    long nb;

    memset(out, 0, sizeof *out);
    if (!syms || !odd) { free(syms); free(odd); return -1; }

    nsyms = ms110_to_symbols2(x, n, carrier_hz, fs, sps, syms, odd, cap);

    /* Absolute carrier phase is never known at a real receiver, and a
     * frequency correction applied from sample 0 of an untriggered capture
     * leaves a constant rotation anyway. Recover it from the 288 known
     * acquisition symbols, which are the same for every rate and interleave. */
    /*
     * The phase reference and the pattern-error count both come from the
     * segment acquisition LOCKED to, which need not be the first one in the
     * record any more (locate_preamble() below starts the record at the
     * first preamble segment). The lock segment is the one acquisition
     * judged, and the first segment of a real transmission is the one most
     * likely to be damaged -- by the transmitter keying up or the receiver's
     * AGC settling. Measured: an off-air 600 bps burst reads D1/D2 4/6 with
     * 0 pattern errors at its lock segment and 7/7 at its first.
     */
    {
        size_t lock = g_lock_syms;
        if (lock + MS110_SEG_SYMS > nsyms) lock = 0;
        if (lock + MS110_ACQ_SYMS <= nsyms) {
            const ms110_cpx *ref = ms110_acq_ref();
            double cr = 0.0, ci = 0.0, theta;
            ms110_cpx rot;
            for (i = 0; i < MS110_ACQ_SYMS; i++) {
                ms110_cpx y = syms[lock + i];
                cr += creal(y) * creal(ref[i]) + cimag(y) * cimag(ref[i]);
                ci += cimag(y) * creal(ref[i]) - creal(y) * cimag(ref[i]);
            }
            theta = atan2(ci, cr);
            rot = cos(-theta) + sin(-theta) * I;
            for (i = 0; i < nsyms; i++) { syms[i] *= rot; odd[i] *= rot; }
        }
        if (ms110_read_preamble(syms + lock, nsyms - lock, &pre) != 0) goto done;
        /* Counted from the record start, as everything below expects. */
        pre.countdown += (int)(lock / MS110_SEG_SYMS);
    }
    if (!getenv("MS110_NO_JOINT")) {
        /*
         * The joint read always returns SOMETHING -- the largest of eight
         * energies is still a number on a signal that is not this waveform.
         * So it must agree with itself before it is believed: an assigned
         * Table XI code, and a countdown that fits inside the preamble that
         * code's interleave setting implies. Otherwise the single-segment
         * read stands, with whatever acceptance or rejection it led to
         * before. Measured need: the DIGI-VX hybrid recording joint-read as
         * "75 bps SHORT, countdown 22" -- 22 segments left of a 3-segment
         * preamble -- and was accepted on a candidate the old read rejected.
         */
        ms110_preamble_t jp = pre;
        ms110_rate_t jr; ms110_interleave_t ji; int jdv;
        double jbest, jsecond = 0.0;
        jbest = read_preamble_joint(syms, nsyms, &jp, &jsecond);
        if (ms110_rate_for(jp.d1, jp.d2, &jr, &ji, &jdv) == 0 &&
            jp.countdown < ms110_sync_segments(ji)) {
            pre = jp;
            /*
             * A joint countdown that beats its runner-up clearly OUTRANKS the
             * block-edge checks below. Those exist to catch a misread
             * countdown, from a few probe runs or Walsh sets at the block
             * edges; the joint read is the same question answered from up to
             * 72 count symbols. Measured after the joint read went in: the
             * only two bursts still failing on rows 9 and 10 in 300 000 bits
             * each had a CORRECT joint countdown (score 3.0e4 against 1.3e4)
             * that the edge check then moved by +3 and by -8 segments.
             * Genuine preambles measure 1.8x to 2.4x over the runner-up,
             * which is structural: the neighbouring count shares two of the
             * three count symbols.
             */
            if (jbest > 1.5 * (jsecond > 0.0 ? jsecond : 0.0)) joint_sure = 1;
        }
        else if (getenv("MS110_EQ_VERBOSE"))
            fprintf(stderr, "      joint preamble inconsistent, single-segment read kept\n");
    }
    if (ms110_rate_for(pre.d1, pre.d2, &rate, &il, &dv) != 0) goto done;

    /*
     * Acquisition correlates against the 288-symbol pattern present in EVERY
     * sync segment, so the lock can land on any segment. The C1-C3 countdown
     * says how many 200 ms segments remain, so the data phase begins
     * (countdown + 1) segments after the one we locked onto — NOT a fixed
     * preamble length after it. An AWGN loopback never catches this because it
     * always starts at segment 0.
     */
    out->pre           = pre;
    out->rate          = rate;
    out->il            = il;
    out->digital_voice = dv;
    out->preamble_syms = (size_t)(pre.countdown + 1) * MS110_SEG_SYMS;
    if (nsyms <= out->preamble_syms) goto done;

    /*
     * COUNTDOWN VERIFICATION via the D1/D2 block-edge probes (lab note 2ap).
     *
     * C1-C3 are three symbols a fade can eat, and a misread countdown starts
     * the data phase whole segments early or late. That error is INVISIBLE
     * to almost everything: 480 is a multiple of both the frame length and
     * the scrambler reset, so probes still land on probes in the right
     * scrambler phase; and an early start merely PREPENDS junk bytes to an
     * otherwise perfect decode — measured: 3 segments early gave exactly 22
     * bytes of junk, then the true payload, a genuine EOM and 144/144 flush
     * zeros. EOM and flush cannot arbitrate between shifts.
     *
     * The one thing a whole-segment shift cannot survive is the interleaver
     * BLOCK EDGE: the last two probe frames of each block carry the D1/D2
     * Walsh patterns instead of zeros, and a shift moves where those frames
     * are expected. Correlating the received symbols against the D1/D2
     * patterns at each candidate shift's expected edge positions pins the
     * true data start uniquely.
     */
    if (rate == MS110_RATE_75 && !joint_sure) {
        /*
         * COUNTDOWN VERIFICATION AT 75 bps via the Table Xb block edge
         * (lab note 2as). This rate sends no probes, so the D1/D2 check below
         * cannot run — and 75 bps is hit by the same misread countdown as the
         * other rates (the identical channel realisation fails both).
         *
         * Its block-edge marker is the Walsh table itself: every 32-symbol
         * set carries one dibit from Table Xa, EXCEPT the last set of each
         * interleaver block, which uses Table Xb. The two tables are mutually
         * ORTHOGONAL, so at the true alignment an exceptional set correlates
         * fully with one Xb pattern and with no Xa pattern; at any wrong
         * shift that set is an ordinary Xa set and the preference inverts.
         * Non-coherent per set, because the raw channel's phase is arbitrary.
         *
         * This is the only alignment evidence at this rate a segment shift
         * cannot fake — EOM+flush was measured gameable in both directions
         * (2ar). The cost is that a burst holds only a couple of block edges,
         * so the vote is few but each vote is strong.
         */
        int spb = ms110_block_symbols(il) / 32;
        uint8_t scv[MS110_SCRAMBLER_RESET];
        long best_sh = 0, sh;
        double best_sc = -1e30, sc0 = -1e30;
        {
            ms110_scrambler_t ds;
            int q;
            ms110_scrambler_reset(&ds);
            for (q = 0; q < MS110_SCRAMBLER_RESET; q++)
                scv[q] = ms110_scrambler_next(&ds);
        }
        for (sh = -8; sh <= 8; sh++) {
            long start = (long)out->preamble_syms + sh * (long)MS110_SEG_SYMS;
            long lim, si;
            double sc = 0.0;
            int nex = 0;
            if (start < (long)MS110_SEG_SYMS) continue;
            lim = (long)nsyms - start;
            if (lim < 32) continue;
            for (si = 0; (si + 1) * 32 <= lim; si++) {
                double be = -1.0, bn = -1.0;
                int pi, j;
                if ((si % spb) != spb - 1) continue;   /* only block edges */
                for (pi = 0; pi < 8; pi++) {
                    const uint8_t *pat = (pi < 4) ? ms110_w75_except[pi]
                                                  : ms110_w75_normal[pi - 4];
                    ms110_cpx acc = 0.0;
                    for (j = 0; j < 32; j++) {
                        long k = si * 32 + j;
                        int exp = (pat[j] + scv[k % MS110_SCRAMBLER_RESET]) & 7;
                        double ph = (double)exp * M_PI / 4.0;
                        acc += syms[start + k] * (cos(ph) - sin(ph) * I);
                    }
                    {
                        double m = cabs(acc);
                        if (pi < 4) { if (m > be) be = m; }
                        else        { if (m > bn) bn = m; }
                    }
                }
                sc += be - bn;
                nex++;
            }
            if (nex == 0) continue;
            sc /= (double)nex;
            if (getenv("MS110_EQ_VERBOSE"))
                fprintf(stderr, "      75 xb shift %+ld: %.3f (%d edges)\n",
                        sh, sc, nex);
            if (sh == 0) sc0 = sc;
            if (sc > best_sc) { best_sc = sc; best_sh = sh; }
        }
        /* Demanding, as at the other rates: a missed correction loses one
         * burst, a false one loses the row (2ap). */
        if (best_sh != 0 && best_sc > 0.0 && best_sc > sc0 + 2.0) {
            if (getenv("MS110_EQ_VERBOSE"))
                fprintf(stderr, "      75 bps countdown corrected %+ld segments "
                        "(Xb edge %.3f vs %.3f)\n", best_sh, best_sc, sc0);
            out->preamble_syms = (size_t)((long)out->preamble_syms
                                          + best_sh * (long)MS110_SEG_SYMS);
            if (nsyms <= out->preamble_syms) goto done;
        }
    }

    if (rate != MS110_RATE_75 && !joint_sure) {
        ms110_frame_shape_t fsh = ms110_frame_shape(rate);
        int flen = fsh.unknown + fsh.known;
        int fpb = ms110_block_symbols(il) / flen;
        long best_sh = 0, sh;
        double best_sc = -1e30, sc0 = 0.0;
        for (sh = -3; sh <= 3; sh++) {
            long start = (long)out->preamble_syms + sh * (long)MS110_SEG_SYMS;
            ms110_scrambler_t ds;
            double sc = 0.0;
            long k, lim;
            int cnt = 0;
            if (start < (long)MS110_SEG_SYMS) continue;
            lim = (long)nsyms - start;
            if (lim <= 0) continue;
            /*
             * NON-COHERENT per run: correlate each 16-symbol D1/D2 probe run
             * as a unit and take the magnitude. Coherent accumulation across
             * the burst measured ~0 at EVERY shift — the raw symbols carry
             * the full 5 ms / fading channel, whose phase destroys any sum
             * that crosses runs. Within one run the channel is effectively
             * constant, and the Walsh patterns' orthogonality means a wrong
             * shift (probes carrying zeros, not D1/D2) correlates to nothing.
             * The 75 bps detector needed the same fix for the same reason.
             */
            ms110_cpx acc = 0;
            ms110_scrambler_reset(&ds);
            for (k = 0; k < lim; k++) {
                uint8_t scv;
                long fr, pos;
                if ((k % MS110_SCRAMBLER_RESET) == 0) ms110_scrambler_reset(&ds);
                scv = ms110_scrambler_next(&ds);
                fr = (k / flen) % fpb;
                pos = k % flen;
                if (pos < fsh.unknown || pos >= fsh.unknown + 16) continue;
                if (fr == fpb - 2 || fr == fpb - 1) {
                    int d = (fr == fpb - 2) ? pre.d1 : pre.d2;
                    int exp = (ms110_sync_pattern[d][pos - fsh.unknown] + scv) & 7;
                    double ph = (double)exp * M_PI / 4.0;
                    acc += syms[start + k] * (cos(ph) - sin(ph) * I);
                    cnt++;
                    if (pos == fsh.unknown + 15) { sc += cabs(acc); acc = 0; }
                }
            }
            if (cnt < 16) continue;
            sc /= (double)cnt;
            if (getenv("MS110_EQ_VERBOSE"))
                fprintf(stderr, "      cd shift %+ld: edge corr %.3f (n=%d)\n",
                        sh, sc, cnt);
            if (sh == 0) sc0 = sc;
            if (sc > best_sc) { best_sc = sc; best_sh = sh; }
        }
        /*
         * DEMANDING criterion, measured both ways: the genuine misread won
         * 0.428 against 0.112 at the claimed start — nearly 4x — while at
         * low SNR (600/1200 at 7-11 dB) noisy edge scores drift to ~1.5x and
         * a permissive threshold moved bursts that were RIGHT, costing two
         * PASS rows before the regression suite caught it. Move only when
         * the evidence is overwhelming; a missed correction loses one burst,
         * a false one loses the row.
         */
        if (best_sh != 0 && best_sc > 0.3 && best_sc > 2.5 * (sc0 > 0.02 ? sc0 : 0.02)) {
            if (getenv("MS110_EQ_VERBOSE"))
                fprintf(stderr, "      countdown corrected %+ld segments "
                        "(block-edge corr %.3f vs %.3f)\n",
                        best_sh, best_sc, sc0);
            out->preamble_syms = (size_t)((long)out->preamble_syms
                                          + best_sh * (long)MS110_SEG_SYMS);
            if (nsyms <= out->preamble_syms) goto done;
        }
    }

    out->onair = malloc(nsyms);
    if (!out->onair) goto done;
    out->n_onair = nsyms;
    if (soft_enabled()) {
        soft = malloc(nsyms * sizeof *soft);
        rel  = malloc(nsyms * sizeof *rel);
        if (!soft || !rel) goto done;
    }

    /*
     * 75 bps is NOT equalized, and that is a measured decision rather than a
     * shortcut. The rate sends no probes at all, so the equalizer has nothing
     * known to anchor on in the data phase and ends up adapting on its own
     * per-symbol decisions -- at a per-symbol SNR far below where those
     * decisions mean anything, because 75 bps spends 32 symbols on each dibit.
     * It then destroys a signal the Walsh correlation recovers easily.
     *
     * Measured (tests/ms110soft.c, AWGN, byte errors out of 96):
     *
     *              14 dB   12 dB   10 dB    8 dB    4 dB    0 dB
     *   eq on        18      19       9       0      30      80
     *   eq off        0       0       0       0       0       0
     *
     * The 32-symbol Walsh set is worth ~15 dB of processing gain, which is
     * why this mode should be, and now is, the most robust in the set. This
     * is the answer to lab-note task 15: not "give 75 bps channel tracking"
     * but "stop equalizing a mode that has nothing to track and does not need
     * it". Multipath at 75 bps is still open.
     */
    if (equalize && rate == MS110_RATE_75) equalize = 0;

    if (equalize) {
        int8_t *map = malloc(nsyms);
        uint8_t *scr = malloc(nsyms);
        eval_ctx_t ctx;
        ms110_eq_cfg_t ecfg;
        if (!map || !scr) { free(map); free(scr); goto done; }
        ms110_known_symbol_map(pre.d1, pre.d2, rate, il, pre.countdown, map, nsyms);
        ms110_data_scrambler_seq(out->preamble_syms, scr, nsyms);

        /*
         * RESIDUAL-CARRIER REFINEMENT over the whole known preamble
         * (lab note 2aj). Acquisition's fine-frequency estimate comes from
         * phase advance across a 288-symbol window — 120 ms — and at 5 Hz
         * fading the channel itself rotates through that window, so fading
         * reads as carrier: measured error up to -3.1 Hz on a bench with
         * ZERO true offset, and the worst-offset realisation was the
         * worst-SER realisation. A 3 Hz residual spins the constellation 45
         * degrees every 10 ms, and the white-box test (tests/ms110dfe.c)
         * shows the equalizer handles the same channel at SER 0.009 when the
         * carrier is clean — the equalizer was never the problem.
         *
         * The refinement re-measures the slope over the ENTIRE known
         * preamble — up to 4.8 s at long interleave, forty times the
         * baseline — where zero-mean fading rotation averages out. Blocks of
         * 32 symbols keep the estimate unambiguous to +/-37 Hz, far beyond
         * any surviving error. Magnitude weighting discounts blocks in
         * fades. Applied unconditionally: at 1 Hz it is a no-op in practice
         * (error already +/-0.4 Hz) and there is nothing to switch on.
         */
        {
            size_t nb = out->preamble_syms / 32, b;
            if (nb >= 3) {
                ms110_cpx prev = 0, acc = 0;
                double fres;
                for (b = 0; b < nb; b++) {
                    ms110_cpx c = 0;
                    size_t k0 = b * 32, k;
                    for (k = k0; k < k0 + 32 && k < nsyms; k++) {
                        if (map[k] < 0) continue;
                        {
                            double ph = -(double)map[k] * M_PI / 4.0;
                            c += syms[k] * (cos(ph) + sin(ph) * I);
                        }
                    }
                    if (b > 0) acc += c * conj(prev);
                    prev = c;
                }
                fres = atan2(cimag(acc), creal(acc)) /
                       (2.0 * M_PI * (32.0 / MS110_SYMBOL_RATE));
                if (fres > -40.0 && fres < 40.0 && (fres > 0.05 || fres < -0.05)) {
                    double dphi = -2.0 * M_PI * fres / MS110_SYMBOL_RATE;
                    ms110_cpx rot = 1.0, step = cos(dphi) + sin(dphi) * I;
                    for (i = 0; i < nsyms; i++) {
                        syms[i] *= rot;
                        odd[i]  *= rot;
                        rot *= step;
                        if ((i & 0x3FF) == 0x3FF)
                            rot /= cabs(rot);        /* renormalise phasor */
                    }
                    if (getenv("MS110_EQ_VERBOSE"))
                        fprintf(stderr, "      residual carrier refined by %+.2f Hz\n", fres);
                }
            }
        }
        ctx.preamble_syms = out->preamble_syms;
        ctx.rate = rate;
        ctx.il = il;
        ms110_eq_get_default(&ecfg);
        /* Table VII: bits fetched per channel symbol -> how many phases the
         * data can legally occupy once the scrambler rotation is removed. */
        ecfg.constel_order = 1 << ms110_bits_per_symbol(rate);
        if (getenv("MS110_NO_CONSTEL")) ecfg.constel_order = 0;   /* A/B switch */

        /*
         * WINDOWED equalization (lab note 2x). The equalizer picks one
         * profile and one decision set per CALL, scored once — and over a
         * long-interleave burst (~14.4 s) of 1 Hz fading the channel is not
         * one channel, so no single choice fits it. Measured: LONG interleave
         * ran three times WORSE than short on the identical channel, which is
         * backwards, and the per-burst global choice is why.
         *
         * So long bursts are equalized in windows sized like a SHORT-
         * interleave burst — the length at which the same equalizer measures
         * SER 0.045 on this channel — and each window makes its own choice.
         * The machinery is exactly ms110late's: sync-on-data equalizes
         * arbitrary slices anchored only on data-phase probes, validated 9/9
         * against ground truth. Window 0 keeps the preamble as training;
         * later windows carry `lap` symbols of warm-up whose output is
         * discarded, so the DFE state at each seam is settled.
         *
         * The whole-burst eval callback (re-encode BER of the full decode) is
         * NOT used for window passes: it is saturated at the random floor at
         * exactly the SNRs where windows matter (lab note 2w), and a window
         * cannot be judged by a burst it has mostly not decoded. Windows are
         * scored on their own probe symbols, as in late entry.
         *
         * MS110_EQ_WIN=0 disables (whole-burst, old behaviour); any other
         * value overrides the window length in symbols.
         */
        {
            /*
             * Windowing is OFF by default: it was built on the 2x hypothesis
             * (one global equalizer choice cannot fit 14 s of fading) and
             * MEASURED WORSE than whole-burst on row 3 — 4.38e-1 windowed
             * against 4.00e-1 whole-burst with identical weighting. The
             * truth-scored SER explains why the hypothesis failed: long and
             * short bursts see nearly the SAME symbol error rate (0.176 vs
             * 0.134), so the global choice was never the differentiator;
             * short interleave was winning by error CONTAINMENT. Kept behind
             * MS110_EQ_WIN because the machinery is correct and cheap.
             */
            size_t win = 0, lap = 480;
            const char *we = getenv("MS110_EQ_WIN");
            if (we) win = (size_t)atol(we);
            if (win > 0 && nsyms > out->preamble_syms + win + win / 2) {
                /* Window output lands in scratch; only the settled part past
                 * the warm-up is copied out. Writing windows directly into
                 * the output arrays would let each window's UNSETTLED warm-up
                 * clobber the previous window's finished tail — the exact
                 * seam corruption the overlap exists to prevent. */
                size_t wcap = out->preamble_syms + win + lap + 8;
                uint8_t   *wtri  = malloc(wcap);
                ms110_cpx *wsoft = soft ? malloc(wcap * sizeof *wsoft) : NULL;
                double    *wrel  = rel  ? malloc(wcap * sizeof *wrel)  : NULL;
                size_t start = 0;
                if (!wtri || (soft && !wsoft) || (rel && !wrel)) {
                    free(wtri); free(wsoft); free(wrel);
                    free(map); free(scr); goto done;
                }
                while (start < nsyms) {
                    size_t ws, wlen, keep;
                    if (start == 0) { ws = 0; keep = 0; wlen = out->preamble_syms + win; }
                    else            { ws = start - lap; keep = lap; wlen = lap + win; }
                    if (ws + wlen > nsyms) wlen = nsyms - ws;
                    if (keep >= wlen) break;
                    ms110_equalize_cfg(syms + ws, odd + ws, wlen, map + ws,
                                       scr + ws, &ecfg, wtri,
                                       wsoft, wrel);
                    memcpy(out->onair + ws + keep, wtri + keep, wlen - keep);
                    if (soft) memcpy(soft + ws + keep, wsoft + keep,
                                     (wlen - keep) * sizeof *soft);
                    if (rel)  memcpy(rel + ws + keep, wrel + keep,
                                     (wlen - keep) * sizeof *rel);
                    start = ws + wlen;
                }
                free(wtri); free(wsoft); free(wrel);
            } else {
                ms110_eq_set_eval(eval_candidate, &ctx);
                ms110_equalize_cfg(syms, odd, nsyms, map, scr, &ecfg,
                                   out->onair, soft, rel);
                ms110_eq_set_eval(NULL, NULL);
            }
        }
        /*
         * PROBE-MEASURED reliability (lab note 2x). Truth-scored SER showed
         * the equalizer's output is BIMODAL on a fading burst: stretches
         * near-perfect and stretches destroyed at ~50% SER, averaging 0.18.
         * Short interleave contains the destroyed stretches (their blocks die
         * alone); long interleave spreads them evenly and pushes the WHOLE
         * stream just past the Viterbi threshold — which is how long measured
         * three times worse than short on the identical channel.
         *
         * The fix is to tell the decoder which stretches to distrust, and the
         * burst carries ground truth for that: the PROBE symbols. In a
         * destroyed stretch the recovered probes disagree with their known
         * values at the random rate (~7/8); in a clean stretch they agree.
         * Unlike the equalizer-internal |h|^2/s2 (measured spread 3e-289..48,
         * unusable) this is bounded, externally measured, and cannot be fooled
         * by the equalizer's own confidence.
         *
         * Window: 480 symbols = 0.2 s, ten frames at 2400 — inside a 1 Hz
         * fade, holding ~160 probe symbols, enough to estimate a rate.
         */
        if (rel) {
            /* Swept twice: 240 best of 240/480/960 at 1 Hz (2y), then 96 best
             * of 240/120/96/60 at 5 Hz (row 4: 1.01e-1 -> 6.9e-2) with the
             * 1 Hz PASS rows unchanged at 96 — the fade at 5 Hz is ~0.1 s and
             * the window must sit inside it. 96 symbols = 40 ms, ~32 probes
             * at 2400: still enough to estimate a rate. */
            size_t RW = 96;
            { const char *e = getenv("MS110_RELWIN"); if (e) RW = (size_t)atol(e); }
            if (RW < 48) RW = 48;
            size_t w0;
            for (w0 = 0; w0 < nsyms; w0 += RW) {
                size_t w1 = w0 + RW < nsyms ? w0 + RW : nsyms, k;
                long known = 0, wrong = 0;
                double err, w;
                for (k = w0; k < w1; k++) {
                    if (map[k] < 0) continue;
                    known++;
                    /*
                     * Judge the SOFT symbol, never out->onair: at known
                     * positions the equalizer substitutes the training value
                     * into its output, so onair agrees with the map BY
                     * CONSTRUCTION and the first version of this loop measured
                     * exactly nothing (min=max=1.0). soft[] carries the
                     * equalized symbol before that substitution — the only
                     * honest record of how the probe actually came through.
                     */
                    if (ms110_tribit(soft[k]) != map[k]) wrong++;
                }
                if (known < 8) continue;        /* keep the equalizer's word */
                err = (double)wrong / (double)known;
                /*
                 * err -> weight via the effective SNR the error rate implies,
                 * which is roughly -ln(p) for the Q-function tail, so
                 * ln(random/p). Linear (1 - err/0.875) was measured first and
                 * moved the row only 4.58e-1 -> 3.99e-1: it hands a stretch at
                 * 60% probe error a weight of 0.31, when the LLRs from such a
                 * stretch are worth essentially nothing. Only ratios matter
                 * downstream (the backend normalises to mean 1).
                 */
                if (err < 0.005) err = 0.005;
                if (err > 0.87)  err = 0.87;
                w = log(0.875 / err);
                if (w < 0.02) w = 0.02;
                for (k = w0; k < w1; k++) rel[k] *= w;
            }
        }
        free(map); free(scr);
    } else {
        for (i = 0; i < nsyms; i++) {
            out->onair[i] = (uint8_t)ms110_tribit(syms[i]);
            if (soft) soft[i] = syms[i];
            if (rel)  rel[i]  = 1.0;
        }
    }

    /* MS110_SOFTDUMP=<path>: write the equalized soft symbols + known map,
     * one "re im map scr" line per symbol. Diagnostic for lab note 2ao. */
    if (soft) {
        const char *e = getenv("MS110_SOFTDUMP");
        if (e) {
            FILE *f = fopen(e, "w");
            if (f) {
                int8_t *m2 = malloc(nsyms);
                uint8_t *s2 = malloc(nsyms);
                if (m2 && s2) {
                    ms110_known_symbol_map(pre.d1, pre.d2, rate, il,
                                           pre.countdown, m2, nsyms);
                    ms110_data_scrambler_seq(out->preamble_syms, s2, nsyms);
                    for (i = 0; i < nsyms; i++)
                        fprintf(f, "%.6f %.6f %d %d\n",
                                creal(soft[i]), cimag(soft[i]),
                                (int)m2[i], (int)s2[i]);
                }
                free(m2); free(s2);
                fclose(f);
            }
        }
    }

    out->bytes = malloc(nsyms + 8);
    if (!out->bytes) goto done;
    /*
     * Soft decisions when we have the equalized symbols, hard otherwise. The
     * hard path is kept rather than deleted: it is what every measurement in
     * the lab notes up to 12 Aug 2026 was made with, and the two must agree
     * byte-for-byte at high SNR or the soft plumbing is wrong somewhere.
     */
    if (soft) {
        /* 75 bps: combine every resolvable path instead of the one the lock
         * landed on (soft.c, lab note 2aw). MS110_NO_RAKE=1 for A/B. */
        double *w75 = NULL;
        size_t w75_sets = 0;
        if (rate == MS110_RATE_75 && !getenv("MS110_NO_RAKE")) {
            size_t cap_sets = nsyms / 32 + 1;
            w75 = malloc(2 * cap_sets * sizeof *w75);
            if (w75)
                w75_sets = ms110_w75_rake(syms, odd, nsyms, out->preamble_syms,
                                          il, w75, cap_sets);
        }
        nb = ms110_backend_soft_w75(soft, rel, nsyms, out->preamble_syms, rate, il,
                                    out->bytes, nsyms + 8, &out->saw_eom,
                                    &out->flush_zeros, &out->flush_len,
                                    &out->ber_estimate,
                                    w75_sets ? w75 : NULL, w75_sets);
        free(w75);
    } else
        nb = ms110_backend(out->onair, nsyms, out->preamble_syms, rate, il,
                           out->bytes, nsyms + 8, &out->saw_eom,
                           &out->flush_zeros, &out->flush_len, &out->ber_estimate);
    out->n_bytes = (nb > 0) ? (size_t)nb : 0;

    /*
     * TURBO PASS (lab note 2ac). One iteration of decision-feedback
     * equalization at the BURST level: re-encode the decoded bytes through
     * the library's own transmitter, which reproduces the entire on-air
     * symbol stream — preamble, framing, probes, EOM, flush, both scramblers
     * — and hand that stream to the equalizer as KNOWN symbols. The second
     * pass then trains on every symbol instead of one probe in three, which
     * is exactly what carries it through the fades that starved the first
     * pass.
     *
     * At the SNRs where this matters the first decode is already mostly
     * right (5e-4 at 18 dB), so the re-encoded training is ~99.9% correct.
     * The guards are for when it is not:
     *   - only attempted when the first pass found a real EOM and its
     *     re-encode BER shows actual signal (< 0.2);
     *   - the second result REPLACES the first only if its re-encode BER is
     *     strictly better. A garbage first decode trains a garbage second
     *     pass, and keep-the-better makes that harmless.
     *
     * MS110_NO_TURBO=1 disables, for A/B.
     */
    /*
     * Iterated: each round retrains on the previous round's decode, so the
     * training gets cleaner as long as the decode does. Round 2 exists for a
     * measured reason — after round 1 the residue is a handful of bits in a
     * couple of bursts (row 6: bursts of 7 and 2 bit errors), i.e. training
     * that is 99.99% right, which is exactly when one more pass is cheapest
     * and most likely to finish the job. Stops as soon as a round fails to
     * improve; three rounds is a cap, not a target.
     */
    if (soft && equalize && !getenv("MS110_NO_TURBO")) {
      int turbo_it;
      /*
       * Structural knowns — probes and preamble — are payload-INDEPENDENT:
       * the re-encoded stream is right there no matter how wrong the decode
       * was. Only data-derived positions can carry poison, so only they are
       * candidates for confidence blanking below.
       */
      int8_t *smap = malloc(nsyms);
      if (smap)
          ms110_known_symbol_map(pre.d1, pre.d2, rate, il, pre.countdown,
                                 smap, nsyms);
      {
          static int tmax = -1;
          if (tmax < 0) {
              const char *e = getenv("MS110_TURBO_MAX");
              /* 5, not 3: at 5 Hz the cascade needs the extra rounds --
               * row 4 measured 1.19e-2 / 0 / 0 at 3 / 5 / 8 (2an). Each
               * round only runs while the re-encode BER improves, so the
               * cap costs nothing where convergence is quick. */
              tmax = e ? atoi(e) : 5;
          }
      for (turbo_it = 0; turbo_it < tmax; turbo_it++) {
        double ber_before = out->ber_estimate;
        /*
         * EOM is NOT required (lab note 2aj). The white-box test showed
         * decision-aided estimation is what unlocks fading channels (0.009
         * against probe-only's 0.29 at 5 Hz), and a partially-wrong decode
         * still re-encodes into mostly-right training: the TX chain maps a
         * shared payload prefix to a shared symbol prefix, so even a decode
         * that ran past the true EOM trains every block before the
         * divergence. The keep-better guard already makes a bad round
         * harmless. Requiring the EOM had gated the turbo out of exactly the
         * rows where it is needed most — no burst at BER 1e-1 ever shows one.
         */
        if (getenv("MS110_TURBO_TRACE"))
            fprintf(stderr, "      turbo round %d: entry reBER %.3f bytes %zu %s\n",
                    turbo_it, out->ber_estimate, out->n_bytes,
                    (out->n_bytes > 0 && out->ber_estimate >= 0.0 &&
                     out->ber_estimate < 0.2) ? "ENTER" : "BLOCKED");
        {
            static double gate = -1.0;
            if (gate < 0.0) {
                const char *e = getenv("MS110_TURBO_GATE");
                gate = e ? atof(e) : 0.2;
            }
            if (!(out->n_bytes > 0 &&
                  out->ber_estimate >= 0.0 && out->ber_estimate < gate))
                break;
        }
       {
        ms110_tx_cfg_t txc;
        uint8_t *txs = NULL;
        size_t ntx;

        ms110_tx_cfg_init(&txc);
        txc.rate = rate;
        txc.interleave = il;
        txc.digital_voice = dv;
        ntx = ms110_tx_symbols(out->bytes, out->n_bytes, &txc, &txs);
        if (ntx) {
            /* The TX emits the FULL preamble; the capture may hold fewer
             * segments. Align by the countdown so symbol 0 of the capture
             * meets its counterpart in the regenerated stream. */
            long off = (long)((size_t)ms110_sync_segments(il) * MS110_SEG_SYMS)
                     - (long)out->preamble_syms;
            int8_t *map2 = malloc(nsyms);
            uint8_t *scr2 = malloc(nsyms);
            uint8_t *tri2 = malloc(nsyms);
            uint8_t *bytes2 = malloc(nsyms + 8);
            ms110_cpx *soft2 = malloc(nsyms * sizeof *soft2);
            double *rel2 = malloc(nsyms * sizeof *rel2);
            if (map2 && scr2 && tri2 && bytes2 && soft2 && rel2) {
                ms110_eq_cfg_t ecfg2;
                long nb2;
                int eom2 = 0, fz2 = 0, fl2 = 0;
                double ber2 = -1.0;
                for (i = 0; i < nsyms; i++) {
                    long j = (long)i + off;
                    map2[i] = (j >= 0 && j < (long)ntx) ? (int8_t)txs[j] : -1;
                }
                /*
                 * CONFIDENCE BLANKING (lab note 2ak). Training the second
                 * pass on every re-encoded symbol fixed-points at ~0.1 BER
                 * on the 5 Hz rows: 10% of the training is poison, the aided
                 * estimate degrades to match, and the iteration goes nowhere.
                 * The reliability stream already knows WHERE the poison is —
                 * the LLR regions it weighted to near-erasure are the ones
                 * whose decoded bits are least trustworthy. Blank those
                 * positions back to unknown so the estimator interpolates
                 * across them instead of believing them. Structural knowns
                 * (probes, preamble) are never blanked — they are payload-
                 * independent and right regardless of the decode.
                 */
                {
                    static double thr = -2.0;
                    if (thr < -1.0) {
                        const char *e = getenv("MS110_TURBO_BLANK");
                        /*
                         * DEFAULT OFF: measured neutral at 0.25 and WORSE at
                         * 0.35+ on row 4 (1.01e-1 -> 1.55e-1). The decode's
                         * errors are interleaver-spread, so every window
                         * holds some poison and blanking the low-confidence
                         * tail removes good training in the same stroke —
                         * the estimator then interpolates across gaps it
                         * needed to track through. Kept behind the knob
                         * because the mechanism is right even though this
                         * cut of it is not; see lab note 2ak.
                         */
                        thr = e ? atof(e) : 0.0;
                    }
                    if (thr > 0.0 && rel && smap) {
                        double mean = 0.0;
                        size_t nd = 0;
                        for (i = out->preamble_syms; i < nsyms; i++)
                            if (smap[i] < 0) { mean += rel[i]; nd++; }
                        if (nd) mean /= (double)nd;
                        if (mean > 0.0)
                            for (i = out->preamble_syms; i < nsyms; i++)
                                if (smap[i] < 0 && map2[i] >= 0 &&
                                    rel[i] < thr * mean)
                                    map2[i] = -1;
                    }
                }
                ms110_data_scrambler_seq(out->preamble_syms, scr2, nsyms);
                ms110_eq_get_default(&ecfg2);
                ecfg2.constel_order = 1 << ms110_bits_per_symbol(rate);
                ms110_equalize_cfg(syms, odd, nsyms, map2, scr2, &ecfg2,
                                   tri2, soft2, rel2);
                /* Reliability from the regenerated knowns, same log map as
                 * the first pass — every position is measurable now. */
                {
                    const size_t RW = 96;   /* match first-pass window (2am) */
                    size_t w0;
                    for (w0 = 0; w0 < nsyms; w0 += RW) {
                        size_t w1 = w0 + RW < nsyms ? w0 + RW : nsyms, k2;
                        long known = 0, wrong = 0;
                        double errr, w;
                        for (k2 = w0; k2 < w1; k2++) {
                            if (map2[k2] < 0) continue;
                            known++;
                            if (ms110_tribit(soft2[k2]) != map2[k2]) wrong++;
                        }
                        if (known < 8) continue;
                        errr = (double)wrong / (double)known;
                        if (errr < 0.005) errr = 0.005;
                        if (errr > 0.87)  errr = 0.87;
                        w = log(0.875 / errr);
                        if (w < 0.02) w = 0.02;
                        for (k2 = w0; k2 < w1; k2++) rel2[k2] *= w;
                    }
                }
                nb2 = ms110_backend_soft(soft2, rel2, nsyms, out->preamble_syms,
                                         rate, il, bytes2, nsyms + 8,
                                         &eom2, &fz2, &fl2, &ber2);
                if (nb2 > 0 && ber2 >= 0.0 && ber2 < out->ber_estimate) {
                    memcpy(out->bytes, bytes2, (size_t)nb2);
                    out->n_bytes      = (size_t)nb2;
                    out->saw_eom      = eom2;
                    out->flush_zeros  = fz2;
                    out->flush_len    = fl2;
                    out->ber_estimate = ber2;
                    /* Next round blanks on THIS round's confidence. */
                    memcpy(rel, rel2, nsyms * sizeof *rel);
                }
            }
            free(map2); free(scr2); free(tri2); free(bytes2);
            free(soft2); free(rel2);
        }
        free(txs);
       }
        if (!(out->ber_estimate < ber_before)) break;   /* no gain: stop */
      }
      }
      free(smap);
    }
    rc = 0;

done:
    free(syms); free(odd); free(soft); free(rel);
    if (rc != 0) ms110_decode_free(out);
    return rc;
}

static int decode_at(const ms110_cpx *x, size_t n, long from, double freq_hz,
                     double carrier_hz, double fs, int sps, int equalize,
                     ms110_decode_t *out)
{
    size_t len = n - (size_t)from;
    ms110_cpx *work = malloc(len * sizeof *work);
    int rc;
    if (!work) return -1;
    memcpy(work, x + from, len * sizeof *work);
    ms110_derotate(work, len, freq_hz, fs);
    rc = ms110_decode_record(work, len, carrier_hz, fs, sps, equalize, out);
    free(work);
    return rc;
}

/*
 * LOCATE THE PREAMBLE from all of it (lab note 2aw).
 *
 * Acquisition's best candidate can be ANY sync segment, including the last
 * one or two -- and from there the countdown has to be read out of whatever
 * little preamble remains. So before decoding, look BACK: take symbols from
 * up to 23 segments ahead of the lock (the most a long-interleave preamble
 * can extend that way), and score every hypothesis "the data phase starts at
 * slot D" against the count symbols of all the slots it predicts, exactly as
 * read_preamble_joint() does. Slots that turn out to be before the burst, or
 * beyond a short preamble, contribute zero-mean noise and nothing else.
 *
 * Returns 0 and the sample offset of the first preamble segment in *start,
 * or -1 to leave the caller on its single-segment path.
 */
static int locate_preamble(const ms110_cpx *x, size_t n, long from, double freq_hz,
                           double carrier_hz, double fs, int sps, long *start)
{
    enum { MAXSLOT = 50 };
    long seg = (long)MS110_SEG_SYMS * sps;
    long k = from / seg, back0, D, bestD = -1;
    size_t len, cap, nsyms;
    ms110_cpx *work = NULL, *ev = NULL, *od = NULL;
    float (*e)[5][8] = NULL;
    int nslots, j, c, v, i, rc = -1, segments;
    double best = -1e300;
    ms110_rate_t rate;
    ms110_interleave_t il;
    int dv;

    if (k > 23) k = 23;
    back0 = from - k * seg;
    len = n - (size_t)back0;
    {
        size_t want = (size_t)((k + 26) * seg);
        if (len > want) len = want;
    }
    cap = len / (size_t)sps + 2;
    work = malloc(len * sizeof *work);
    ev = malloc(cap * sizeof *ev);
    od = malloc(cap * sizeof *od);
    e = malloc(MAXSLOT * sizeof *e);
    if (!work || !ev || !od || !e) goto done;
    memcpy(work, x + back0, len * sizeof *work);
    ms110_derotate(work, len, freq_hz, fs);
    nsyms = ms110_to_symbols2(work, len, carrier_hz, fs, sps, ev, od, cap);
    nslots = (int)(nsyms / MS110_SEG_SYMS);
    if (nslots > MAXSLOT) nslots = MAXSLOT;
    if (nslots <= k) goto done;

    for (j = 0; j < nslots; j++)
        for (c = 0; c < 5; c++) {
            const ms110_cpx *blk = ev + (size_t)j * MS110_SEG_SYMS + (size_t)(9 + c) * 32;
            for (v = 0; v < 8; v++) {
                ms110_cpx acc = 0.0;
                for (i = 0; i < 32; i++) {
                    double ph = -(double)((ms110_sync_pattern[v][i] + ms110_sync_scramble[i]) & 7)
                                * M_PI / 4.0;
                    acc += blk[i] * (cos(ph) + sin(ph) * I);
                }
                e[j][c][v] = (float)(creal(acc) * creal(acc) + cimag(acc) * cimag(acc));
            }
        }

    /* The lock slot k is preamble, so the data starts 1..24 slots after it. */
    for (D = k + 1; D <= k + 24; D++) {
        double sc = 0.0;
        long j0 = D - 24;
        if (j0 < 0) j0 = 0;
        for (j = (int)j0; j < D && j < nslots; j++) {
            int cs[3];
            ms110_count_symbols((int)(D - 1 - j), &cs[0], &cs[1], &cs[2]);
            for (c = 0; c < 3; c++) {
                double others = 0.0;
                for (v = 4; v < 8; v++) if (v != cs[c]) others += e[j][2 + c][v];
                sc += e[j][2 + c][cs[c]] - others / 3.0;
            }
        }
        if (sc > best) { best = sc; bestD = D; }
    }
    if (bestD < 0 || !(best > 0.0)) goto done;

    /* Interleave decides how long the preamble is; D1/D2 from the last
     * three slots, which are preamble at either setting. */
    {
        double d1e[8] = {0}, d2e[8] = {0};
        int b1 = 0, b2 = 0;
        for (j = (int)(bestD > 3 ? bestD - 3 : 0); j < bestD && j < nslots; j++)
            for (v = 0; v < 8; v++) { d1e[v] += e[j][0][v]; d2e[v] += e[j][1][v]; }
        for (v = 1; v < 8; v++) {
            if (d1e[v] > d1e[b1]) b1 = v;
            if (d2e[v] > d2e[b2]) b2 = v;
        }
        if (ms110_rate_for(b1, b2, &rate, &il, &dv) != 0) goto done;
        segments = ms110_sync_segments(il);
        if (getenv("MS110_EQ_VERBOSE"))
            fprintf(stderr, "      locate: lock slot %ld, data at slot %ld (score %.3g), "
                    "D1/D2 %d/%d, %d-segment preamble\n", k, bestD, best, b1, b2, segments);
    }
    {
        long first = bestD - segments;
        if (first < 0) first = 0;            /* capture began mid-preamble */
        *start = back0 + first * seg;
    }
    rc = 0;
done:
    free(work); free(ev); free(od); free(e);
    return rc;
}

int ms110_decode_from(const ms110_cpx *x, size_t n, long from, double freq_hz,
                      double carrier_hz, double fs, int sps, int equalize,
                      ms110_decode_t *out, long *burst_start)
{
    ms110_decode_t back;
    int segments;
    long shift;

    memset(&back, 0, sizeof back);
    if (from < 0) from = 0;
    if ((size_t)from >= n) return -1;

    if (!getenv("MS110_NO_JOINT")) {
        long at = from;
        if (locate_preamble(x, n, from, freq_hz, carrier_hz, fs, sps, &at) == 0) {
            int rc;
            g_lock_syms = (size_t)((from - at) / sps);
            rc = decode_at(x, n, at, freq_hz, carrier_hz, fs, sps, equalize, out);
            g_lock_syms = 0;
            if (rc == 0) {
                if (burst_start) *burst_start = at;
                return 0;
            }
        }
    }

    if (decode_at(x, n, from, freq_hz, carrier_hz, fs, sps, equalize, out) != 0)
        return -1;
    if (burst_start) *burst_start = from;

    segments = ms110_sync_segments(out->il);
    if (out->pre.countdown >= segments - 1) return 0;      /* already segment 0 */

    shift = (long)(segments - 1 - out->pre.countdown) * MS110_SEG_SYMS * sps;
    if (from - shift < 0) return 0;

    if (decode_at(x, n, from - shift, freq_hz, carrier_hz, fs, sps, equalize, &back) == 0
        && back.pre.countdown == segments - 1
        && back.pre.d1 == out->pre.d1 && back.pre.d2 == out->pre.d2
        && back.pre.pattern_errors <= out->pre.pattern_errors) {
        ms110_decode_free(out);
        *out = back;
        if (burst_start) *burst_start = from - shift;
    } else {
        ms110_decode_free(&back);
    }
    return 0;
}
