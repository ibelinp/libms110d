/*
 * libms110 — soft-decision back end.
 * Copyright (c) 2026 Pieter Ibelings. SPDX-License-Identifier: MIT
 *
 * The hard back end in decode.c throws away everything except which
 * constellation point was nearest. That costs roughly 2 dB on AWGN and more on
 * a fading channel, where the magnitude of a symbol says how much that symbol
 * should be trusted -- information the interleaver then spreads across the
 * whole block, which is exactly where a decoder can use it.
 *
 * Table XVI is measured over Watterson channels. A perfect equalizer feeding a
 * hard decoder still misses the published targets by about that margin, so
 * this is a prerequisite for the gate rather than an optimisation.
 *
 * Same chain as ms110_backend(), carrying log-likelihood ratios instead of
 * bits:
 *
 *   descramble   rotation by -scr*45 degrees, on the complex symbol
 *   deframe      unchanged, it is a selection
 *   inverse MGD  per-bit LLR by max-log over the legal constellation
 *   deinterleave unchanged, it is a permutation -- of doubles now
 *   de-repeat    SUM the LLRs (optimal combining; the hard path votes)
 *   Viterbi      correlation metric over the same K=7 trellis
 *
 * LLR sign convention throughout: POSITIVE means the bit is more likely 1.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#include "dsp.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define BIG 1e18

/* ---------------------------------------------------------------- mapping */

/*
 * Per-bit LLRs for one descrambled symbol, by max-log over the constellation
 * the rate can legally produce (Table VII): 8 phases at 3 bits, 0/2/4/6 at
 * 2 bits, 0/4 at 1 bit. Restricting the hypothesis set is not an optimisation
 * -- offering a 3-bit decoder eight points when the transmitter can only send
 * two would invent information.
 */
static void symbol_llr(ms110_cpx z, int bps, double *llr)
{
    int nv = 1 << bps, v, b;
    double d[8];

    for (v = 0; v < nv; v++) {
        int tri = (bps == 3) ? ms110_mgd3[v]
                : (bps == 2) ? ms110_mgd2[v] * 2
                             : v * 4;
        double ph = (double)tri * M_PI / 4.0;
        double dr = creal(z) - cos(ph), di = cimag(z) - sin(ph);
        d[v] = dr * dr + di * di;
    }
    /* bit 0 is the MSB of v, matching the order the hard path pushes bits. */
    for (b = 0; b < bps; b++) {
        double best0 = BIG, best1 = BIG;
        int shift = bps - 1 - b;
        for (v = 0; v < nv; v++) {
            if ((v >> shift) & 1) { if (d[v] < best1) best1 = d[v]; }
            else                  { if (d[v] < best0) best0 = d[v]; }
        }
        llr[b] = best0 - best1;          /* positive -> nearer a 1 */
    }
}

/*
 * 75 bps: a dibit is sent as one of four 32-symbol Walsh sets, so the natural
 * soft statistic is the correlation against each set, not a per-symbol slice.
 * The patterns are BPSK (values 0 and 4), so the correlation is real.
 *
 * This is the only soft metric available at 75 bps and it matters more here
 * than anywhere else: the rate carries no probes, so the equalizer has nothing
 * to track with (lab-note task 15) and the raw symbols are all the receiver
 * gets.
 */
static void walsh_llr(const ms110_cpx *set, int is_last, double *llr)
{
    double score[4];
    int pi, j, b;
    uint8_t mgd2_inv[4];

    for (j = 0; j < 4; j++) mgd2_inv[ms110_mgd2[j]] = (uint8_t)j;

    /*
     * NON-COHERENT correlation: accumulate the complex product and take the
     * MAGNITUDE. The four Walsh sequences are orthogonal, so a constant phase
     * error across the 32-symbol set rotates the right answer's correlation
     * without shrinking it, and leaves the wrong ones at zero.
     *
     * Taking creal() instead -- which is what this did first -- silently
     * assumes the set arrives with zero residual phase. It measured 0 byte
     * errors at 14 dB and 50 at 12 dB, a cliff far too sharp for a mode with
     * 32x spreading, because any leftover rotation tips the energy into the
     * imaginary part and the correlation collapses. 75 bps is exactly where
     * that bites: it sends no probes, so nothing upstream has pinned the
     * phase (lab-note task 15).
     */
    for (pi = 0; pi < 4; pi++) {
        const uint8_t *pat = is_last ? ms110_w75_except[pi] : ms110_w75_normal[pi];
        ms110_cpx acc = 0.0 + 0.0 * I;
        for (j = 0; j < 32; j++) acc += set[j] * (pat[j] == 0 ? 1.0 : -1.0);
        score[pi] = cabs(acc);
    }
    for (b = 0; b < 2; b++) {
        double best0 = -BIG, best1 = -BIG;
        for (pi = 0; pi < 4; pi++) {
            int v = mgd2_inv[pi];                 /* pattern -> dibit value */
            if ((v >> (1 - b)) & 1) { if (score[pi] > best1) best1 = score[pi]; }
            else                    { if (score[pi] > best0) best0 = score[pi]; }
        }
        llr[b] = best1 - best0;
    }
}

/* ------------------------------------------------------------ 75 bps RAKE */

/*
 * 75 bps over multipath: a non-coherent RAKE (lab note 2aw).
 *
 * walsh_llr() above correlates each 32-symbol set at ONE timing -- the one
 * acquisition locked to. On a two-path channel that hears one path and treats
 * the other as interference, so the rate with the most processing gain in the
 * waveform had no path diversity at all: whenever the path it sat on faded,
 * the set was lost, however strong the other path was at that instant.
 * Measured on Table XVI's 5 ms / 5 Hz row at 2 dB: about one burst in ten
 * decoded to garbage.
 *
 * The spreading is what makes the fix cheap. A Walsh set correlated at delay
 * d picks out the path at delay d and suppresses every other path by the
 * 32-symbol processing gain, so each resolvable path gives its own
 * independent look at the same dibit and needs no channel estimate, no
 * equalizer and no phase reference to use:
 *
 *   fingers   every half symbol across +/- MS110_RAKE_SPAN symbols
 *   profile   mean correlation energy per finger over the whole burst; the
 *             median finger is noise (two paths occupy a handful of the 129
 *             fingers), which gives the noise variance with no side channel
 *   select    local maxima of the profile that clear the noise floor
 *   combine   square-law, weighted g/(1+g) per finger (g = that finger's mean
 *             SNR) -- the likelihood for a Rayleigh-faded path of known mean
 *             power, so a weak finger adds what it knows and not its noise
 *
 * Returns the number of sets written (two LLRs per set, same sign convention
 * and bit order as walsh_llr), or 0 if it cannot run.
 */
#define MS110_RAKE_SPAN 32          /* symbols either side: +/-13.3 ms */

size_t ms110_w75_rake(const ms110_cpx *even, const ms110_cpx *odd, size_t n,
                      size_t preamble_syms, ms110_interleave_t il,
                      double *llr, size_t llr_cap_sets)
{
    enum { NF = 4 * MS110_RAKE_SPAN + 1 };
    int sets_per_block = ms110_block_symbols(il) / 32;
    size_t nsets, si;
    float *pw = NULL;                 /* [set][finger][hyp] correlation energy */
    double prof[NF], sorted[NF], gain[NF], sigma2;
    uint8_t scv[MS110_SCRAMBLER_RESET], mgd2_inv[4];
    int f, j, nfing = 0;

    if (n <= preamble_syms + 32) return 0;
    nsets = (n - preamble_syms) / 32;
    if (nsets > llr_cap_sets) nsets = llr_cap_sets;
    if (nsets < 8) return 0;
    pw = malloc(nsets * (size_t)NF * 4 * sizeof *pw);
    if (!pw) return 0;

    {
        ms110_scrambler_t ds;
        ms110_scrambler_reset(&ds);
        for (j = 0; j < MS110_SCRAMBLER_RESET; j++) scv[j] = ms110_scrambler_next(&ds);
    }
    for (j = 0; j < 4; j++) mgd2_inv[ms110_mgd2[j]] = (uint8_t)j;

    for (si = 0; si < nsets; si++) {
        int is_last = ((int)(si % (size_t)sets_per_block) == sets_per_block - 1);
        for (f = 0; f < NF; f++) {
            /* finger f sits (f - 2*SPAN) half symbols from the lock point */
            int hd = f - 2 * MS110_RAKE_SPAN;
            long whole = (hd >= 0) ? hd / 2 : -((-hd + 1) / 2);
            int use_odd = (hd - 2 * (int)whole) != 0;
            const ms110_cpx *src = use_odd ? odd : even;
            long base = (long)preamble_syms + (long)si * 32 + whole;
            ms110_cpx u[32];
            int pi;
            float *o = pw + (si * (size_t)NF + (size_t)f) * 4;
            if (base < 0 || base + 32 > (long)n) { o[0] = o[1] = o[2] = o[3] = -1.0f; continue; }
            for (j = 0; j < 32; j++) {
                double ph = -(double)scv[(si * 32 + (size_t)j) % MS110_SCRAMBLER_RESET] * M_PI / 4.0;
                u[j] = src[base + j] * (cos(ph) + sin(ph) * I);
            }
            for (pi = 0; pi < 4; pi++) {
                const uint8_t *pat = is_last ? ms110_w75_except[pi] : ms110_w75_normal[pi];
                ms110_cpx acc = 0.0;
                for (j = 0; j < 32; j++) acc += u[j] * (pat[j] == 0 ? 1.0 : -1.0);
                o[pi] = (float)(creal(acc) * creal(acc) + cimag(acc) * cimag(acc));
            }
        }
    }

    /*
     * Profile. The four hypotheses' energies at a finger sum to
     * (signal energy) + 4 * sigma2, since the sets are orthogonal: the signal
     * lands in one and noise in all four. Summing rather than taking the
     * largest keeps the estimate unbiased -- the largest of four noise
     * energies averages 2.08 * sigma2, which would read as signal everywhere.
     */
    for (f = 0; f < NF; f++) {
        double acc = 0.0; size_t cnt = 0;
        for (si = 0; si < nsets; si++) {
            const float *o = pw + (si * (size_t)NF + (size_t)f) * 4;
            if (o[0] < 0.0f) continue;
            acc += (double)o[0] + o[1] + o[2] + o[3];
            cnt++;
        }
        prof[f] = cnt ? acc / (double)cnt : 0.0;
        sorted[f] = prof[f];
    }
    for (f = 1; f < NF; f++) {              /* insertion sort, NF is small */
        double v = sorted[f]; int k = f - 1;
        while (k >= 0 && sorted[k] > v) { sorted[k + 1] = sorted[k]; k--; }
        sorted[k + 1] = v;
    }
    sigma2 = sorted[NF / 2] / 4.0;
    if (!(sigma2 > 0.0)) { free(pw); return 0; }

    for (f = 0; f < NF; f++) {
        double g = (prof[f] - 4.0 * sigma2) / sigma2;      /* mean finger SNR */
        double l = (f > 0)      ? prof[f - 1] : 0.0;
        double r = (f < NF - 1) ? prof[f + 1] : 0.0;
        gain[f] = 0.0;
        /* Adjacent half-symbol fingers see the same path through the same
         * pulse, so only the local maximum is an independent look. */
        if (g > 1.0 && prof[f] >= l && prof[f] > r) { gain[f] = g / (1.0 + g); nfing++; }
    }
    if (getenv("MS110_EQ_VERBOSE")) {
        fprintf(stderr, "      75 rake: %d finger(s), sigma2 %.3g:", nfing, sigma2);
        for (f = 0; f < NF; f++)
            if (gain[f] > 0.0)
                fprintf(stderr, " %+.1f sym (snr %.1f)",
                        (double)(f - 2 * MS110_RAKE_SPAN) / 2.0,
                        (prof[f] - 4.0 * sigma2) / sigma2);
        fprintf(stderr, "\n");
    }
    if (nfing == 0) { free(pw); return 0; }

    for (si = 0; si < nsets; si++) {
        double m[4] = { 0.0, 0.0, 0.0, 0.0 };
        int pi, b;
        for (f = 0; f < NF; f++) {
            const float *o;
            if (gain[f] <= 0.0) continue;
            o = pw + (si * (size_t)NF + (size_t)f) * 4;
            if (o[0] < 0.0f) continue;
            for (pi = 0; pi < 4; pi++) m[pi] += gain[f] * (double)o[pi] / sigma2;
        }
        for (b = 0; b < 2; b++) {
            double best0 = -BIG, best1 = -BIG;
            for (pi = 0; pi < 4; pi++) {
                int v = mgd2_inv[pi];
                if ((v >> (1 - b)) & 1) { if (m[pi] > best1) best1 = m[pi]; }
                else                    { if (m[pi] > best0) best0 = m[pi]; }
            }
            llr[2 * si + (size_t)b] = best1 - best0;
        }
    }
    free(pw);
    return nsets;
}

/* -------------------------------------------------------------- Viterbi */

/*
 * Soft-decision Viterbi over the same K=7 rate-1/2 (0133/0171) trellis as the
 * hard decoder. Only the branch metric differs: a correlation against the
 * LLRs rather than a Hamming distance against sliced bits.
 */
static int parity7s(int x) { int p = 0; while (x) { p ^= x & 1; x >>= 1; } return p; }

static long viterbi_soft(const double *l1, const double *l2, size_t npairs,
                         uint8_t *out_bits)
{
    enum { S = 64 };
    double *cost = malloc(S * sizeof *cost);
    double *ncost = malloc(S * sizeof *ncost);
    uint8_t *surv = malloc(npairs * S);
    size_t t;
    int s, b, best;
    long i;

    if (!cost || !ncost || !surv) { free(cost); free(ncost); free(surv); return -1; }

    for (s = 0; s < S; s++) cost[s] = (s == 0) ? 0.0 : BIG;

    for (t = 0; t < npairs; t++) {
        for (s = 0; s < S; s++) ncost[s] = BIG;
        for (s = 0; s < S; s++) {
            if (cost[s] >= BIG) continue;
            for (b = 0; b < 2; b++) {
                int reg = ((s << 1) | b) & 0x7F;
                int e1 = parity7s(reg & MS110_FEC_G1);
                int e2 = parity7s(reg & MS110_FEC_G2);
                int ns = reg & 0x3F;
                /* Cost falls when the hypothesised bit agrees with the LLR. */
                double m = cost[s]
                         - (e1 ? l1[t] : -l1[t])
                         - (e2 ? l2[t] : -l2[t]);
                if (m < ncost[ns]) { ncost[ns] = m; surv[t * S + ns] = (uint8_t)s; }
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
    return 0;
}

/* -------------------------------------------------------- deinterleaving */

/* Same permutation as the hard path's deinterleave(), applied to doubles. */
static void deinterleave_d(const double *in, const ms110_interleaver_t *il,
                           const int *load, const int *fetch, double *out)
{
    int size = il->rows * il->cols, j;
    double *cells = malloc((size_t)size * sizeof *cells);
    if (!cells) return;
    for (j = 0; j < size; j++) cells[fetch[j]] = in[j];
    for (j = 0; j < size; j++) out[j] = cells[load[j]];
    free(cells);
}

/* ------------------------------------------------------------- back end */

long ms110_backend_soft(const ms110_cpx *soft, const double *rel,
                        size_t n, size_t preamble_syms,
                        ms110_rate_t rate, ms110_interleave_t il,
                        uint8_t *out, size_t out_cap, int *saw_eom,
                        int *flush_zeros, int *flush_len, double *ber_est)
{
    return ms110_backend_soft_w75(soft, rel, n, preamble_syms, rate, il,
                                  out, out_cap, saw_eom, flush_zeros,
                                  flush_len, ber_est, NULL, 0);
}

/* As ms110_backend_soft, but at 75 bps takes the per-set Walsh LLRs from
 * `w75` (two per set, from ms110_w75_rake) when it is non-NULL, instead of
 * correlating `soft` at a single timing. */
long ms110_backend_soft_w75(const ms110_cpx *soft, const double *rel,
                            size_t n, size_t preamble_syms,
                            ms110_rate_t rate, ms110_interleave_t il,
                            uint8_t *out, size_t out_cap, int *saw_eom,
                            int *flush_zeros, int *flush_len, double *ber_est,
                            const double *w75, size_t w75_sets)
{
    ms110_frame_shape_t fr = ms110_frame_shape(rate);
    int frame_len = fr.unknown + fr.known;
    int block_syms = ms110_block_symbols(il);
    int bps = ms110_bits_per_symbol(rate);
    int use_il = !(rate == MS110_RATE_4800 || il == MS110_INTERLEAVE_ZERO);
    int is_coded, reps;
    ms110_interleaver_t iv;
    int *load = NULL, *fetch = NULL;
    ms110_cpx *desc = NULL, *data_syms = NULL;
    double *desc_w = NULL, *data_w = NULL, wmean = 1.0;
    double *coded = NULL, *blockllr = NULL, *dibuf = NULL, *l1 = NULL, *l2 = NULL;
    uint8_t *info = NULL;
    size_t ndata_syms = 0, ncoded = 0, ninfo = 0, ndata, i;
    ms110_scrambler_t ds;
    long nbytes = -1;

    *ber_est = -1.0;
    if (n <= preamble_syms) return -1;
    ndata = n - preamble_syms;

    ms110_coding(rate, &is_coded, &reps);
    ms110_interleaver_init(&iv, rate, il);

    desc      = malloc(ndata * sizeof *desc);
    data_syms = malloc(ndata * sizeof *data_syms);
    desc_w    = malloc(ndata * sizeof *desc_w);
    data_w    = malloc(ndata * sizeof *data_w);
    if (!desc_w || !data_w) goto done;
    coded     = malloc((ndata * (size_t)(bps > 0 ? bps : 1) + 8) * sizeof *coded);
    if (!desc || !data_syms || !coded) goto done;

    /*
     * Descramble by ROTATION. The scrambler adds a tribit mod 8, which on the
     * complex symbol is a rotation by scr*45 degrees; undoing it preserves the
     * magnitude, which is the whole point -- that magnitude is the confidence
     * the hard path discards.
     */
    ms110_scrambler_reset(&ds);
    for (i = 0; i < ndata; i++) {
        uint8_t scr;
        double ph;
        if (i % MS110_SCRAMBLER_RESET == 0) ms110_scrambler_reset(&ds);
        scr = ms110_scrambler_next(&ds);
        ph = -(double)scr * M_PI / 4.0;
        desc[i] = soft[preamble_syms + i] * (cos(ph) + sin(ph) * I);
        desc_w[i] = rel ? rel[preamble_syms + i] : 1.0;
    }
    /*
     * CHANNEL-STATE WEIGHTING. The weights are the instantaneous
     * post-equalizer SNR the estimator hands out; only their RATIO across
     * symbols matters, because the Viterbi metric is linear in the LLRs, so
     * normalising to a mean of 1 keeps the numbers sane and changes nothing.
     *
     * Without this, a symbol from the bottom of a fade produced an LLR just as
     * confident as a clean one -- the equalizer normalises its output, so the
     * magnitude that would otherwise carry the doubt is gone. The interleaver
     * then spread confidently-wrong bits across the block and the Viterbi
     * believed them, which is why soft decisions helped decisively on AWGN and
     * not at all on a fading channel (lab note 2v).
     */
    {
        double sum = 0.0;
        for (i = 0; i < ndata; i++) sum += desc_w[i];
        wmean = (ndata && sum > 0.0) ? sum / (double)ndata : 1.0;
        /*
         * CLAMP. |h|^2/s2 is the right quantity in principle and numerically
         * savage in practice: measured spread on one burst was 3.7e-289 to
         * 47.6 after normalising, because the LS residual can approach zero
         * and the ratio then explodes. Unclamped it made the row WORSE
         * (4.98e-1 against 4.69e-1). A weight is meant to express relative
         * doubt, not to delete a symbol or let one dominate a whole block.
         */
        for (i = 0; i < ndata; i++) {
            double w = desc_w[i] / wmean;
            if (!(w > 0.01)) w = 0.01;      /* also catches NaN */
            if (w > 20.0)    w = 20.0;
            desc_w[i] = w;
        }
        if (getenv("MS110_W_DEBUG")) {
            double lo = 1e30, hi = -1e30;
            for (i = 0; i < ndata; i++) {
                if (desc_w[i] < lo) lo = desc_w[i];
                if (desc_w[i] > hi) hi = desc_w[i];
            }
            fprintf(stderr, "      weights: rel=%s mean=%.3g min=%.3g max=%.3g\n",
                    rel ? "yes" : "NULL", wmean, lo, hi);
        }
    }

    /* Deframe: keep the unknown (data) positions. 75 bps has no probes. */
    if (rate == MS110_RATE_75) {
        memcpy(data_syms, desc, ndata * sizeof *desc);
        memcpy(data_w, desc_w, ndata * sizeof *desc_w);
        ndata_syms = ndata;
    } else {
        size_t p = 0;
        while (p + (size_t)fr.unknown <= ndata) {
            memcpy(data_syms + ndata_syms, desc + p,
                   (size_t)fr.unknown * sizeof *desc);
            memcpy(data_w + ndata_syms, desc_w + p,
                   (size_t)fr.unknown * sizeof *desc_w);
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
        int sets_per_block = block_syms / 32;
        int set_idx = 0, size = iv.rows * iv.cols;
        size_t nbb = 0;
        blockllr = malloc((size_t)size * sizeof *blockllr);
        dibuf    = malloc((size_t)size * sizeof *dibuf);
        if (!blockllr || !dibuf) goto done;
        i = 0;
        while (i + 32 <= ndata_syms) {
            double l[2];
            if (w75 && (size_t)set_idx < w75_sets) {
                l[0] = w75[2 * set_idx]; l[1] = w75[2 * set_idx + 1];
            } else {
                walsh_llr(data_syms + i, (set_idx % sets_per_block) == sets_per_block - 1, l);
            }
            i += 32;
            blockllr[nbb++] = l[0];
            blockllr[nbb++] = l[1];
            set_idx++;
            if (nbb == (size_t)size) {
                if (use_il) {
                    deinterleave_d(blockllr, &iv, load, fetch, dibuf);
                    memcpy(coded + ncoded, dibuf, (size_t)size * sizeof *dibuf);
                } else {
                    memcpy(coded + ncoded, blockllr, (size_t)size * sizeof *blockllr);
                }
                ncoded += (size_t)size;
                nbb = 0;
            }
        }
    } else {
        size_t spb = (size_t)((block_syms / frame_len) * fr.unknown);
        size_t chunk_bits, s = 0;
        /* Same tail fix as the hard path in decode.c -- see the note there. */
        if (!use_il) spb = ndata_syms;
        chunk_bits = spb * (size_t)bps;
        if (spb == 0) goto done;
        blockllr = malloc(chunk_bits * sizeof *blockllr);
        dibuf    = malloc(chunk_bits * sizeof *dibuf);
        if (!blockllr || !dibuf) goto done;
        while (s + spb <= ndata_syms) {
            size_t nb = 0, j;
            for (j = 0; j < spb; j++) {
                double l[3], w = data_w[s + j];
                int b;
                symbol_llr(data_syms[s + j], bps, l);
                for (b = 0; b < bps; b++) blockllr[nb++] = l[b] * w;
            }
            s += spb;
            if (use_il) {
                deinterleave_d(blockllr, &iv, load, fetch, dibuf);
                memcpy(coded + ncoded, dibuf, nb * sizeof *dibuf);
            } else {
                memcpy(coded + ncoded, blockllr, nb * sizeof *blockllr);
            }
            ncoded += nb;
        }
    }

    if (!is_coded) {
        /* 4800 is uncoded: the LLR sign IS the bit. */
        info = malloc(ncoded + 8);
        if (!info) goto done;
        for (i = 0; i < ncoded; i++) info[i] = (uint8_t)(coded[i] > 0.0);
        ninfo = ncoded;
    } else {
        size_t stride = 2u * (size_t)reps, p = 0, np = 0;
        l1   = malloc((ncoded / stride + 1) * sizeof *l1);
        l2   = malloc((ncoded / stride + 1) * sizeof *l2);
        info = malloc(ncoded / stride + 1);
        if (!l1 || !l2 || !info) goto done;
        while (p + stride <= ncoded) {
            /*
             * De-repeat by SUMMING the LLRs. The repeats at 300 and 150 bps
             * are independent looks at the same code bit, so adding their
             * log-likelihoods is the optimal combination. The hard path takes
             * a majority vote, which discards how confident each look was --
             * and at 150 bps, where every pair is sent four times, that is a
             * lot to discard.
             */
            double a = 0.0, b = 0.0;
            int r;
            for (r = 0; r < reps; r++) { a += coded[p + 2 * r]; b += coded[p + 2 * r + 1]; }
            l1[np] = a; l2[np] = b;
            np++;
            p += stride;
        }
        if (viterbi_soft(l1, l2, np, info) < 0) goto done;
        ninfo = np;
        {   /* Re-encode against the SLICED code bits, so the number stays
             * comparable with the hard path's. */
            int reg = 0; size_t q, bad = 0;
            for (q = 0; q < np; q++) {
                int e1, e2;
                ms110_fec_step(&reg, info[q], &e1, &e2);
                if (e1 != (l1[q] > 0.0)) bad++;
                if (e2 != (l2[q] > 0.0)) bad++;
            }
            if (np) *ber_est = (double)bad / (double)(2 * np);
        }
    }

    nbytes = ms110_bits_to_bytes(info, ninfo, out, out_cap,
                                 saw_eom, flush_zeros, flush_len);

done:
    free(desc); free(data_syms); free(desc_w); free(data_w); free(coded); free(blockllr); free(dibuf);
    free(load); free(fetch); free(l1); free(l2); free(info);
    return nbytes;
}
