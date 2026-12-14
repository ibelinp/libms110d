/*
 * libms110 — MIL-STD-188-110D serial (single-tone) transmitter.
 * Copyright (c) 2026 Pieter Ibelings. SPDX-License-Identifier: MIT
 *
 *   user bits -> FEC (Table V) -> interleave (Table VI) -> channel symbols
 *   (Table VII) -> modified-Gray (VIII/IX) -> symbol formation (5.3.2.3.7)
 *   -> probe insertion (Table XV) -> scramble mod 8 (5.3.2.3.8)
 *   -> 8-PSK, phase = tribit x 45 degrees (5.3.2.3.9)
 *
 * Phases: sync preamble -> data -> EOM -> coder/interleaver flush (5.3.2.2).
 *
 * Ported from the verified Swift reference implementation, which produced
 * testfiles tribits files. Those files are the oracle: ms110tx must reproduce
 * each of them symbol for symbol. That is a strong check on this file, because
 * a single wrong constant anywhere in the chain above moves the stream.
 *
 * It is NOT a check on the waveform. A transmitter and receiver developed
 * together can agree with each other and both be wrong -- rung 1 of the ladder
 * in ../../README.md, and the exact shape of the AIS CRC bug that motivated
 * this project's whole approach. The waveform is proved by the off-air
 * recordings and, eventually, by Table XVI.
 *
 * Faithfulness over tidiness: where the reference does something that looks
 * arbitrary, this reproduces it rather than improving it, because the receiver
 * and every test vector were validated against that exact behaviour. The one
 * such place is flagged inline (see frames_per_block at zero interleave).
 */

#include <stdlib.h>
#include <string.h>
#include <math.h>

#include "internal.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ------------------------------------------------------------------ config */

void ms110_tx_cfg_init(ms110_tx_cfg_t *c)
{
    if (!c) return;
    memset(c, 0, sizeof *c);
    c->rate           = MS110_RATE_2400;
    c->interleave     = MS110_INTERLEAVE_SHORT;
    c->sample_rate_hz = 48000.0;
    c->carrier_hz     = MS110_CARRIER_HZ;
    /* The standard mandates filtering (5.3.2.3.9 note) but does not specify
     * the filter. alpha = 0.25 puts 2400 baud inside 3000 Hz: 300..3300 Hz. */
    c->rrc_alpha      = 0.25;
    c->sideband       = MS110_SIDEBAND_USB;
    c->ramp_ms        = 5.0;
    c->amplitude      = 0.5;
}

void ms110_tx_cfg_narrow(ms110_tx_cfg_t *c)
{
    if (!c) return;
    c->rrc_alpha       = 0.15;
    c->rrc_span        = 24;
    c->rrc_kaiser_beta = 5.0;
}

/* ------------------------------------------------------------ bit plumbing */

typedef struct { uint8_t *b; size_t n, cap; } bitbuf_t;

static int bb_reserve(bitbuf_t *v, size_t need)
{
    if (v->cap >= need) return 0;
    {
        size_t cap = v->cap ? v->cap : 4096;
        uint8_t *p;
        while (cap < need) cap *= 2;
        p = realloc(v->b, cap);
        if (!p) return -1;
        v->b = p; v->cap = cap;
    }
    return 0;
}

static int bb_push(bitbuf_t *v, int bit)
{
    if (bb_reserve(v, v->n + 1)) return -1;
    v->b[v->n++] = (uint8_t)(bit & 1);
    return 0;
}

static int bb_zeros(bitbuf_t *v, size_t k)
{
    if (bb_reserve(v, v->n + k)) return -1;
    memset(v->b + v->n, 0, k);
    v->n += k;
    return 0;
}

typedef struct { uint8_t *s; size_t n, cap; } symbuf_t;

static int sb_push(symbuf_t *v, int sym)
{
    if (v->cap < v->n + 1) {
        size_t cap = v->cap ? v->cap * 2 : 8192;
        uint8_t *p = realloc(v->s, cap);
        if (!p) return -1;
        v->s = p; v->cap = cap;
    }
    v->s[v->n++] = (uint8_t)(sym & 7);
    return 0;
}

/* --------------------------------------------------------------- preamble */

/*
 * One 200 ms sync segment: 15 channel symbols x 32 tribits = 480 tribits.
 * Sequence per 5.3.2.3.7.2.1: 0,1,3,0,1,3,1,2,0,D1,D2,C1,C2,C3,0.
 */
static int sync_segment(symbuf_t *out, ms110_rate_t r, ms110_interleave_t il,
                        int countdown, int digital_voice)
{
    int d1, d2, c1, c2, c3, i, j;
    int seq[15];

    ms110_d1d2_dv(r, il, digital_voice, &d1, &d2);
    ms110_count_symbols(countdown, &c1, &c2, &c3);

    seq[0] = 0; seq[1] = 1; seq[2]  = 3; seq[3]  = 0; seq[4]  = 1;
    seq[5] = 3; seq[6] = 1; seq[7]  = 2; seq[8]  = 0; seq[9]  = d1;
    seq[10] = d2; seq[11] = c1; seq[12] = c2; seq[13] = c3; seq[14] = 0;

    for (i = 0; i < 15; i++)
        for (j = 0; j < 32; j++)
            if (sb_push(out, ms110_sync_pattern[seq[i]][j])) return -1;
    return 0;
}

static int sync_preamble(symbuf_t *out, ms110_rate_t r, ms110_interleave_t il,
                         int digital_voice)
{
    int n = ms110_sync_segments(il), k;
    for (k = n - 1; k >= 0; k--)
        if (sync_segment(out, r, il, k, digital_voice)) return -1;
    return 0;
}

/* -------------------------------------------------------------- FEC + IL */

static int encode_fec(const bitbuf_t *in, ms110_rate_t r, bitbuf_t *out)
{
    int coded, reps, reg = 0;
    size_t i;
    int j;

    ms110_coding(r, &coded, &reps);
    if (!coded) {                          /* 4800 is uncoded */
        if (bb_reserve(out, in->n)) return -1;
        memcpy(out->b, in->b, in->n);
        out->n = in->n;
        return 0;
    }
    for (i = 0; i < in->n; i++) {
        int t1, t2;
        ms110_fec_step(&reg, in->b[i], &t1, &t2);
        for (j = 0; j < reps; j++) {       /* pair-repeat x2 at 300, x4 at 150 */
            if (bb_push(out, t1)) return -1;
            if (bb_push(out, t2)) return -1;
        }
    }
    return 0;
}

/* Load then fetch one matrix-sized block (Table VI). */
static int interleave_block(const uint8_t *bits, size_t nbits,
                            const ms110_interleaver_t *il,
                            const int *load, const int *fetch, uint8_t *out)
{
    int size = il->rows * il->cols, k;
    uint8_t *cells = calloc((size_t)size, 1);
    if (!cells) return -1;
    for (k = 0; k < size; k++)
        if ((size_t)k < nbits) cells[load[k]] = bits[k];
    for (k = 0; k < size; k++) out[k] = cells[fetch[k]];
    free(cells);
    return 0;
}

/*
 * Fetched bits -> transmitted tribits for the UNKNOWN (data) positions, via
 * Table VII grouping, modified-Gray (VIII/IX) and symbol formation.
 *
 * The constellation shrinks with the rate and that is a real constraint, not
 * an accident: 3 bits use all eight phases, 2 bits use 0/2/4/6 (QPSK) and
 * 1 bit uses 0/4 (BPSK).
 */
static int data_tribits(const uint8_t *bits, size_t n, ms110_rate_t r,
                        symbuf_t *out)
{
    int nb = ms110_bits_per_symbol(r), k;
    size_t i = 0;

    while (i + (size_t)nb <= n) {
        int v = 0;
        for (k = 0; k < nb; k++) v = (v << 1) | bits[i + k];
        i += (size_t)nb;
        if      (nb == 3) { if (sb_push(out, ms110_mgd3[v]))       return -1; }
        else if (nb == 2) { if (sb_push(out, ms110_mgd2[v] * 2))   return -1; }
        else              { if (sb_push(out, v * 4))               return -1; }
    }
    return 0;
}

/* ------------------------------------------------------------- assembly */

size_t ms110_tx_symbols(const uint8_t *payload, size_t nbytes,
                        const ms110_tx_cfg_t *cfg, uint8_t **out)
{
    ms110_tx_cfg_t dflt;
    bitbuf_t bits = {0,0,0}, coded = {0,0,0};
    symbuf_t data = {0,0,0}, framed = {0,0,0}, sym = {0,0,0};
    ms110_interleaver_t il;
    int *load = NULL, *fetch = NULL;
    uint8_t *ibuf = NULL;
    size_t i, nblocks, blockbits, result = 0;
    int use_il, block_syms, d1, d2, k, ok = 0;
    ms110_frame_shape_t fs;

    if (!out) return 0;
    *out = NULL;
    if (!cfg) { ms110_tx_cfg_init(&dflt); cfg = &dflt; }

    /* --- user bits, MSB first, then EOM (5.3.2.3.1) and 144 coder-flush
     *     bits (5.3.2.3.2). */
    for (i = 0; i < nbytes; i++)
        for (k = 7; k >= 0; k--)
            if (bb_push(&bits, (payload[i] >> k) & 1)) goto done;
    for (k = 31; k >= 0; k--)
        if (bb_push(&bits, (int)((MS110_EOM >> k) & 1u))) goto done;
    if (bb_zeros(&bits, 144)) goto done;

    if (encode_fec(&bits, cfg->rate, &coded)) goto done;

    ms110_interleaver_init(&il, cfg->rate, cfg->interleave);
    use_il = !(cfg->rate == MS110_RATE_4800 ||
               cfg->interleave == MS110_INTERLEAVE_ZERO);
    block_syms = ms110_block_symbols(cfg->interleave);
    blockbits = use_il ? (size_t)(il.rows * il.cols)
                       : (size_t)block_syms * (size_t)ms110_bits_per_symbol(cfg->rate);

    /* Pad the coded stream out to a whole number of blocks. */
    if (coded.n % blockbits)
        if (bb_zeros(&coded, blockbits - coded.n % blockbits)) goto done;
    nblocks = coded.n / blockbits;

    if (use_il) {
        load  = malloc((size_t)(il.rows * il.cols) * sizeof *load);
        fetch = malloc((size_t)(il.rows * il.cols) * sizeof *fetch);
        ibuf  = malloc((size_t)(il.rows * il.cols));
        if (!load || !fetch || !ibuf) goto done;
        ms110_interleaver_load_order(&il, load);
        ms110_interleaver_fetch_order(&il, fetch);
    }

    fs = ms110_frame_shape(cfg->rate);
    ms110_d1d2_dv(cfg->rate, cfg->interleave, cfg->digital_voice, &d1, &d2);

    if (cfg->rate == MS110_RATE_75) {
        /*
         * 75 bps carries no probes at all. Each dibit becomes 32 tribits, and
         * the LAST set of every interleaver block uses Table Xb instead of Xa
         * -- every 45th set on short, every 360th on long, which is exactly
         * one block's worth either way.
         *
         * This is also why 75 bps has no channel tracking in the receiver:
         * there is nothing known to track with. See lab-note task 15.
         */
        int sets_per_block = block_syms / 32;
        long set_idx = 0;
        size_t b;
        for (b = 0; b < nblocks; b++) {
            const uint8_t *chunk = coded.b + b * blockbits;
            const uint8_t *src;
            size_t j = 0;
            if (use_il) {
                if (interleave_block(chunk, blockbits, &il, load, fetch, ibuf)) goto done;
                src = ibuf;
            } else {
                src = chunk;
            }
            while (j + 2 <= blockbits) {
                int v = (src[j] << 1) | src[j + 1];
                int last = (set_idx % sets_per_block) == sets_per_block - 1;
                const uint8_t *w = last ? ms110_w75_except[ms110_mgd2[v]]
                                        : ms110_w75_normal[ms110_mgd2[v]];
                j += 2;
                for (k = 0; k < 32; k++) if (sb_push(&framed, w[k])) goto done;
                set_idx++;
            }
        }
    } else {
        /*
         * Frames per block. At ZERO interleave block_syms is used as a count
         * of DATA symbols rather than transmitted symbols, so the number of
         * frames actually produced exceeds frames_per_block and the D1/D2
         * probes land on a cycle of 30 frames rather than at the true block
         * edge. That is what the reference does, it is what generated every
         * file in testfiles/, and it is what the receiver was validated
         * against -- so it is reproduced, not corrected. Changing it would
         * silently desynchronise this transmitter from our own receiver.
         */
        int fpb = block_syms / (fs.unknown + fs.known);
        size_t idx = 0;
        long frame_no = 0;
        size_t b;

        for (b = 0; b < nblocks; b++) {
            const uint8_t *chunk = coded.b + b * blockbits;
            if (use_il) {
                if (interleave_block(chunk, blockbits, &il, load, fetch, ibuf)) goto done;
                if (data_tribits(ibuf, blockbits, cfg->rate, &data)) goto done;
            } else {
                if (data_tribits(chunk, blockbits, cfg->rate, &data)) goto done;
            }
        }

        while (idx < data.n) {
            size_t take = data.n - idx;
            int pos;
            if (take > (size_t)fs.unknown) take = (size_t)fs.unknown;
            for (i = 0; i < take; i++)
                if (sb_push(&framed, data.s[idx + i])) goto done;
            for (i = take; i < (size_t)fs.unknown; i++)
                if (sb_push(&framed, 0)) goto done;
            idx += take;

            /* Probe: zeros, except the last two frames of each block, which
             * carry the D1 and D2 Walsh patterns (Table XIII, first 16). */
            pos = (int)(frame_no % fpb);
            for (k = 0; k < fs.known; k++) {
                int v = 0;
                if (k < 16) {
                    if (pos == fpb - 2)      v = ms110_sync_pattern[d1][k];
                    else if (pos == fpb - 1) v = ms110_sync_pattern[d2][k];
                }
                if (sb_push(&framed, v)) goto done;
            }
            frame_no++;
        }
    }

    /* --- Scramble (5.3.2.3.8): the sync sequence over the preamble, the data
     *     sequence -- reset every 160 symbols -- over the data phase. */
    if (sync_preamble(&sym, cfg->rate, cfg->interleave, cfg->digital_voice)) goto done;
    for (i = 0; i < sym.n; i++)
        sym.s[i] = (uint8_t)((sym.s[i] + ms110_sync_scramble[i % 32]) % 8);
    {
        ms110_scrambler_t ds;
        ms110_scrambler_reset(&ds);
        for (i = 0; i < framed.n; i++) {
            if (i % MS110_SCRAMBLER_RESET == 0) ms110_scrambler_reset(&ds);
            if (sb_push(&sym, (framed.s[i] + ms110_scrambler_next(&ds)) % 8)) goto done;
        }
    }

    ok = 1;
    result = sym.n;
    *out = sym.s;
    sym.s = NULL;

done:
    free(bits.b); free(coded.b); free(data.s); free(framed.s);
    free(load); free(fetch); free(ibuf);
    if (!ok) { free(sym.s); result = 0; }
    return result;
}

/* -------------------------------------------------------------- modulator */

static double bessel_i0(double x)
{
    double sum = 1.0, term = 1.0, q = x * x / 4.0;
    int k;
    for (k = 1; k < 60; k++) {
        term *= q / ((double)k * (double)k);
        sum += term;
        if (term < 1e-16 * sum) break;
    }
    return sum;
}

/* Root-raised-cosine pulse, unit energy, optionally Kaiser-windowed. */
static double *rrc(double alpha, int sps, int span, double beta, int *ntaps)
{
    int n = 2 * span * sps + 1, i;
    double *h = malloc((size_t)n * sizeof *h), e = 0.0;
    if (!h) return NULL;
    for (i = 0; i < n; i++) {
        double t = (double)(i - (n - 1) / 2) / (double)sps;
        if (fabs(t) < 1e-9) {
            h[i] = 1.0 - alpha + 4.0 * alpha / M_PI;
        } else if (fabs(fabs(4.0 * alpha * t) - 1.0) < 1e-9) {
            h[i] = alpha / sqrt(2.0) *
                   ((1.0 + 2.0 / M_PI) * sin(M_PI / (4.0 * alpha)) +
                    (1.0 - 2.0 / M_PI) * cos(M_PI / (4.0 * alpha)));
        } else {
            double num = sin(M_PI * t * (1.0 - alpha)) +
                         4.0 * alpha * t * cos(M_PI * t * (1.0 + alpha));
            double den = M_PI * t * (1.0 - pow(4.0 * alpha * t, 2.0));
            h[i] = num / den;
        }
        e += h[i] * h[i];
    }
    if (beta > 0.0) {
        /* Kaiser window: truncating an RRC with a rectangle leaves skirts at
         * about -45 dB that run out for kilohertz; this takes them down. */
        double i0b = bessel_i0(beta);
        e = 0.0;
        for (i = 0; i < n; i++) {
            double x = 2.0 * (double)i / (double)(n - 1) - 1.0;
            h[i] *= bessel_i0(beta * sqrt(1.0 - x * x)) / i0b;
            e += h[i] * h[i];
        }
    }
    e = sqrt(e);
    for (i = 0; i < n; i++) h[i] /= e;
    *ntaps = n;
    return h;
}

size_t ms110_tx_modulate(const uint8_t *syms, size_t nsyms,
                         const ms110_tx_cfg_t *cfg,
                         float **iq_out, float **audio_out)
{
    ms110_tx_cfg_t dflt;
    double *h = NULL, *br = NULL, *bi = NULL;
    float *iq = NULL, *au = NULL;
    int sps, ntaps = 0, j;
    size_t n, i, k, ramp;
    double dphi, peak = 0.0, g;

    if (iq_out) *iq_out = NULL;
    if (audio_out) *audio_out = NULL;
    if (!syms || !nsyms) return 0;
    if (!cfg) { ms110_tx_cfg_init(&dflt); cfg = &dflt; }

    sps = (int)(cfg->sample_rate_hz / MS110_SYMBOL_RATE + 0.5);
    if (sps < 2) return 0;
    h = rrc(cfg->rrc_alpha, sps, cfg->rrc_span > 0 ? cfg->rrc_span : 8,
            cfg->rrc_kaiser_beta, &ntaps);
    if (!h) return 0;

    n  = nsyms * (size_t)sps + (size_t)ntaps;
    br = calloc(n, sizeof *br);
    bi = calloc(n, sizeof *bi);
    if (!br || !bi) goto fail;

    /* Upsample and shape. Sideband is applied after mixing -- see below. */
    for (k = 0; k < nsyms; k++) {
        double ph = (double)(syms[k] & 7) * M_PI / 4.0;
        double ar = cos(ph), ai = sin(ph);
        for (j = 0; j < ntaps; j++) {
            br[k * (size_t)sps + (size_t)j] += ar * h[j];
            bi[k * (size_t)sps + (size_t)j] += ai * h[j];
        }
    }

    /* Mix to the 1800 Hz carrier. */
    iq = malloc(2 * n * sizeof *iq);
    au = malloc(n * sizeof *au);
    if (!iq || !au) goto fail;
    dphi = 2.0 * M_PI * cfg->carrier_hz / cfg->sample_rate_hz;

    /*
     * Raised-cosine ramp on both ends. Not in the standard -- the standard
     * says nothing about switching transients -- but a burst that starts as a
     * step splatters across the band, which on a shared HF channel is somebody
     * else's problem, not just ours.
     */
    ramp = (size_t)(cfg->ramp_ms / 1000.0 * cfg->sample_rate_hz);
    if (ramp * 2 > n) ramp = n / 2;

    /*
     * SIDEBAND. LSB is the conjugate of the WHOLE modulated signal, not of the
     * baseband: conj(b(t)e^{jwt}) puts the burst at -1800 Hz with its
     * modulation mirrored, which is what an LSB rig radiates and what the
     * receiver looks for (rx.c mixes with carrier = -MS110_CARRIER_HZ).
     *
     * Conjugating only the baseband and still mixing UP is the trap. It leaves
     * the signal at +1800 with mirrored modulation, which is neither sideband
     * and decodes as nothing. That bug was written here first and the
     * closed-loop test caught it -- the audio path could not have, because:
     *
     * Re{conj(x)} == Re{x}, EXACTLY. Audio out is identical for USB and LSB,
     * so a real-valued signal carries no sideband at all; the radio picks one.
     * The same audio file into a USB rig and an LSB rig puts mirror-image
     * spectra on the air, and nothing downstream can tell them apart or undo
     * it. This is why the flag has to exist on the IQ path.
     */
    for (i = 0; i < n; i++) {
        double phi = dphi * (double)i, c = cos(phi), s = sin(phi);
        double re = br[i] * c - bi[i] * s;
        double im = br[i] * s + bi[i] * c;
        double w = 1.0;
        if (cfg->sideband == MS110_SIDEBAND_LSB) im = -im;
        if (ramp) {
            if (i < ramp)
                w = 0.5 * (1.0 - cos(M_PI * (double)i / (double)ramp));
            else if (i >= n - ramp)
                w = 0.5 * (1.0 - cos(M_PI * (double)(n - 1 - i) / (double)ramp));
        }
        re *= w; im *= w;
        br[i] = re; bi[i] = im;
        if (fabs(re) > peak) peak = fabs(re);
        if (fabs(im) > peak) peak = fabs(im);
    }

    /*
     * One deliberate gain for the whole burst, from the configured amplitude.
     * Never a per-symbol or per-block normalisation: that would flatten the
     * envelope variation an 8-PSK RRC signal is supposed to have, and the
     * receiver's own scaling is global for the same reason.
     */
    g = (peak > 0.0) ? cfg->amplitude / peak : 0.0;
    for (i = 0; i < n; i++) {
        iq[2 * i]     = (float)(br[i] * g);
        iq[2 * i + 1] = (float)(bi[i] * g);
        au[i]         = (float)(br[i] * g);
    }

    free(h); free(br); free(bi);
    if (iq_out) { *iq_out = iq; } else free(iq);
    if (audio_out) { *audio_out = au; } else free(au);
    return n;

fail:
    free(h); free(br); free(bi); free(iq); free(au);
    return 0;
}
