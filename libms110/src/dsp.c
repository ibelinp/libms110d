/*
 * libms110 — front end: pulse shaping, symbol recovery, acquisition.
 * Copyright (c) 2026 Pieter Ibelings. SPDX-License-Identifier: MIT
 *
 * Ported from MS110Rx.swift (toSymbols / findSync / derotate). Clean-room from
 * MIL-STD-188-110A and -110D; no GPL implementation was consulted.
 */

#include <math.h>
#include <stdlib.h>
#include <string.h>
#include "dsp.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ------------------------------------------------------------ resampling */

static long gcd_l(long a, long b) { while (b) { long t = a % b; a = b; b = t; } return a; }

ms110_cpx *ms110_resample(const ms110_cpx *in, size_t n, long fs_in, long fs_out,
                          size_t *n_out)
{
    long g, L, M;
    /*
     * 24 taps per phase left a transition band so wide that a tone at 25 kHz
     * folded to -23 kHz only 9.3 dB down, and 26 kHz only 13.7 dB down. A
     * capture with a second station 25 kHz away would have dumped an image
     * across the lower half of the output. 64 taps sharpens the skirt at a
     * cost of 64 multiplies per output sample, which is nothing here.
     */
    int tpp = 64, ntaps, ph, j;
    double fc, *h = NULL;
    ms110_cpx *out = NULL;
    size_t m, nout;

    if (fs_in <= 0 || fs_out <= 0 || n == 0) return NULL;
    g = gcd_l(fs_in, fs_out);
    L = fs_out / g;                       /* interpolate */
    M = fs_in  / g;                       /* decimate    */
    ntaps = (int)L * tpp;
    nout = (size_t)((double)n * (double)L / (double)M);
    if (nout == 0) return NULL;

    h = malloc((size_t)ntaps * sizeof *h);
    out = malloc(nout * sizeof *out);
    if (!h || !out) { free(h); free(out); return NULL; }

    /* Windowed sinc at the lower of the two Nyquist limits, gain L. */
    /* Cut slightly inside Nyquist so the skirt is fully down by the fold
     * point rather than straddling it. */
    fc = 0.47 / (double)(L > M ? L : M);
    for (j = 0; j < ntaps; j++) {
        double t = (double)j - (double)(ntaps - 1) / 2.0;
        double x = 2.0 * M_PI * fc * t;
        double w = 0.42 - 0.5 * cos(2.0 * M_PI * j / (double)(ntaps - 1))
                        + 0.08 * cos(4.0 * M_PI * j / (double)(ntaps - 1));
        h[j] = (double)L * 2.0 * fc * ((fabs(x) < 1e-12) ? 1.0 : sin(x) / x) * w;
    }

    for (m = 0; m < nout; m++) {
        size_t p = m * (size_t)M;
        long n0 = (long)(p / (size_t)L);
        double ar = 0.0, ai = 0.0;
        ph = (int)(p % (size_t)L);
        for (j = 0; j * (int)L + ph < ntaps; j++) {
            long idx = n0 - j;
            double hv;
            if (idx < 0) break;
            if ((size_t)idx >= n) continue;
            hv = h[(size_t)(j * (int)L + ph)];
            ar += hv * creal(in[idx]);
            ai += hv * cimag(in[idx]);
        }
        out[m] = ar + ai * I;
    }
    free(h);
    *n_out = nout;
    return out;
}

/* ------------------------------------------------------------------- RRC */

int ms110_rrc_taps(int sps) { return 2 * MS110_RRC_SPAN * sps + 1; }

void ms110_rrc(double alpha, int sps, int span, double *h)
{
    int n = 2 * span * sps + 1, i;
    double e = 0.0;
    for (i = 0; i < n; i++) {
        double t = (double)(i - (n - 1) / 2) / (double)sps;
        if (fabs(t) < 1e-9) {
            h[i] = 1.0 - alpha + 4.0 * alpha / M_PI;
        } else if (fabs(fabs(4.0 * alpha * t) - 1.0) < 1e-9) {
            h[i] = alpha / sqrt(2.0) * ((1.0 + 2.0 / M_PI) * sin(M_PI / (4.0 * alpha))
                                      + (1.0 - 2.0 / M_PI) * cos(M_PI / (4.0 * alpha)));
        } else {
            double num = sin(M_PI * t * (1.0 - alpha))
                       + 4.0 * alpha * t * cos(M_PI * t * (1.0 + alpha));
            double den = M_PI * t * (1.0 - 16.0 * alpha * alpha * t * t);
            h[i] = num / den;
        }
        e += h[i] * h[i];
    }
    e = sqrt(e);
    for (i = 0; i < n; i++) h[i] /= e;
}

/* --------------------------------------------------- mix + matched filter */


/* ------------------------------------------------------ FFT convolution */

/*
 * Iterative radix-2 FFT, in place, n a power of two. No dependency, and no
 * ambition beyond what the matched filter needs.
 */
static void fft_run(ms110_cpx *a, size_t n, int inverse)
{
    size_t i, j, len;
    for (i = 1, j = 0; i < n; i++) {          /* bit-reversal permutation */
        size_t bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) { ms110_cpx t = a[i]; a[i] = a[j]; a[j] = t; }
    }
    for (len = 2; len <= n; len <<= 1) {
        double ang = (inverse ? 2.0 : -2.0) * M_PI / (double)len;
        ms110_cpx wl = cos(ang) + sin(ang) * I;
        for (i = 0; i < n; i += len) {
            ms110_cpx w = 1.0 + 0.0 * I;
            for (j = 0; j < len / 2; j++) {
                ms110_cpx u = a[i + j], v = a[i + j + len / 2] * w;
                a[i + j] = u + v;
                a[i + j + len / 2] = u - v;
                w *= wl;
            }
        }
    }
    if (inverse) for (i = 0; i < n; i++) a[i] /= (double)n;
}

/*
 * Overlap-save FIR. Returns 0 on success, -1 to fall back to the direct form.
 *
 * This is the acquisition search's inner cost: ms110_find_sync() runs a full
 * mix-and-filter for every frequency bin, and at sps=20 the RRC is 321 taps,
 * so the direct convolution is 321 complex MACs per sample per bin. The FFT
 * form is bit-exact to within rounding and roughly an order of magnitude
 * cheaper, which is most of what makes a Table XVI sweep affordable.
 */
static int fir_fft(const ms110_cpx *x, size_t n, const double *h, int hlen,
                   ms110_cpx *out)
{
    size_t B = 1024, step, pos;
    ms110_cpx *H = NULL, *buf = NULL;
    int rc = -1;
    size_t i;

    if (hlen <= 0 || n == 0) return -1;
    /* Block at least 4x the filter so the discarded head is a small fraction. */
    while (B < (size_t)hlen * 4) B <<= 1;
    if (B > n + (size_t)hlen) {                 /* short input: one block */
        B = 1;
        while (B < n + (size_t)hlen) B <<= 1;
    }
    step = B - (size_t)hlen + 1;

    H = calloc(B, sizeof *H);
    buf = malloc(B * sizeof *buf);
    if (!H || !buf) goto done;
    for (i = 0; i < (size_t)hlen; i++) H[i] = h[i];
    fft_run(H, B, 0);

    for (pos = 0; pos < n; pos += step) {
        size_t k;
        /*
         * Overlap-save: each block is preceded by hlen-1 samples of history,
         * zero before the start, which reproduces the direct form's behaviour
         * at i < hlen where it truncates the sum.
         */
        for (k = 0; k < B; k++) {
            long src = (long)pos - (long)hlen + 1 + (long)k;
            buf[k] = (src >= 0 && src < (long)n) ? x[src] : 0.0;
        }
        fft_run(buf, B, 0);
        for (k = 0; k < B; k++) buf[k] *= H[k];
        fft_run(buf, B, 1);
        for (k = 0; k < step && pos + k < n; k++)
            out[pos + k] = buf[(size_t)hlen - 1 + k];
    }
    rc = 0;
done:
    free(H); free(buf);
    return rc;
}

void ms110_mix_and_filter(const ms110_cpx *x, size_t n,
                          double carrier_hz, double fs,
                          const double *h, int hlen, ms110_cpx *out)
{
    /* Phasor recurrence rather than a cos/sin per sample; renormalised often
     * enough that the accumulated error stays far below the quantisation of
     * the input. */
    double dphi = -2.0 * M_PI * carrier_hz / fs;
    double rc = cos(dphi), rs = sin(dphi);
    double pr = 1.0, pi = 0.0;
    ms110_cpx *bb = malloc(n * sizeof *bb);
    size_t i;
    int j;

    if (!bb) { memset(out, 0, n * sizeof *out); return; }

    for (i = 0; i < n; i++) {
        double xr = creal(x[i]), xi = cimag(x[i]);
        bb[i] = (xr * pr - xi * pi) + (xr * pi + xi * pr) * I;
        {
            double nr = pr * rc - pi * rs;
            double ni = pr * rs + pi * rc;
            pr = nr; pi = ni;
        }
        if ((i & 0xFF) == 0xFF) {                 /* renormalise the phasor */
            double m = sqrt(pr * pr + pi * pi);
            if (m > 0) { pr /= m; pi /= m; }
        }
    }

    /* Causal real FIR, matching the reference's acc += h[j] * x[at - j]. */
    if (fir_fft(bb, n, h, hlen, out) != 0) {
        for (i = 0; i < n; i++) {
            int jmax = ((size_t)hlen <= i + 1) ? hlen : (int)(i + 1);
            double ar = 0.0, ai = 0.0;
            const ms110_cpx *p = bb + i;
            for (j = 0; j < jmax; j++) {
                ar += h[j] * creal(p[-j]);
                ai += h[j] * cimag(p[-j]);
            }
            out[i] = ar + ai * I;
        }
    }
    free(bb);
}

size_t ms110_sample_symbols(const ms110_cpx *y, size_t n, int sps, int gd,
                            ms110_cpx *out, size_t out_cap)
{
    size_t k = 0, i;
    double p = 0.0, scale;
    while (k < out_cap) {
        size_t centre = k * (size_t)sps + 2u * (size_t)gd;
        if (centre >= n) break;
        out[k++] = y[centre];
    }
    for (i = 0; i < k; i++) {
        double re = creal(out[i]), im = cimag(out[i]);
        p += re * re + im * im;
    }
    /* Global scale only: the amplitude variation across symbols is exactly
     * what the channel estimator has to see. */
    scale = (p > 0.0) ? sqrt((double)k / p) : 1.0;
    for (i = 0; i < k; i++) out[i] *= scale;
    return k;
}

size_t ms110_to_symbols(const ms110_cpx *x, size_t n, double carrier_hz,
                        double fs, int sps, ms110_cpx *out, size_t out_cap)
{
    int hlen = ms110_rrc_taps(sps), gd = (hlen - 1) / 2;
    double *h = malloc((size_t)hlen * sizeof *h);
    ms110_cpx *y = malloc(n * sizeof *y);
    size_t k = 0;
    if (h && y) {
        ms110_rrc(MS110_RRC_ALPHA, sps, MS110_RRC_SPAN, h);
        ms110_mix_and_filter(x, n, carrier_hz, fs, h, hlen, y);
        k = ms110_sample_symbols(y, n, sps, gd, out, out_cap);
    }
    free(h); free(y);
    return k;
}

size_t ms110_to_symbols2(const ms110_cpx *x, size_t n, double carrier_hz,
                         double fs, int sps, ms110_cpx *even, ms110_cpx *odd,
                         size_t out_cap)
{
    int hlen = ms110_rrc_taps(sps), gd = (hlen - 1) / 2, half = sps / 2;
    double *h = malloc((size_t)hlen * sizeof *h);
    ms110_cpx *y = malloc(n * sizeof *y);
    size_t k = 0, i;
    double p = 0.0, scale;

    if (!h || !y) { free(h); free(y); return 0; }
    ms110_rrc(MS110_RRC_ALPHA, sps, MS110_RRC_SPAN, h);
    ms110_mix_and_filter(x, n, carrier_hz, fs, h, hlen, y);

    while (k < out_cap) {
        size_t c = k * (size_t)sps + 2u * (size_t)gd;
        if (c >= n) break;
        even[k] = y[c];
        odd[k]  = (c + (size_t)half < n) ? y[c + (size_t)half] : 0.0;
        k++;
    }
    /* One scale for both branches. */
    for (i = 0; i < k; i++) {
        double re = creal(even[i]), im = cimag(even[i]);
        p += re * re + im * im;
    }
    scale = (p > 0.0) ? sqrt((double)k / p) : 1.0;
    for (i = 0; i < k; i++) { even[i] *= scale; odd[i] *= scale; }

    free(h); free(y);
    return k;
}

int ms110_tribit(ms110_cpx c)
{
    double a = atan2(cimag(c), creal(c));
    if (a < 0.0) a += 2.0 * M_PI;
    return ((int)floor(a / (M_PI / 4.0) + 0.5)) % 8;
}

void ms110_derotate(ms110_cpx *x, size_t n, double hz, double fs)
{
    double dphi = -2.0 * M_PI * hz / fs;
    double rc = cos(dphi), rs = sin(dphi);
    double pr = 1.0, pi = 0.0;
    size_t i;
    for (i = 0; i < n; i++) {
        double xr = creal(x[i]), xi = cimag(x[i]);
        x[i] = (xr * pr - xi * pi) + (xr * pi + xi * pr) * I;
        {
            double nr = pr * rc - pi * rs;
            double ni = pr * rs + pi * rc;
            pr = nr; pi = ni;
        }
        if ((i & 0xFF) == 0xFF) {
            double m = sqrt(pr * pr + pi * pi);
            if (m > 0) { pr /= m; pi /= m; }
        }
    }
}

/* ------------------------------------------------------- acquisition ref */

const ms110_cpx *ms110_acq_ref(void)
{
    static ms110_cpx ref[MS110_ACQ_SYMS];
    static int built = 0;
    if (!built) {
        static const int fixed[9] = { 0, 1, 3, 0, 1, 3, 1, 2, 0 };
        int ci, j;
        for (ci = 0; ci < 9; ci++) {
            for (j = 0; j < 32; j++) {
                int i = ci * 32 + j;
                int t = (ms110_sync_pattern[fixed[ci]][j] + ms110_sync_scramble[i % 32]) % 8;
                double ph = (double)t * M_PI / 4.0;
                ref[i] = cos(ph) + sin(ph) * I;
            }
        }
        built = 1;
    }
    return ref;
}

/* ------------------------------------------------------------ find sync */

typedef struct { double score; long at; double f; } cand_t;

static int cand_cmp(const void *a, const void *b)
{
    double x = ((const cand_t *)a)->score, y = ((const cand_t *)b)->score;
    return (x < y) ? 1 : (x > y) ? -1 : 0;
}

/*
 * Rank candidates instead of taking the global maximum, and keep them at least
 * one sync segment apart so a single strong preamble does not fill the list
 * with its own neighbouring offsets.
 */
static void cand_insert(cand_t *list, int *count, int cap, long min_sep,
                        double score, long at, double f)
{
    int i;
    for (i = 0; i < *count; i++) {
        if (labs(list[i].at - at) < min_sep) {
            if (score > list[i].score) {
                list[i].score = score; list[i].at = at; list[i].f = f;
            }
            return;
        }
    }
    if (*count < cap) {
        list[*count].score = score; list[*count].at = at; list[*count].f = f;
        (*count)++;
        return;
    }
    {   /* replace the weakest if this beats it */
        int worst = 0;
        for (i = 1; i < cap; i++) if (list[i].score < list[worst].score) worst = i;
        if (score > list[worst].score) {
            list[worst].score = score; list[worst].at = at; list[worst].f = f;
        }
    }
}


/* One correlation of the 288-symbol acquisition reference at a given start,
 * plus the fine frequency implied by the phase advance between its blocks. */
static void score_at(const ms110_cpx *y, long base, const ms110_cpx *ref,
                     int nblocks, int sps, double *score_out, double *ffine_out)
{
    ms110_cpx blocks[MS110_ACQ_SYMS / 32];
    double score = 0.0, ar = 0.0, ai = 0.0;
    int b, j;

    for (b = 0; b < nblocks; b++) {
        double cr = 0.0, ci = 0.0;
        for (j = 0; j < 32; j++) {
            int k = b * 32 + j;
            const ms110_cpx v = y[base + (long)k * sps];
            double yr = creal(v), yi = cimag(v);
            double rr = creal(ref[k]), ri = cimag(ref[k]);
            cr += yr * rr + yi * ri;
            ci += yi * rr - yr * ri;
        }
        blocks[b] = cr + ci * I;
        score += sqrt(cr * cr + ci * ci);
    }
    for (b = 0; b < nblocks - 1; b++) {
        double r0 = creal(blocks[b]),     i0 = cimag(blocks[b]);
        double r1 = creal(blocks[b + 1]), i1 = cimag(blocks[b + 1]);
        ar += r1 * r0 + i1 * i0;
        ai += i1 * r0 - r1 * i0;
    }
    *score_out = score;
    *ffine_out = atan2(ai, ar) / (2.0 * M_PI * (32.0 / MS110_SYMBOL_RATE));
}

int ms110_find_sync(const ms110_cpx *x, size_t n, double carrier_hz, double fs,
                    int sps, double freq_range_hz, double freq_step_hz,
                    ms110_sync_result_t *out, int out_cap)
{
    const ms110_cpx *ref = ms110_acq_ref();
    const int nblocks = MS110_ACQ_SYMS / 32;
    int hlen = ms110_rrc_taps(sps), gd = (hlen - 1) / 2;
    long span = (long)(MS110_ACQ_SYMS - 1) * sps;
    long limit = (long)n - span - 2L * gd;
    double *h = NULL;
    ms110_cpx *y = NULL;
    cand_t *cands = NULL;
    int ncand = 0, i, ret = 0, cstride, cblocks;
    double f;

    if (limit <= 0 || out_cap <= 0) return 0;

    h = malloc((size_t)hlen * sizeof *h);
    y = malloc(n * sizeof *y);
    cands = malloc((size_t)out_cap * sizeof *cands);
    if (!h || !y || !cands) { free(h); free(y); free(cands); return 0; }
    ms110_rrc(MS110_RRC_ALPHA, sps, MS110_RRC_SPAN, h);

    /*
     * COARSE pass, then refine. Evaluating every sample offset costs
     * MS110_ACQ_SYMS multiply-accumulates per offset per frequency bin, which
     * with 288 symbols and 21 bins was the single largest cost in the
     * receiver. The correlation peak is one symbol wide, so a stride of a
     * quarter symbol cannot step over it -- the worst case lands an eighth of
     * a symbol off the crest, which dents the score but not the ranking.
     *
     * The exact offset still matters downstream, so every surviving candidate
     * is then re-scanned at full resolution over +/-cstride. Refinement needs
     * the mixed signal at that candidate's frequency, so it re-mixes; the
     * cache makes that once per DISTINCT frequency rather than once per
     * candidate, and with the FFT filter a re-mix is cheap.
     */
    cstride = sps / 4;
    if (cstride < 1) cstride = 1;
    /*
     * MEASURED AND REJECTED: shortening the COARSE correlation to 96 of the
     * 288 reference symbols. It looked free -- 107 s file 37 s -> 25 s, ctest
     * 20.6 s -> 15.9 s, every synthetic test still passing -- and it wrecked
     * the real recordings:
     *
     *   MIL188-110A_4800_No_Interleave   3920 bytes + EOM  ->  NOTHING
     *   MIL188-110A_DIGI-VX              decoded           ->  NOTHING
     *   150L                             decoded           ->  NOTHING
     *   150S                             USB +0.0 Hz q=152 ->  LSB +225 Hz q=62
     *
     * That 4800 file is the only real off-air payload this project has ever
     * recovered. Three full Walsh blocks are NOT enough to rank a weak
     * preamble against noise, and the failure is silent: ctest is all clean
     * synthetic bursts and stayed green throughout. Coarse correlation stays
     * full length.
     */
    cblocks = nblocks;

    for (f = -freq_range_hz; f <= freq_range_hz + 1e-9; f += freq_step_hz) {
        long s0;
        ms110_mix_and_filter(x, n, carrier_hz + f, fs, h, hlen, y);
        for (s0 = 0; s0 < limit; s0 += cstride) {
            double score, ffine;
            score_at(y, s0 + 2L * gd, ref, cblocks, sps, &score, &ffine);
            cand_insert(cands, &ncand, out_cap, (long)MS110_SEG_SYMS * sps / 2,
                        score, s0 + 2L * gd, f);
        }
    }

    /*
     * Refine each candidate to the sample, and only now take the fine
     * frequency -- a quarter-symbol timing error biases it.
     *
     * Refinement re-mixes a WINDOW, not the record. It needs the signal at
     * that candidate's frequency, and re-filtering an entire 100-second
     * capture to examine one 288-symbol correlation was, on long files, more
     * expensive than the coarse search it was refining.
     *
     * Slicing is exact here. Mixing a slice starting at a different sample
     * applies one constant phase rotation to the whole window, and neither
     * statistic can see it: the score sums block MAGNITUDES, and the fine
     * frequency comes from phase DIFFERENCES between consecutive blocks, so
     * the rotation cancels in both. The slice carries hlen samples of history
     * so the filter output matches the full-length run.
     */
    {
        long wcap = span + 2L * cstride + 2L * gd + (long)hlen + 4;
        ms110_cpx *ysl = malloc((size_t)wcap * sizeof *ysl);
        for (i = 0; ysl && i < ncand; i++) {
            long c0 = cands[i].at - 2L * gd, lo, hi, s0, bestat = cands[i].at;
            long a_lo, a_hi, st, len;
            double bestsc = -1.0, bestff = 0.0;

            lo = c0 - cstride; if (lo < 0) lo = 0;
            hi = c0 + cstride; if (hi > limit - 1) hi = limit - 1;
            a_lo = lo + 2L * gd;
            a_hi = hi + 2L * gd + span;
            st = a_lo - hlen; if (st < 0) st = 0;
            len = a_hi - st + 1;
            if (st + len > (long)n) len = (long)n - st;
            if (len <= 0 || len > wcap) continue;

            ms110_mix_and_filter(x + st, (size_t)len, carrier_hz + cands[i].f,
                                 fs, h, hlen, ysl);
            for (s0 = lo; s0 <= hi; s0++) {
                double score, ffine;
                score_at(ysl, s0 + 2L * gd - st, ref, nblocks, sps, &score, &ffine);
                if (score > bestsc) { bestsc = score; bestat = s0 + 2L * gd; bestff = ffine; }
            }
            if (bestsc >= 0.0) {
                cands[i].score = bestsc;
                cands[i].at    = bestat;
                cands[i].f    += bestff;
            }
        }
        free(ysl);
    }

    qsort(cands, (size_t)ncand, sizeof *cands, cand_cmp);
    for (i = 0; i < ncand; i++) {
        out[i].start_sample = cands[i].at;
        out[i].freq_hz      = cands[i].f;
        out[i].score        = cands[i].score;
    }
    ret = ncand;
    free(h); free(y); free(cands);
    return ret;
}
