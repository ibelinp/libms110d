/* chansim — see chansim.h. SPDX-License-Identifier: MIT */

#include <math.h>
#include <stdlib.h>
#include "chansim.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ------------------------------------------------------------------- RNG */

/* SplitMix64, matching the generator's shared RNG so a seed means the same
 * thing on both sides of the fence. */

uint64_t sm64_next(sm64_t *r)
{
    uint64_t z = (r->s += 0x9E3779B97F4A7C15ull);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
    return z ^ (z >> 31);
}
double sm64_uniform(sm64_t *r)
{
    return (double)(sm64_next(r) >> 11) * (1.0 / 9007199254740992.0);
}
double sm64_gauss(sm64_t *r)
{
    double u1 = sm64_uniform(r), u2 = sm64_uniform(r);
    if (u1 < 1e-12) u1 = 1e-12;
    return sqrt(-2.0 * log(u1)) * cos(2.0 * M_PI * u2);
}

/* ------------------------------------------------------- fading sequence */

/*
 * Unit-mean-power complex Rayleigh gain with a Gaussian Doppler spectrum.
 * The standards give the fading rate as a 2-sigma bandwidth, so sigma_f =
 * BW/2 and the Doppler POWER spectrum is exp(-f^2 / 2 sigma_f^2). Generated
 * at a low internal rate and interpolated up — standard practice, and vastly
 * cheaper than filtering at fs.
 */
ms110_cpx *fading_sequence(size_t count, double fs, double spread_hz,
                                  uint64_t seed)
{
    ms110_cpx *out = malloc(count * sizeof *out);
    double low_rate, dec, sigma_f, sigma_t, sigma_taps, henergy = 0.0, p = 0.0, norm;
    int half, k, hn;
    size_t nlow, i, n;
    double *h = NULL, *wr = NULL, *wi = NULL, *gr = NULL, *gi = NULL;
    sm64_t rng;

    if (!out) return NULL;
    if (spread_hz <= 0.0) {
        for (i = 0; i < count; i++) out[i] = 1.0 + 0.0 * I;
        return out;
    }

    low_rate = (spread_hz * 40.0 > 200.0) ? spread_hz * 40.0 : 200.0;
    dec = fs / low_rate; if (dec < 1.0) dec = 1.0;
    nlow = (size_t)((double)count / dec) + 64;

    sigma_f    = spread_hz / 2.0;
    sigma_t    = 1.0 / (2.0 * M_PI * sqrt(2.0) * sigma_f);
    sigma_taps = sigma_t * low_rate;
    half = (int)(4.0 * sigma_taps + 0.5); if (half < 1) half = 1;
    hn = 2 * half + 1;

    h  = malloc((size_t)hn * sizeof *h);
    wr = malloc((nlow + (size_t)2 * half) * sizeof *wr);
    wi = malloc((nlow + (size_t)2 * half) * sizeof *wi);
    gr = malloc(nlow * sizeof *gr);
    gi = malloc(nlow * sizeof *gi);
    if (!h || !wr || !wi || !gr || !gi) { free(out); out = NULL; goto done; }

    for (k = 0; k < hn; k++) {
        double d = (double)(k - half) / sigma_taps;
        h[k] = exp(-0.5 * d * d);
        henergy += h[k] * h[k];
    }
    henergy = sqrt(henergy);
    for (k = 0; k < hn; k++) h[k] /= henergy;

    rng.s = seed ? seed : 1;
    for (i = 0; i < nlow + (size_t)2 * half; i++) { wr[i] = sm64_gauss(&rng); wi[i] = sm64_gauss(&rng); }

    for (n = 0; n < nlow; n++) {
        double ar = 0.0, ai = 0.0;
        for (k = 0; k < hn; k++) { ar += h[k] * wr[n + (size_t)k]; ai += h[k] * wi[n + (size_t)k]; }
        gr[n] = ar; gi[n] = ai;
        p += ar * ar + ai * ai;
    }
    /* Unit MEAN POWER over this realisation (E|g|^2 = 1). Note the lab notes'
     * warning: power conservation on a fading channel is an ENSEMBLE property,
     * so a single realisation normalised this way is a convenience, not a
     * measurement — average over trials before believing a number. */
    norm = (p / (double)nlow > 0.0) ? 1.0 / sqrt(p / (double)nlow) : 1.0;
    for (n = 0; n < nlow; n++) { gr[n] *= norm; gi[n] *= norm; }

    for (n = 0; n < count; n++) {
        double t = (double)n / dec;
        size_t i0 = (size_t)t;
        double f;
        if (i0 > nlow - 2) i0 = nlow - 2;
        f = t - (double)i0;
        out[n] = (gr[i0] * (1.0 - f) + gr[i0 + 1] * f)
               + (gi[i0] * (1.0 - f) + gi[i0 + 1] * f) * I;
    }

done:
    free(h); free(wr); free(wi); free(gr); free(gi);
    return out;
}

/* ------------------------------------------------------------- channel */


int apply_channel(const ms110_cpx *x, size_t n, double fs,
                         const tap_t *taps, int ntaps, uint64_t seed,
                         ms110_cpx *out)
{
    sm64_t rng; int t; size_t i;
    rng.s = seed ? seed : 1;
    for (i = 0; i < n; i++) out[i] = 0.0 + 0.0 * I;
    for (t = 0; t < ntaps; t++) {
        double amp = pow(10.0, taps[t].power_db / 20.0);
        long d = (long)(taps[t].delay_sec * fs + 0.5);
        ms110_cpx *g = fading_sequence(n, fs, taps[t].doppler_hz,
                                       sm64_next(&rng) + (uint64_t)t);
        if (!g) return -1;
        for (i = (size_t)((d > 0) ? d : 0); i < n; i++)
            out[i] += amp * x[i - (size_t)d] * g[i];
        free(g);
    }
    return 0;
}

