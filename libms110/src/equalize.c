/*
 * libms110 — channel equalization.
 * Copyright (c) 2026 Pieter Ibelings. SPDX-License-Identifier: MIT
 *
 * This is lab-note item 1, the blocking item. What is here now is the
 * PORT OF THE REFERENCE (probe-snapshot gain tracking + an NLMS DFE), kept so
 * the C library reproduces the Swift baseline exactly and any improvement can
 * be measured against it rather than argued about:
 *
 *   static multipath alone   SER 0.0007 @ 2 ms       works
 *   flat fading alone        SER 0.0000 @ 1 Hz       works
 *   both together            SER 0.22-0.55           fails — the real HF case
 *
 * The diagnosis is in the lab notes and is not re-derived here: under ISI the
 * channel is not a scalar, so estimating one complex gain from a probe block
 * smeared by its neighbours and dividing by it is the wrong model.
 */

#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <stdlib.h>
#include "dsp.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define TRACK_WINDOW  16
#define FF_TAPS       16
#define FB_TAPS        8

static ms110_cpx unit_phase(int tribit)
{
    double ph = (double)tribit * M_PI / 4.0;
    return cos(ph) + sin(ph) * I;
}

static int slice_tribit(ms110_cpx y, ms110_cpx *hard)
{
    int t = ms110_tribit(y);
    *hard = unit_phase(t);
    return t;
}

/*
 * Slice a DATA symbol to the phases the rate can actually produce.
 *
 * Before scrambling, data symbols are BPSK at 75/150/300/600 (tribits 0 and 4)
 * and QPSK at 1200 (0,2,4,6); only 2400/4800 use all eight. The scrambler adds
 * a known rotation per symbol, so the legal set is (k*8/order + scr) mod 8 —
 * still just two or four points, simply somewhere different each time. Slicing
 * 8-ary discards that, and it is free to keep: a binary decision needs far
 * less SNR than an eight-way one, and it is exactly the margin a fading
 * channel eats.
 */
int ms110_slice_data(ms110_cpx y, int scr, int order, ms110_cpx *hard)
{
    int step, k, bt = 0;
    double best = -1e300;
    if (order <= 0 || order >= 8) return slice_tribit(y, hard);
    step = 8 / order;
    for (k = 0; k < order; k++) {
        int t = (k * step + scr) & 7;
        double ph = (double)t * M_PI / 4.0;
        double d = creal(y) * cos(ph) + cimag(y) * sin(ph);
        if (d > best) { best = d; bt = t; }
    }
    *hard = unit_phase(bt);
    return bt;
}

/*
 * Probe-snapshot gain tracking: least-squares one-tap channel estimate over
 * each run of known symbols, linearly interpolated between runs, divided out.
 * Fixes flat fading outright; does nothing for multipath+fading.
 */
static void track_gain(const ms110_cpx *syms, size_t n, const int8_t *map,
                       ms110_cpx *out)
{
    typedef struct { double idx, re, im; } pt_t;
    pt_t *pts = malloc(n * sizeof *pts);
    size_t npts = 0, i = 0, p = 0, k;

    if (!pts) { memcpy(out, syms, n * sizeof *syms); return; }

    while (i < n) {
        size_t j;
        double gr = 0.0, gi = 0.0, e = 0.0;
        if (map[i] < 0) { i++; continue; }
        j = i;
        while (j < n && map[j] >= 0 && j - i < TRACK_WINDOW) j++;
        for (k = i; k < j; k++) {
            ms110_cpx r = unit_phase(map[k]);
            double rr = creal(r), ri = cimag(r);
            double yr = creal(syms[k]), yi = cimag(syms[k]);
            gr += yr * rr + yi * ri;
            gi += yi * rr - yr * ri;
            e += 1.0;
        }
        if (e > 0.0) {
            pts[npts].idx = (double)(i + j - 1) / 2.0;
            pts[npts].re = gr / e;
            pts[npts].im = gi / e;
            npts++;
        }
        i = j;
    }
    if (npts < 2) { memcpy(out, syms, n * sizeof *syms); free(pts); return; }

    for (i = 0; i < n; i++) {
        double x = (double)i, gr, gi, d;
        pt_t a, b;
        while (p + 2 < npts && pts[p + 1].idx < x) p++;
        a = pts[p];
        b = pts[(p + 1 < npts) ? p + 1 : npts - 1];
        gr = a.re; gi = a.im;
        if (b.idx > a.idx) {
            double t = (x - a.idx) / (b.idx - a.idx);
            if (t < 0.0) t = 0.0;
            if (t > 1.0) t = 1.0;
            gr = a.re + (b.re - a.re) * t;
            gi = a.im + (b.im - a.im) * t;
        }
        d = gr * gr + gi * gi;
        if (d > 1e-9) {
            double yr = creal(syms[i]), yi = cimag(syms[i]);
            out[i] = ((yr * gr + yi * gi) / d) + ((yi * gr - yr * gi) / d) * I;
        } else {
            out[i] = syms[i];
        }
    }
    free(pts);
}

/* NLMS decision-feedback equalizer. Trains on every known symbol and runs
 * decision-directed across the data. The slicer is always 8-ary: the
 * scrambler spreads every rate's constellation subset over all eight phases. */
typedef struct {
    ms110_cpx ff[FF_TAPS], fb[FB_TAPS];
    ms110_cpx rbuf[FF_TAPS], dbuf[FB_TAPS];
    double mu_train, mu_dd;
} dfe_t;

static void dfe_init(dfe_t *d)
{
    memset(d, 0, sizeof *d);
    d->ff[FF_TAPS / 3] = 1.0 + 0.0 * I;
    d->mu_train = 0.30;
    d->mu_dd    = 0.08;
}

static int dfe_step(dfe_t *st, ms110_cpx r, int known, ms110_cpx *ysoft)
{
    ms110_cpx y = 0.0 + 0.0 * I, dec, hard;
    double er, ei, energy = 1e-6, g, mu;
    int i, t;

    for (i = FF_TAPS - 1; i > 0; i--) st->rbuf[i] = st->rbuf[i - 1];
    st->rbuf[0] = r;

    for (i = 0; i < FF_TAPS; i++) y += st->ff[i] * st->rbuf[i];
    for (i = 0; i < FB_TAPS; i++) y -= st->fb[i] * st->dbuf[i];

    t = slice_tribit(y, &hard);
    if (ysoft) *ysoft = y;
    if (known >= 0) { dec = unit_phase(known); mu = st->mu_train; }
    else            { dec = hard;              mu = st->mu_dd;    }

    er = creal(dec) - creal(y);
    ei = cimag(dec) - cimag(y);
    for (i = 0; i < FF_TAPS; i++)
        energy += creal(st->rbuf[i]) * creal(st->rbuf[i]) + cimag(st->rbuf[i]) * cimag(st->rbuf[i]);
    for (i = 0; i < FB_TAPS; i++)
        energy += creal(st->dbuf[i]) * creal(st->dbuf[i]) + cimag(st->dbuf[i]) * cimag(st->dbuf[i]);
    g = mu / energy;

    for (i = 0; i < FF_TAPS; i++) {              /* w += mu * e * conj(x) */
        double xr = creal(st->rbuf[i]), xi = cimag(st->rbuf[i]);
        st->ff[i] += (g * (er * xr + ei * xi)) + (g * (ei * xr - er * xi)) * I;
    }
    for (i = 0; i < FB_TAPS; i++) {
        double xr = creal(st->dbuf[i]), xi = cimag(st->dbuf[i]);
        st->fb[i] -= (g * (er * xr + ei * xi)) + (g * (ei * xr - er * xi)) * I;
    }
    for (i = FB_TAPS - 1; i > 0; i--) st->dbuf[i] = st->dbuf[i - 1];
    st->dbuf[0] = dec;

    return (known >= 0) ? known : t;
}

/* ---------------------------------------------------------------- RLS DFE */

/*
 * RLS-adapted decision-feedback equalizer.
 *
 * Why RLS and not more NLMS gradient steps: the training available in the data
 * phase is 16 symbols per frame at 2400/4800 and 20 at the mid rates — one
 * snapshot every ~20 ms — against a channel moving at 1-5 Hz. Gradient descent
 * cannot converge inside a window that short. RLS converges in roughly 2N
 * samples, which fits. The MathWorks 110B reference example names an RLS
 * equalizer for the same reason (REFERENCES.md).
 *
 * Textbook complex RLS (Haykin), with the equalizer output y = w^H x:
 *
 *     pi = P x ;  k = pi / (lambda + x^H pi)
 *     xi = d - w^H x
 *     w  = w + k conj(xi)
 *     P  = (P - k x^H P) / lambda
 *
 * The regressor x holds the feedforward line and the NEGATED decision line, so
 * one dot product covers both halves.
 */
typedef struct {
    int        nff, nfb, n;
    double     lambda;
    ms110_cpx *w, *x, *P, *pi_, *tmp;
} rls_t;

static void rls_free(rls_t *r)
{
    free(r->w); free(r->x); free(r->P); free(r->pi_); free(r->tmp);
    memset(r, 0, sizeof *r);
}

static int rls_init(rls_t *r, int nff, int nfb, double lambda, double delta)
{
    int i;
    memset(r, 0, sizeof *r);
    r->nff = nff; r->nfb = nfb; r->n = nff + nfb; r->lambda = lambda;
    r->w   = calloc((size_t)r->n, sizeof *r->w);
    r->x   = calloc((size_t)r->n, sizeof *r->x);
    r->P   = calloc((size_t)r->n * (size_t)r->n, sizeof *r->P);
    r->pi_ = calloc((size_t)r->n, sizeof *r->pi_);
    r->tmp = calloc((size_t)r->n, sizeof *r->tmp);
    if (!r->w || !r->x || !r->P || !r->pi_ || !r->tmp) { rls_free(r); return -1; }
    for (i = 0; i < r->n; i++) r->P[(size_t)i * r->n + i] = (1.0 / delta) + 0.0 * I;
    r->w[nff / 3] = 1.0 + 0.0 * I;                 /* centre spike, as NLMS */
    return 0;
}

static int rls_step(rls_t *r, ms110_cpx rin, int known, int dd_adapt, int *raw,
                    int scr, int order, ms110_cpx *ysoft)
{
    int i, j, n = r->n, nff = r->nff;
    ms110_cpx y = 0.0 + 0.0 * I, dec, hard, denom = 0.0 + 0.0 * I;
    ms110_cpx xi;
    int t;

    for (i = nff - 1; i > 0; i--) r->x[i] = r->x[i - 1];
    r->x[0] = rin;

    for (i = 0; i < n; i++) y += conj(r->w[i]) * r->x[i];

    t = ms110_slice_data(y, scr, order, &hard);
    if (raw) *raw = t;
    if (ysoft) *ysoft = y;
    dec = (known >= 0) ? unit_phase(known) : hard;
    xi  = dec - y;

    /* Adapting on our own decisions is what poisons a DFE once the channel
     * fades: a wrong decision is fed back AND trained on, so the equalizer
     * chases the error. Skipping the update on unknown symbols freezes the
     * weights between probes instead. */
    if (known < 0 && !dd_adapt) {
        for (i = n - 1; i > nff; i--) r->x[i] = r->x[i - 1];
        if (r->nfb > 0) r->x[nff] = -dec;
        return t;
    }

    /* pi = P x, denom = lambda + x^H pi */
    for (i = 0; i < n; i++) {
        ms110_cpx acc = 0.0 + 0.0 * I;
        const ms110_cpx *row = r->P + (size_t)i * n;
        for (j = 0; j < n; j++) acc += row[j] * r->x[j];
        r->pi_[i] = acc;
        denom += conj(r->x[i]) * acc;
    }
    denom += r->lambda;

    /* k = pi / denom, reusing pi_ as k */
    for (i = 0; i < n; i++) r->pi_[i] /= denom;

    for (i = 0; i < n; i++) r->w[i] += r->pi_[i] * conj(xi);

    /* tmp = x^H P (row vector), then P = (P - k tmp) / lambda */
    for (j = 0; j < n; j++) {
        ms110_cpx acc = 0.0 + 0.0 * I;
        for (i = 0; i < n; i++) acc += conj(r->x[i]) * r->P[(size_t)i * n + j];
        r->tmp[j] = acc;
    }
    for (i = 0; i < n; i++) {
        ms110_cpx *row = r->P + (size_t)i * n;
        ms110_cpx ki = r->pi_[i];
        for (j = 0; j < n; j++) row[j] = (row[j] - ki * r->tmp[j]) / r->lambda;
    }

    /* Shift the decision line. It is stored negated so the single dot product
     * above subtracts the feedback contribution. */
    for (i = n - 1; i > nff; i--) r->x[i] = r->x[i - 1];
    if (r->nfb > 0) r->x[nff] = -dec;

    return (known >= 0) ? known : t;
}

/* ------------------------------------------------------------ dispatch */

void ms110_eq_default(ms110_eq_cfg_t *c)
{
    memset(c, 0, sizeof *c);     /* frac and friends were left uninitialised */
    c->algo       = MS110_EQ_LSDFE;
    c->ff_taps    = 16;
    c->fb_taps    = 8;
    /*
     * 0.92 was the NOISELESS optimum from item 1. Under noise the RLS seed IS
     * the receiver on hard realisations (the saturated scorer hands it the
     * burst — lab note 2w), and there the optimum moves: a 5-seed sweep at
     * 18 dB, 2 ms / 1 Hz long interleave measured the collapse realisations
     * at 0.92/0.96/0.97: seed 2 0.242/0.132/0.113, seed 3 0.253/0.145/0.151,
     * while the clean seeds were IDENTICAL at every lambda (the LS profile
     * wins there, so the seed never shows). 0.96 halves the collapse SER and
     * risks nothing measurable. lab note 2aa.
     */
    c->lambda     = 0.96;
    c->delta      = 0.01;
    c->gain_track = 0;
    c->dd_adapt   = 1;
    c->lag_pre    = 4;
    c->lag_post   = 12;
    c->iters      = 2;
    c->est_step   = 16;
    c->est_win    = 48;
    /* Pass 0 is always probe-only; this governs the ITERATION passes, which
     * refine with decisions. Forcing it on makes every pass identical. */
    c->probe_only = 0;
    c->dfe_delay  = 0;
    c->ff_taps_fixed = 0;
    c->constel_order = 0;
}

static ms110_eq_cfg_t g_cfg;
static int g_cfg_set = 0;
static ms110_eq_eval_fn g_eval = NULL;
static void *g_eval_user = NULL;

void ms110_eq_set_eval(ms110_eq_eval_fn fn, void *user)
{ g_eval = fn; g_eval_user = user; }

double ms110_eq_eval(const uint8_t *tribits, size_t n)
{ return g_eval ? g_eval(tribits, n, g_eval_user) : -1.0; }

void ms110_eq_set_default(const ms110_eq_cfg_t *c) { g_cfg = *c; g_cfg_set = 1; }

void ms110_eq_get_default(ms110_eq_cfg_t *c)
{
    if (!g_cfg_set) { ms110_eq_default(&g_cfg); g_cfg_set = 1; }
    *c = g_cfg;
}

void ms110_equalize(const ms110_cpx *syms, const ms110_cpx *odd, size_t n,
                    const int8_t *map, uint8_t *tribits_out)
{
    ms110_eq_cfg_t cfg;
    ms110_eq_get_default(&cfg);
    ms110_equalize_cfg(syms, odd, n, map, NULL, &cfg, tribits_out, NULL, NULL);
}

void ms110_equalize_cfg(const ms110_cpx *syms, const ms110_cpx *odd, size_t n,
                        const int8_t *full_map, const uint8_t *scr,
                        const ms110_eq_cfg_t *cfg, uint8_t *tribits_out,
                        ms110_cpx *soft_out, double *rel_out)
{
    const ms110_cpx *in = syms;
    ms110_cpx *tracked = NULL;
    int8_t *map = malloc(n);
    size_t i;

    /*
     * MEASURED AND REJECTED: holding out every 4th probe block for honest
     * scoring cost more than it bought. At 5 ms the estimator is already
     * starved — it needs a 31-symbol known run and a probe block is 16 — so
     * removing a quarter of the probes pushed data SER from 0.47 to 0.54, and
     * 2 ms from 0.0006 to 0.0010. Train on everything.
     */
    if (!map) {
        for (i = 0; i < n; i++) {
            tribits_out[i] = (uint8_t)ms110_tribit(syms[i]);
            if (soft_out) soft_out[i] = syms[i];
            if (rel_out)  rel_out[i]  = 1.0;
        }
        return;
    }
    memcpy(map, full_map, n);

    /* MS110_EQ_GT: force probe-snapshot gain tracking on/off (task 7). */
    {
        const char *e = getenv("MS110_EQ_GT");
        int gt = e ? atoi(e) : cfg->gain_track;
        if (gt || cfg->algo == MS110_EQ_NLMS) {
        tracked = malloc(n * sizeof *tracked);
        if (!tracked) {
            for (i = 0; i < n; i++) {
                tribits_out[i] = (uint8_t)ms110_tribit(syms[i]);
                if (soft_out) soft_out[i] = syms[i];
                if (rel_out)  rel_out[i]  = 1.0;
            }
            return;
        }
        track_gain(syms, n, map, tracked);
        in = tracked;
        }
    }

    /* The RLS seed has no channel estimate, so it cannot say which symbols to
     * trust; equal weights until an LS profile overwrites them. */
    if (rel_out) for (i = 0; i < n; i++) rel_out[i] = 1.0;

    if (cfg->algo == MS110_EQ_RLS || cfg->algo == MS110_EQ_LSDFE) {
        rls_t r;
        double seed_score = 1.0;
        uint8_t *seed_raw = malloc(n);
        /*
         * The SEED's own geometry, distinct from the LS profiles'. On hard
         * fading realisations the seed IS the receiver (the LS passes lose
         * the score), so these were swept against note 2z's named seeds
         * rather than inherited from the profile table:
         *
         *   ff 16 (profile geometry)  seed2 0.132  seed3 0.145
         *   ff 12                            0.102        0.112
         *   ff 10                            0.096        0.101   <- default
         *   ff  8                            0.295        0.270   (too short
         *                                    for the 4.8-symbol spread)
         *
         * Fewer taps than the LS profiles because RLS pays noise gain per tap
         * on every update; the LS estimator averages over est_win and can
         * afford the wider window. Clean realisations are unaffected — the
         * LS profile wins there and the seed never shows.
         */
        /*
         * TWO seed geometries, chosen per burst by measured probe error.
         *
         * The right span depends on the delay spread, which is not known in
         * advance, and the dependence is strong in BOTH directions (lab
         * note 2ae, data SER on the named failing seeds):
         *
         *                      2 ms / 18 dB      5 ms / 30 dB
         *   ff10/fb5 (short)   0.096  0.101      0.464  0.446
         *   ff24/fb12 (long)   0.205  0.233      0.108  0.097
         *
         * A fixed choice is wrong by 2-4x on whichever channel it was not
         * tuned for. So both run, and the one whose RAW slicer decisions
         * disagree less with the known symbols wins. That metric is bounded,
         * cannot saturate the way the re-encode BER does at low SNR, and is
         * the same yardstick the LS passes are scored with.
         *
         * MS110_RLS_FF pins a single geometry (the sweeps depend on it).
         */
        /*
         * Each geometry carries its OWN forgetting factor, swept jointly
         * against the named seeds (lab note 2af): the short seed lives on the
         * 2 ms channel where 0.96 is optimal (2aa); the long seed exists for
         * 5 ms, where with rich training the sharp optimum is 0.98 — row 5
         * measured 1.04e-2 / 0 / 4.75e-2 / 3.77e-1 at 0.96 / 0.98 / 0.99 /
         * 0.995. One global lambda would sacrifice whichever channel it was
         * not tuned for.
         */
        static const struct { int ff, fb; double lam; } seeds[4] =
            { {10, 5, 0.96}, {24, 12, 0.98},
              /* Fast-fading pair (task 7): at 2 ms / 5 Hz nothing in the
               * library tracks, and lambda was the only lever that moved —
               * 0.88 gives memory of ~8 symbols, short enough to follow a
               * 5 Hz fade between probes. Selection cost is one more RLS
               * run; the probe-err pick is immune to the extra candidate on
               * channels where it loses (lab note 2ai). */
              {10, 5, 0.88},
              /* Both axes at once (300/150/75 at 5 ms AND 5 Hz): the long
               * span for the spread, fast forgetting for the fade. */
              {24, 12, 0.90} };
        int s_dd = cfg->dd_adapt, pinned = 0, s_ff = 0, s_fb = 0, g;
        double s_lam = cfg->lambda, s_delta = cfg->delta;
        double best_err = 2.0;
        uint8_t *g_tri = malloc(n), *g_raw = malloc(n);
        ms110_cpx *g_soft = soft_out ? malloc(n * sizeof *g_soft) : NULL;

        if (cfg->ff_taps_fixed) { s_ff = cfg->ff_taps; s_fb = cfg->fb_taps; pinned = 1; }
        {
            const char *e;
            if ((e = getenv("MS110_RLS_LAMBDA"))) s_lam = atof(e);
            if ((e = getenv("MS110_RLS_DELTA")))  s_delta = atof(e);
            if ((e = getenv("MS110_RLS_FF"))) { s_ff = atoi(e); s_fb = s_ff / 2; pinned = 1; }
            if ((e = getenv("MS110_RLS_DD")))   s_dd = atoi(e);
        }

        for (g = 0; g < (pinned ? 1 : 4) && g_tri && g_raw
                    && (!soft_out || g_soft); g++) {
            int ff = pinned ? s_ff : seeds[g].ff;
            int fb = pinned ? s_fb : seeds[g].fb;
            double lam = pinned ? s_lam : seeds[g].lam;
            double err = 2.0;
            if (getenv("MS110_RLS_LAMBDA")) lam = s_lam;   /* sweep override */
            if (rls_init(&r, ff, fb, lam, s_delta) != 0) continue;
            for (i = 0; i < n; i++) {
                int raw = 0;
                g_tri[i] = (uint8_t)rls_step(&r, in[i], map[i], s_dd,
                                             &raw, scr ? scr[i] : 0,
                                             cfg->constel_order,
                                             g_soft ? &g_soft[i] : NULL);
                g_raw[i] = (uint8_t)raw;
            }
            rls_free(&r);
            /*
             * Plain disagreement over the KNOWN positions, computed here
             * rather than via ms110_probe_error_rate: that function needs the
             * data-phase probe STRUCTURE and returns its NO_SCORE sentinel on
             * an all-known map — which is exactly what the turbo pass feeds
             * this loop. First version used it, both geometries scored 1e9,
             * neither was kept, and the turbo silently ran on the raw-slicer
             * fallback: row 3 regressed from PASS to its pre-turbo BER with
             * no error message anywhere. A selector must not depend on the
             * frame shape of the map it is given.
             */
            {
                long known = 0, wrong = 0;
                for (i = 0; i < n; i++) {
                    if (full_map[i] < 0) continue;
                    known++;
                    if (g_raw[i] != (uint8_t)full_map[i]) wrong++;
                }
                err = known ? (double)wrong / (double)known : 2.0;
            }
            if (getenv("MS110_EQ_VERBOSE"))
                fprintf(stderr, "      seed ff%-2d       -> probe err %.4f%s\n",
                        ff, err, err < best_err ? "  <= kept" : "");
            if (err < best_err) {
                best_err = err;
                memcpy(tribits_out, g_tri, n);
                if (seed_raw) memcpy(seed_raw, g_raw, n);
                if (soft_out) memcpy(soft_out, g_soft, n * sizeof *soft_out);
            }
        }
        if (best_err > 1.5) {           /* nothing ran: raw slicer fallback */
            for (i = 0; i < n; i++) {
                tribits_out[i] = (uint8_t)ms110_tribit(in[i]);
                if (soft_out) soft_out[i] = in[i];
                if (seed_raw) seed_raw[i] = tribits_out[i];
            }
        }
        free(g_tri); free(g_raw); free(g_soft);
        /* Scored with the SAME function the LS passes use, or the comparison
         * is rigged in the seed's favour. */
        seed_score = seed_raw ? ms110_probe_error_rate(seed_raw, full_map, NULL, n)
                              : MS110_EQ_NO_SCORE;
        {   /* Prefer the decoded-data metric when one is available. */
            double e = ms110_eq_eval(tribits_out, n);
            if (e >= 0.0) seed_score = e;
        }
        free(seed_raw);
        /* The RLS pass above is the seed: it supplies the tentative decisions
         * that widen the estimation window past the 16 probe symbols a frame
         * actually carries. It is also a CANDIDATE — the LS passes only win if
         * they score better on the probe symbols. */
        if (getenv("MS110_EQ_VERBOSE"))
            fprintf(stderr, "      RLS seed         -> score %.4f\n", seed_score);
        if (cfg->algo == MS110_EQ_LSDFE) {
            /*
             * Delay spread is not known in advance and the best equalizer
             * geometry depends on it: a short span wins at 2 ms and loses at
             * 5 ms, a long span the other way round. Rather than pick one and
             * be wrong half the time, run both and let the probe-symbol score
             * decide — the same self-measurement the passes already use, one
             * level up. Profiles are ordered short-first so a tie keeps the
             * cheaper geometry.
             */
            /*
             * T/2 is implemented and selectable (cfg.frac) but is NOT in this
             * list. Measured: as a third profile it cost 2 ms more than it won
             * at 5 ms — 0.0006 -> 0.0122 at 2 ms, against a 0.276 -> 0.258
             * gain at 5 ms that is swamped anyway by the estimation error
             * there. Every profile added is another chance for the probe
             * scorer to pick wrong, so a profile has to earn its place.
             */
            static const struct {
                int ff, fb, pre, post, delay, frac, est_win, iters;
            } profiles[] = {
                /* ~2 ms: decision-aided refinement converges (0.22 -> 0.03). */
                { 16,  8, 2,  8, 12, 0,  48, 2 },
                /*
                 * ~5 ms. Refinement is NOT clearly right here — pinned
                 * probe-only pooling measured 0.13 against 0.29 with
                 * refinement — but taking pass 0 alone measured worse overall
                 * (0.32), because profile 0 then wins the cross-profile
                 * comparison on a score that flatters it. Two iterations is
                 * the best measured whole-system setting; the real fix is a
                 * scorer that can compare a probe-only estimate against a
                 * decision-aided one, which neither the probe-error rate nor
                 * the re-encode BER manages. See lab-note item 1.
                 */
                { 24, 12, 2, 12, 12, 0, 160, 2 }
            };
            uint8_t *seed = malloc(n), *cand = malloc(n);
            /* The winning profile's SOFT output has to travel with its hard
             * output, or the back end would get one profile's confidences
             * against another's decisions. */
            ms110_cpx *cand_soft = soft_out ? malloc(n * sizeof *cand_soft) : NULL;
            double *cand_rel = rel_out ? malloc(n * sizeof *cand_rel) : NULL;
            if (seed && cand && (!soft_out || cand_soft) && (!rel_out || cand_rel)) {
                /*
                 * Compare LS profiles against EACH OTHER, never against the
                 * RLS seed. Scoring on training symbols favours the seed
                 * structurally: RLS adapts on every known symbol, so its slice
                 * at a probe reflects a filter updated moments earlier, while
                 * the LS-DFE gets no such local advantage. Measured at 5 ms:
                 * the seed scored better and was worse in truth (0.47 against
                 * 0.23). The seed survives only if every LS profile fails.
                 */
                double best = seed_score;
                unsigned pi;
                memcpy(seed, tribits_out, n);
                for (pi = 0; pi < sizeof profiles / sizeof *profiles; pi++) {
                    ms110_eq_cfg_t c = *cfg;
                    double sc;
                    if (cfg->ff_taps_fixed) {
                        if (pi > 0) break;      /* bench pinned the geometry */
                    } else {
                        c.ff_taps  = profiles[pi].ff;
                        c.fb_taps  = profiles[pi].fb;
                        c.lag_pre  = profiles[pi].pre;
                        c.lag_post = profiles[pi].post;
                        c.dfe_delay = profiles[pi].delay;
                        c.frac      = profiles[pi].frac;
                        c.est_win   = profiles[pi].est_win;
                        c.iters     = profiles[pi].iters;
                    }
                    {   /* A/B knobs for lab-note task 9. */
                        const char *e;
                        if ((e = getenv("MS110_EQ_ITERS")))  c.iters = atoi(e);
                        if ((e = getenv("MS110_EQ_PROBEONLY"))) c.probe_only = atoi(e);
                        if ((e = getenv("MS110_EQ_PRE")))    c.lag_pre  = atoi(e);
                        if ((e = getenv("MS110_EQ_POST")))   c.lag_post = atoi(e);
                        if ((e = getenv("MS110_EQ_ESTWIN"))) c.est_win  = atoi(e);
                        if ((e = getenv("MS110_EQ_DELAY")))  c.dfe_delay = atoi(e);
                        if ((e = getenv("MS110_EQ_FF"))) {
                            c.ff_taps = atoi(e);
                            c.fb_taps = c.ff_taps / 2;
                        }
                    }
                    ms110_ls_dfe(in, odd, n, map, full_map, scr, &c, seed,
                                 seed_score, cand, cand_soft, cand_rel);
                    sc = ms110_ls_last_score();
                    if (getenv("MS110_EQ_VERBOSE"))
                        fprintf(stderr, "      profile %u ff%d fb%d pre%d post%d d%d %s -> score %.4f%s\n",
                                pi, c.ff_taps, c.fb_taps, c.lag_pre, c.lag_post,
                                c.dfe_delay, c.frac ? "T/2" : "T  ", sc,
                                sc < best ? "  <= new best" : "");
                    /* MS110_EQ_FORCELS: take the LS profile regardless of
                     * score. Diagnostic for lab note 2w -- at low SNR the
                     * scorer saturates at the re-encode random floor and can
                     * no longer rank candidates at all. */
                    if (sc < best || getenv("MS110_EQ_FORCELS")) {
                        best = sc;
                        memcpy(tribits_out, cand, n);
                        if (soft_out) memcpy(soft_out, cand_soft, n * sizeof *cand_soft);
                        if (rel_out)  memcpy(rel_out,  cand_rel,  n * sizeof *cand_rel);
                    }
                    /* best == NO_SCORE at the end means every profile failed
                     * structurally, and tribits_out still holds the RLS seed —
                     * which is the correct answer then (75 bps, for instance,
                     * carries no probes at all). */
                }
            }
            free(seed); free(cand); free(cand_soft); free(cand_rel);
        }
    } else {
        dfe_t dfe;
        dfe_init(&dfe);
        for (i = 0; i < n; i++)
            tribits_out[i] = (uint8_t)dfe_step(&dfe, in[i], map[i],
                                               soft_out ? &soft_out[i] : NULL);
    }
    free(tracked);
    free(map);
}
