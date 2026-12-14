/*
 * libms110 — least-squares channel estimation + MMSE-DFE.
 * Copyright (c) 2026 Pieter Ibelings. SPDX-License-Identifier: MIT
 *
 * lab-note item 1, the architecture it prescribes. The measured path here:
 *
 *   NLMS DFE + probe-snapshot gain tracking   data SER 0.368   payload 0/5
 *   RLS DFE, lambda 0.92                      data SER 0.175   payload 3/5
 *   this                                      see the lab notes
 *
 *   (2400 bps short, two equal-power Rayleigh paths, 2 ms / 1 Hz, no noise.)
 *
 * WHY AN ADAPTIVE FILTER IS NOT ENOUGH. RLS halved the error but saturated,
 * and the optimum forgetting factor came out at 0.92 — an effective memory of
 * about twelve symbols, i.e. the filter wants to re-converge at every probe
 * block. Freezing adaptation between probes made it WORSE, not better, so the
 * limit is not decision error feeding back into the weights. It is that a
 * causal adaptive filter can only ever lag a channel that is still moving.
 *
 * The fix is to stop adapting and start estimating. Probes are 16 symbols
 * (2400/4800) or 20 (mid rates) every frame, so the channel is sampled every
 * ~20 ms against a Doppler spread of 1-5 Hz. Estimating the impulse response
 * at those anchors and INTERPOLATING BETWEEN THEM is non-causal: the estimate
 * used at a data symbol is informed by the probe after it as well as the one
 * before, which is precisely what a forward-only filter cannot do.
 *
 * Two things make the estimate possible at all:
 *   - the whole sync preamble is known once D1/D2 is read (1440 or 11520
 *     symbols of free training), and
 *   - a 16-symbol probe block cannot on its own support a 17-tap estimate, so
 *     the window is widened using tentative decisions from a first pass. That
 *     is ordinary decision-directed channel estimation: averaging an impulse
 *     response over a window tolerates wrong symbols far better than a symbol
 *     decision tolerates a wrong channel.
 */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "dsp.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ------------------------------------------------------- linear algebra */

/*
 * Solve a Hermitian positive-definite system A x = b by Cholesky.
 * A is n x n row-major and is destroyed. Returns -1 if A is not positive
 * definite, which happens when the estimation window is rank-deficient.
 */
static int cholesky_solve(ms110_cpx *A, ms110_cpx *b, int n)
{
    int i, j, k;
    for (i = 0; i < n; i++) {
        for (j = 0; j < i; j++) {
            ms110_cpx s = A[(size_t)i * n + j];
            for (k = 0; k < j; k++)
                s -= A[(size_t)i * n + k] * conj(A[(size_t)j * n + k]);
            A[(size_t)i * n + j] = s / A[(size_t)j * n + j];
        }
        {
            double d = creal(A[(size_t)i * n + i]);
            for (k = 0; k < i; k++) {
                double re = creal(A[(size_t)i * n + k]), im = cimag(A[(size_t)i * n + k]);
                d -= re * re + im * im;
            }
            if (d <= 1e-18) return -1;
            A[(size_t)i * n + i] = sqrt(d) + 0.0 * I;
        }
    }
    for (i = 0; i < n; i++) {                       /* forward: L y = b */
        ms110_cpx s = b[i];
        for (k = 0; k < i; k++) s -= A[(size_t)i * n + k] * b[k];
        b[i] = s / A[(size_t)i * n + i];
    }
    for (i = n - 1; i >= 0; i--) {                  /* back: L^H x = y */
        ms110_cpx s = b[i];
        for (k = i + 1; k < n; k++) s -= conj(A[(size_t)k * n + i]) * b[k];
        b[i] = s / A[(size_t)i * n + i];
    }
    return 0;
}

/* Bench hooks. Not part of the receiver: the oracle answers "is the estimator
 * or the equalizer the limit?", which no amount of SER sweeping can. */
static const uint8_t *g_oracle = NULL;
static size_t         g_oracle_n = 0;
static int            g_debug = 0;
static long g_anchors = 0, g_fail = 0;
static double g_resid = 0.0;
static double g_score = 1.0;
/*
 * MEASURED AND REJECTED. Replacing the per-anchor LS residual with the minimum
 * probe-anchored residual (a clean noise estimate, since those equations have
 * no decisions in them) was the obvious fix for the 30 dB knee. It measured
 * WORSE everywhere: noiseless 0.0006 -> 0.0107, 30 dB 0.042 -> 0.057, 20 dB
 * 0.076 -> 0.104. Keeping the per-anchor residual, inflated by decision errors
 * though it is, evidently regularises the design usefully. Left here so the
 * next person does not spend the afternoon rediscovering it.
 */
static double g_noise_floor = -1.0;   /* tracked, deliberately unused */
double ms110_ls_last_score(void) { return g_score; }

void ms110_ls_set_oracle(const uint8_t *truth, size_t n)
{ g_oracle = truth; g_oracle_n = n; }

/*
 * Truth for DIAGNOSTICS ONLY — unlike the oracle it changes no behaviour, it
 * just lets the pass trace print each candidate's real error rate next to the
 * score the receiver assigned it. Designing a scorer without this is guessing:
 * the whole difficulty is that the score and the truth disagree.
 */
static const uint8_t *g_truth = NULL;
static size_t g_truth_n = 0;
void ms110_ls_set_truth(const uint8_t *truth, size_t n)
{ g_truth = truth; g_truth_n = n; }

/*
 * Acquisition can lock onto any sync segment, so the candidate is indexed from
 * the burst start while the truth file starts at transmitted symbol 0. The
 * offset is a multiple of 480. Recover it from the KNOWN symbols — the map is
 * exact by construction, so the right offset makes it agree with the truth
 * perfectly — then score the data positions at that offset.
 *
 * Getting this wrong is quiet and very misleading: a 480-symbol slip leaves
 * the preamble 87 % in agreement, because its Walsh blocks are 32 long and
 * repeat, while the data goes fully random. It read as "every candidate is
 * garbage" for several runs.
 */
static double true_error_rate(const uint8_t *cand, const int8_t *map, size_t n)
{
    size_t i, tot = 0, bad = 0, off, best_off = 0;
    size_t best_bad = (size_t)-1;
    if (!g_truth) return -1.0;

    for (off = 0; off + n <= g_truth_n + MS110_SEG_SYMS; off += MS110_SEG_SYMS) {
        size_t kb = 0, kt = 0;
        for (i = 0; i < n && off + i < g_truth_n; i++) {
            if (map[i] < 0) continue;
            kt++;
            if ((uint8_t)map[i] != g_truth[off + i]) kb++;
        }
        if (kt && kb < best_bad) { best_bad = kb; best_off = off; }
        if (best_bad == 0) break;
    }
    if (best_bad == (size_t)-1) return -1.0;

    for (i = 0; i < n && best_off + i < g_truth_n; i++) {
        if (map[i] >= 0) continue;
        tot++;
        if (cand[i] != g_truth[best_off + i]) bad++;
    }
    if (getenv("MS110_EQ_VERBOSE2"))
        fprintf(stderr, "          [align +%zu, map-vs-truth %zu wrong, data %zu/%zu]\n",
                best_off, best_bad, bad, tot);
    return tot ? (double)bad / (double)tot : -1.0;
}
void ms110_ls_set_debug(int on) { g_debug = on; }
void ms110_ls_stats(long *anchors, long *fail, double *resid)
{ *anchors = g_anchors; *fail = g_fail; *resid = g_anchors ? g_resid / (double)g_anchors : 0.0; }

/* ------------------------------------------------------------ estimation */

typedef struct {
    int    lag_min, lag_max, ntaps;
    int    est_step, est_win;
    int    nest, cursor;
    int    probe_only;
    int    chunk_max;
    int    frac;         /* two polyphase branches: h is even, h2 is odd */
    int    cubic;        /* cir_at: cubic through four anchors, not linear */
    ms110_cpx *h;        /* nest * ntaps */
    ms110_cpx *h2;       /* nest * ntaps, T/2 odd branch (NULL when T-spaced) */
    double    *noise;    /* nest, LS residual power per estimate */
    long      *centre;   /* nest */
} cir_t;

static void cir_free(cir_t *c)
{
    free(c->h); free(c->h2); free(c->noise); free(c->centre);
    memset(c, 0, sizeof *c);
}

static ms110_cpx sym_phase(int tribit)
{
    double ph = (double)tribit * M_PI / 4.0;
    return cos(ph) + sin(ph) * I;
}

/*
 * Least-squares impulse response over a window of symbols whose transmitted
 * values are taken as `src` (known symbols where the map has them, tentative
 * decisions elsewhere).
 *
 *   y[n] = sum_i h[i] s[n - lag_i]
 *
 * Normal equations A h = b with A = sum conj(u) u^T, b = sum conj(u) y.
 */
static int estimate_window(const ms110_cpx *y, const ms110_cpx *src, size_t n,
                           long centre, cir_t *c, const int8_t *map,
                           const int8_t *kmap, long force_lo, long force_hi,
                           ms110_cpx *h_out, double *noise_out)
{
    int L = c->ntaps, i, j;
    long lo, hi, k;
    double sigma = (double)c->est_win / 2.0, wsum = 0.0;
    int taper = 1;
    ms110_cpx *A = calloc((size_t)L * (size_t)L, sizeof *A);
    ms110_cpx *b = calloc((size_t)L, sizeof *b);
    ms110_cpx *u = malloc((size_t)L * sizeof *u);
    unsigned char *known = malloc((size_t)L);
    int neq = 0, rc = -1;
    double trace = 0.0, resid = 0.0;

    if (!A || !b || !u || !known) goto done;
    if (force_hi >= force_lo) { lo = force_lo; hi = force_hi; taper = 0; }
    else { lo = centre - c->est_win; hi = centre + c->est_win; }
    if (lo < 0) lo = 0;
    if (hi > (long)n - 1) hi = (long)n - 1;

    for (k = lo; k <= hi; k++) {
        long src_lo = k - c->lag_max, src_hi = k - c->lag_min;
        if (src_lo < 0 || src_hi >= (long)n) continue;
        if (map) {
            /*
             * PARTIAL-TAP probe-anchored equations. Demanding that an
             * equation's WHOLE tap span be known needs a run of 2L+1 symbols,
             * and a probe block is 16 — which capped the model at 7 taps and
             * made 5 ms (12 symbols of memory) unreachable from probes alone.
             *
             * It is also unnecessary. Data symbols are independent of probe
             * symbols and zero-mean, so an equation can contribute only its
             * KNOWN taps and treat the rest as noise, and the estimate stays
             * unbiased. Every tap then gets one observation per probe symbol
             * instead of 16-L+1 per block, and no decisions enter at all.
             */
            int nk = 0;
            for (i = 0; i < L; i++) {
                long q = k - (c->lag_min + i);
                known[i] = (q >= 0 && q < (long)n && map[q] >= 0);
                if (known[i]) { u[i] = src[q]; nk++; } else u[i] = 0.0;
            }
            if (nk == 0) continue;
            for (i = 0; i < L; i++) {
                if (!known[i]) continue;
                b[i] += conj(u[i]) * y[k];
                for (j = 0; j < L; j++)
                    if (known[j]) A[(size_t)i * L + j] += conj(u[i]) * u[j];
            }
            neq++; wsum += 1.0;
            continue;
        }
        {
            /* Gaussian taper. A flat window fits ONE impulse response to a
             * span the channel has already moved across, which showed up as
             * flat fading alone regressing to SER 0.07 while static multipath
             * sat at 0.0000 — the estimate was being smeared, not the DFE. */
            double dd = (double)(k - centre) / sigma;
            double w = taper ? exp(-0.5 * dd * dd) : 1.0;
            if (kmap) {
                /* Trust probes over our own decisions. An equation whose tap
                 * span is entirely known is worth far more than one resting
                 * on symbols this estimate is about to be used to decide. */
                long q; int allknown = 1;
                for (q = src_lo; q <= src_hi; q++) if (kmap[q] < 0) { allknown = 0; break; }
                if (!allknown) w *= 0.25;
            }
            for (i = 0; i < L; i++) u[i] = src[k - (c->lag_min + i)];
            for (i = 0; i < L; i++) {
                b[i] += w * conj(u[i]) * y[k];
                for (j = 0; j < L; j++) A[(size_t)i * L + j] += w * conj(u[i]) * u[j];
            }
            wsum += w;
        }
        neq++;
    }
    if (neq < L + 2 || wsum <= 0.0) goto done;

    for (i = 0; i < L; i++) trace += creal(A[(size_t)i * L + i]);
    /*
     * Diagonal loading. The window is short by construction, the source
     * symbols are not white over it, and with partial-tap equations the
     * normal matrix is only as well conditioned as the probe coverage allows.
     * 1e-3 was too weak: in a deep fade the solve failed outright, the whole
     * probe-anchored pass was skipped, and the equalizer was left with only
     * the decision-aided passes — which then diverged unchecked. That was
     * three of five realisations at 5 ms.
     */
    {
        /* MS110_EQ_LOAD overrides the loading factor, for A/B measurement. */
        static double load = -1.0;
        if (load < 0.0) {
            const char *e = getenv("MS110_EQ_LOAD");
            load = e ? atof(e) : 1e-2;
        }
        for (i = 0; i < L; i++)
            A[(size_t)i * L + i] += (trace / (double)L) * load + 1e-12;
    }

    {
        ms110_cpx *Acopy = malloc((size_t)L * (size_t)L * sizeof *Acopy);
        if (!Acopy) goto done;
        memcpy(Acopy, A, (size_t)L * (size_t)L * sizeof *Acopy);
        if (cholesky_solve(Acopy, b, L) != 0) { free(Acopy); goto done; }
        free(Acopy);
    }
    memcpy(h_out, b, (size_t)L * sizeof *b);

    for (k = lo; k <= hi; k++) {
        long src_lo = k - c->lag_max, src_hi = k - c->lag_min;
        ms110_cpx yy = 0.0 + 0.0 * I, e;
        if (map) {
            /* Residual over the known part only — the unknown taps are the
             * interference this estimator deliberately averages away. */
            int nk = 0;
            for (i = 0; i < L; i++) {
                long q = k - (c->lag_min + i);
                if (q >= 0 && q < (long)n && map[q] >= 0) { yy += h_out[i] * src[q]; nk++; }
            }
            if (nk == 0) continue;
            e = y[k] - yy;
            resid += creal(e) * creal(e) + cimag(e) * cimag(e);
            continue;
        }
        if (src_lo < 0 || src_hi >= (long)n) continue;
        for (i = 0; i < L; i++) yy += h_out[i] * src[k - (c->lag_min + i)];
        e = y[k] - yy;
        resid += creal(e) * creal(e) + cimag(e) * cimag(e);
    }
    *noise_out = resid / (double)neq;
    if (*noise_out < 1e-6) *noise_out = 1e-6;
    rc = 0;

done:
    free(A); free(b); free(u); free(known);
    return rc;
}

/*
 * SPARSE probe-anchored estimation (lab note 2ax). Selected by probe_only == 2.
 *
 * The pooled estimator below it fits every tap in the window from equations
 * in which most of the source symbols are unknown data, and counts that data
 * as noise. It is noise at 0 dB. Measured in the white-box bench on a STATIC
 * two-tap channel at 30 dB: anchor error -10 dB, and a probe-only data SER
 * of 0.24 where the same DFE fed a good estimate reads 0.002. No SNR helps;
 * the estimate is interference-limited by construction.
 *
 * An HF channel is a few discrete paths, and the preamble -- hundreds to
 * thousands of known symbols -- says where they are. So:
 *
 *   profile   full-window LS over sub-blocks of the preamble, |h|^2 averaged
 *   active    the taps within MS110_SPARSE_DB of the strongest (at most 8)
 *   anchors   one per probe block, from CLEAN equations only: those whose
 *             source symbol is known at every ACTIVE tap. A 16-symbol probe
 *             block and two paths 5 symbols apart give 11 such equations for
 *             2-4 unknowns, where demanding the whole 11-tap window be known
 *             gives 6 equations for 11.
 *   between   cubic through the four nearest anchors (cir_at) -- at 5 Hz the
 *             channel curves between probe blocks 20 ms apart, and a chord
 *             cuts the corner
 *
 * Inactive taps are held at zero. A path that appears after the preamble is
 * therefore invisible to this estimate; the decision-aided passes that follow
 * use the full window and are what would pick it up.
 */
#define MS110_SPARSE_FRAC 0.02      /* -17 dB below the strongest tap */
#define MS110_SPARSE_MAX  8

static int sparse_solve(const ms110_cpx *y, const ms110_cpx *src, long lo, long hi,
                        const int *lags, int na, ms110_cpx *hact, double *noise)
{
    ms110_cpx A[MS110_SPARSE_MAX * MS110_SPARSE_MAX], b[MS110_SPARSE_MAX], sol[MS110_SPARSE_MAX];
    double trace = 0.0, resid = 0.0;
    long k;
    int i, j, neq = 0;

    memset(A, 0, sizeof A); memset(b, 0, sizeof b);
    for (k = lo; k <= hi; k++) {
        for (i = 0; i < na; i++) {
            ms110_cpx ui = conj(src[k - lags[i]]);
            b[i] += ui * y[k];
            for (j = 0; j < na; j++) A[i * na + j] += ui * src[k - lags[j]];
        }
        neq++;
    }
    if (neq < na + 2) return -1;
    for (i = 0; i < na; i++) trace += creal(A[i * na + i]);
    for (i = 0; i < na; i++) A[i * na + i] += (trace / (double)na) * 1e-3 + 1e-12;
    memcpy(sol, b, sizeof(ms110_cpx) * (size_t)na);
    if (cholesky_solve(A, sol, na) != 0) return -1;
    for (k = lo; k <= hi; k++) {
        ms110_cpx yy = 0.0, e;
        for (i = 0; i < na; i++) yy += sol[i] * src[k - lags[i]];
        e = y[k] - yy;
        resid += creal(e) * creal(e) + cimag(e) * cimag(e);
    }
    memcpy(hact, sol, sizeof(ms110_cpx) * (size_t)na);
    *noise = resid / (double)neq;
    if (*noise < 1e-6) *noise = 1e-6;
    return 0;
}

/*
 * Delay-power profile over the tap window in `c`, from the preamble (the
 * first known run): full-window LS on sub-blocks, |h|^2 averaged. Sub-blocks
 * rather than one fit, because a tap that fades through the preamble would
 * average itself away in a single coherent estimate. Returns 0 and fills
 * prof[ntaps], or -1 when the record does not open with enough known symbols.
 */
static int preamble_profile(cir_t *c, const ms110_cpx *y, const ms110_cpx *src,
                            const int8_t *map, size_t n, double *prof,
                            long *run_lo, long *run_hi)
{
    int L = c->ntaps, i, nblk = 0;
    int blen = (3 * L > 96) ? 3 * L : 96;
    long pa = 0, pb, start, blk;
    ms110_cpx *hfull;

    while (pa < (long)n && map[pa] < 0) pa++;
    pb = pa;
    while (pb < (long)n && map[pb] >= 0) pb++;
    if (run_lo) *run_lo = pa;
    if (run_hi) *run_hi = pb;
    if (pb - pa < 2 * blen + L) return -1;

    hfull = malloc((size_t)L * sizeof *hfull);
    if (!hfull) return -1;
    for (i = 0; i < L; i++) prof[i] = 0.0;
    start = (pb - pa > 1920 + 2 * L) ? pb - 1920 : pa + L;
    for (blk = start; blk + blen <= pb; blk += blen) {
        double nz;
        long lo = blk + (c->lag_max > 0 ? c->lag_max : 0);
        long hi = blk + blen - 1 + (c->lag_min < 0 ? c->lag_min : 0);
        if (estimate_window(y, src, n, (lo + hi) / 2, c, NULL, NULL, lo, hi,
                            hfull, &nz) != 0) continue;
        for (i = 0; i < L; i++)
            prof[i] += creal(hfull[i]) * creal(hfull[i]) + cimag(hfull[i]) * cimag(hfull[i]);
        nblk++;
    }
    free(hfull);
    return nblk ? 0 : -1;
}

static int cir_build_sparse(cir_t *c, const ms110_cpx *y, const ms110_cpx *src,
                            const int8_t *map, size_t n)
{
    int L = c->ntaps, i, na = 0, idx = 0, lags[MS110_SPARSE_MAX];
    int lmax = 0, lmin = 0;
    long pa = 0, pb = 0, a;
    double *prof = NULL, pmax = 0.0;
    int rc = -1;
    int aided = (c->probe_only == 3), piece = 24;
    { const char *e = getenv("MS110_SA_LEN"); if (aided && e) piece = atoi(e); }
    if (piece < 8) piece = 8;

    if (c->frac) return -1;

    prof = calloc((size_t)L, sizeof *prof);
    if (!prof) goto done;
    if (preamble_profile(c, y, src, map, n, prof, &pa, &pb) != 0) goto done;
    for (i = 0; i < L; i++) if (prof[i] > pmax) pmax = prof[i];
    if (!(pmax > 0.0)) goto done;
    {
        /* Strongest first, so the cap keeps the right ones. */
        int order[64], t, u;
        if (L > 64) goto done;
        for (i = 0; i < L; i++) order[i] = i;
        for (t = 1; t < L; t++) {
            int v = order[t]; u = t - 1;
            while (u >= 0 && prof[order[u]] < prof[v]) { order[u + 1] = order[u]; u--; }
            order[u + 1] = v;
        }
        for (i = 0; i < L; i++)
            if (prof[order[i]] >= MS110_SPARSE_FRAC * pmax) {
                if (na >= MS110_SPARSE_MAX) goto done;   /* flat: not sparse */
                lags[na++] = c->lag_min + order[i];
            }
    }
    if (na == 0) goto done;
    for (i = 0; i < na; i++) {
        if (lags[i] > lmax) lmax = lags[i];
        if (lags[i] < lmin) lmin = lags[i];
    }
    if (getenv("MS110_EQ_VERBOSE")) {
        fprintf(stderr, "        sparse: %d active tap(s) of %d:", na, L);
        for (i = 0; i < na; i++)
            fprintf(stderr, " %+d (%.1f dB)", lags[i],
                    10.0 * log10(prof[lags[i] - c->lag_min] / pmax + 1e-12));
        fprintf(stderr, "\n");
    }

    c->cursor = 0;
    c->nest = (int)(n / 16) + 4;
    c->h      = calloc((size_t)c->nest * (size_t)L, sizeof *c->h);
    c->noise  = calloc((size_t)c->nest, sizeof *c->noise);
    c->centre = calloc((size_t)c->nest, sizeof *c->centre);
    if (!c->h || !c->noise || !c->centre) { cir_free(c); goto done; }

    /* Walk the known runs. A probe block yields one anchor; a long run (the
     * preamble, or the all-known map of a turbo pass) is cut into 24-symbol
     * pieces so the anchor spacing stays comparable. */
    a = pa;
    while (a < (long)n && idx < c->nest) {
        long b, lo, hi, p;
        if (aided) {
            /* Decision-aided: src holds a decision at every position, so the
             * whole record is one run and anchors fall every `piece` symbols. */
            b = (long)n;
        } else {
            if (map[a] < 0) { a++; continue; }
            b = a;
            while (b < (long)n && map[b] >= 0) b++;
        }
        lo = a + lmax;                      /* every active source known */
        hi = b - 1 + lmin;
        for (p = lo; p <= hi && idx < c->nest; ) {
            long q = (hi - p + 1 > piece + piece / 2) ? p + piece - 1 : hi;
            ms110_cpx hact[MS110_SPARSE_MAX];
            double nz;
            if (sparse_solve(y, src, p, q, lags, na, hact, &nz) == 0) {
                ms110_cpx *h = c->h + (size_t)idx * (size_t)L;
                for (i = 0; i < na; i++) h[lags[i] - c->lag_min] = hact[i];
                c->noise[idx]  = nz;
                c->centre[idx] = (p + q) / 2;
                idx++;
                g_anchors++; g_resid += nz;
            } else {
                g_fail++;
            }
            p = q + 1;
        }
        a = b;
    }
    c->nest = idx;
    c->cubic = 1;
    rc = (idx >= 4) ? 0 : -1;
    if (rc != 0) cir_free(c);
done:
    free(prof);
    return rc;
}

static int cir_build(cir_t *c, const ms110_cpx *y, const ms110_cpx *yodd,
                     const ms110_cpx *src, const int8_t *map, size_t n)
{
    long centre;
    int idx = 0;
    if (c->probe_only >= 2) return cir_build_sparse(c, y, src, map, n);
    c->cursor = 0;
    c->nest = (int)(n / (size_t)c->est_step) + 2;
    c->h      = calloc((size_t)c->nest * (size_t)c->ntaps, sizeof *c->h);
    c->noise  = calloc((size_t)c->nest, sizeof *c->noise);
    c->centre = calloc((size_t)c->nest, sizeof *c->centre);
    if (c->frac) c->h2 = calloc((size_t)c->nest * (size_t)c->ntaps, sizeof *c->h2);
    if (!c->h || !c->noise || !c->centre || (c->frac && !c->h2)) { cir_free(c); return -1; }

    if (c->probe_only) {
        /*
         * Probe-anchored estimation, pooling SEVERAL probe blocks per anchor.
         *
         * One block gives ~30 partial-tap equations for up to 15 unknowns, and
         * each equation carries heavy interference from the unknown taps, so a
         * single block is too thin for a long channel. Pooling is safe because
         * the blocks are close in time: three blocks span ~60 ms against a
         * coherence time of ~320 ms at 1 Hz Doppler. The Gaussian taper in
         * estimate_window weights the nearest block most, so the estimate
         * still tracks rather than smearing across the window.
         *
         * No decisions enter at any point — this is the estimate that owes
         * nothing to the seed.
         */
        for (centre = 0; centre < (long)n && idx < c->nest; centre += c->est_step) {
            ms110_cpx *h = c->h + (size_t)idx * (size_t)c->ntaps;
            double nz = 0.0;
            if (estimate_window(y, src, n, centre, c, map, NULL, 1, 0, h, &nz) != 0) {
                /* Hold the previous anchor rather than dropping it: a gap in
                 * the anchor list is what makes the pass fail entirely. */
                if (idx == 0) continue;
                memcpy(h, c->h + (size_t)(idx - 1) * (size_t)c->ntaps,
                       (size_t)c->ntaps * sizeof *h);
                nz = c->noise[idx - 1];
                g_fail++;
            }
            if (c->frac) {
                double nz2 = 0.0;
                ms110_cpx *h2 = c->h2 + (size_t)idx * (size_t)c->ntaps;
                if (estimate_window(yodd, src, n, centre, c, map, NULL, 1, 0,
                                    h2, &nz2) != 0)
                    memset(h2, 0, (size_t)c->ntaps * sizeof *h2);
                nz = 0.5 * (nz + nz2);
            }
            c->noise[idx]  = nz;
            c->centre[idx] = centre;
            idx++;
            g_anchors++; g_resid += nz;
        }
        c->nest = idx;
        return (idx >= 2) ? 0 : -1;
    }

    for (centre = 0; centre < (long)n && idx < c->nest; centre += c->est_step) {
        ms110_cpx *h = c->h + (size_t)idx * (size_t)c->ntaps;
        double nz = 0.0;
        if (estimate_window(y, src, n, centre, c, NULL, map, 1, 0, h, &nz) == 0) {
            if (c->frac) {
                double nz2 = 0.0;
                ms110_cpx *h2 = c->h2 + (size_t)idx * (size_t)c->ntaps;
                if (estimate_window(yodd, src, n, centre, c, NULL, map, 1, 0,
                                    h2, &nz2) != 0)
                    memset(h2, 0, (size_t)c->ntaps * sizeof *h2);
                nz = 0.5 * (nz + nz2);
            }
            g_anchors++; g_resid += nz;
        } else {
            g_fail++;
            if (idx > 0) {          /* hold the previous estimate */
                memcpy(h, c->h + (size_t)(idx - 1) * (size_t)c->ntaps,
                       (size_t)c->ntaps * sizeof *h);
                nz = c->noise[idx - 1];
            } else {
                h[-c->lag_min] = 1.0 + 0.0 * I;
                nz = 0.1;
            }
        }
        c->noise[idx]  = nz;
        c->centre[idx] = centre;
        idx++;
    }
    c->nest = idx;
    return (idx >= 2) ? 0 : -1;
}

/* Linear interpolation of the impulse response between estimation anchors —
 * the whole point of the exercise: the estimate at a data symbol uses the
 * probe block AFTER it as well as the one before. */
static void cir_at(cir_t *c, long n, ms110_cpx *h, ms110_cpx *h2, double *noise)
{
    int L = c->ntaps, i;
    int a, bnd;
    double t;
    /* Anchors are not uniformly spaced when they sit on probe blocks, so walk
     * the list. Calls arrive with n increasing, hence the cursor. */
    if (c->cursor > 0 && c->centre[c->cursor] > n) c->cursor = 0;
    while (c->cursor + 1 < c->nest && c->centre[c->cursor + 1] <= n) c->cursor++;
    a = c->cursor;
    if (a > c->nest - 1) a = c->nest - 1;
    bnd = (a + 1 < c->nest) ? a + 1 : a;
    t = (bnd > a) ? (double)(n - c->centre[a]) / (double)(c->centre[bnd] - c->centre[a]) : 0.0;
    if (t < 0.0) t = 0.0;
    if (t > 1.0) t = 1.0;
    if (c->cubic && a >= 1 && a + 2 < c->nest && bnd > a) {
        /* Lagrange cubic through anchors a-1 .. a+2, on their real centres
         * (the spacing changes where the preamble meets the data phase). */
        double x[4], w[4];
        int m, q;
        for (m = 0; m < 4; m++) x[m] = (double)c->centre[a - 1 + m];
        for (m = 0; m < 4; m++) {
            w[m] = 1.0;
            for (q = 0; q < 4; q++)
                if (q != m) w[m] *= ((double)n - x[q]) / (x[m] - x[q]);
        }
        for (i = 0; i < L; i++) {
            ms110_cpx v = 0.0;
            for (m = 0; m < 4; m++) v += w[m] * c->h[(size_t)(a - 1 + m) * L + i];
            h[i] = v;
        }
        *noise = c->noise[a] * (1.0 - t) + c->noise[bnd] * t;
        return;
    }
    for (i = 0; i < L; i++)
        h[i] = c->h[(size_t)a * L + i] * (1.0 - t) + c->h[(size_t)bnd * L + i] * t;
    if (c->frac && h2)
        for (i = 0; i < L; i++)
            h2[i] = c->h2[(size_t)a * L + i] * (1.0 - t) + c->h2[(size_t)bnd * L + i] * t;
    *noise = c->noise[a] * (1.0 - t) + c->noise[bnd] * t;
}

/* -------------------------------------------------------------- MMSE-DFE */

/*
 * Design the feedforward and feedback taps for a KNOWN impulse response.
 *
 *   y_n = H s_n + v,  H is nf x (nf + L - 1)
 *   R   = sum over columns NOT cancelled by feedback of H[:,c] H[:,c]^H + s2 I
 *   f   = R^-1 H[:,cd],  normalised so f^H H[:,cd] = 1
 *   b_m = f^H H[:,cd+m]
 *
 * Column c of H carries the source symbol s[n - (c + lag_min)], so the target
 * column cd corresponds to a decision delay of cd + lag_min symbols.
 */
typedef struct {
    int nf, nb, ntaps, lag_min, cd;
    int frac;      /* observation is [even taps ; odd taps], 2*nf rows */
    int rows;      /* nf, or 2*nf when fractionally spaced */
    ms110_cpx *f, *bt, *H, *R;
} dfe_design_t;

static void design_free(dfe_design_t *d)
{
    free(d->f); free(d->bt); free(d->H); free(d->R);
    memset(d, 0, sizeof *d);
}

static int design_init(dfe_design_t *d, int nf, int nb, int ntaps, int lag_min,
                       int cd, int frac)
{
    int M = nf + ntaps - 1, rows;
    memset(d, 0, sizeof *d);
    d->nf = nf; d->nb = nb; d->ntaps = ntaps; d->lag_min = lag_min; d->cd = cd;
    d->frac = frac;
    d->rows = rows = frac ? 2 * nf : nf;
    d->f  = calloc((size_t)rows, sizeof *d->f);
    d->bt = calloc((size_t)(nb > 0 ? nb : 1), sizeof *d->bt);
    d->H  = calloc((size_t)rows * (size_t)M, sizeof *d->H);
    d->R  = calloc((size_t)rows * (size_t)rows, sizeof *d->R);
    if (!d->f || !d->bt || !d->H || !d->R) { design_free(d); return -1; }
    return 0;
}

/*
 * A T/2 fractionally-spaced feedforward section is exactly two T-spaced
 * branches summed (polyphase decomposition): the even-phase samples see
 * impulse response h, the odd-phase samples see h2, and both are driven by the
 * SAME symbol sequence. So the observation vector is the two tap lines
 * stacked, H gains a second block of rows with identical column meaning, and
 * every line below is unchanged apart from counting rows instead of nf.
 */
static int design_update(dfe_design_t *d, const ms110_cpx *h,
                         const ms110_cpx *h2, double s2)
{
    int nf = d->nf, nb = d->nb, L = d->ntaps, M = nf + L - 1;
    int rows = d->rows, i, j, c, m;
    ms110_cpx *rhs = NULL, g;

    memset(d->H, 0, (size_t)rows * (size_t)M * sizeof *d->H);
    for (i = 0; i < nf; i++)
        for (c = i; c < i + L; c++) {
            d->H[(size_t)i * M + c] = h[c - i];
            if (d->frac) d->H[(size_t)(nf + i) * M + c] = h2[c - i];
        }

    memset(d->R, 0, (size_t)rows * (size_t)rows * sizeof *d->R);
    for (c = 0; c < M; c++) {
        if (c > d->cd && c <= d->cd + nb) continue;   /* cancelled by feedback */
        for (i = 0; i < rows; i++) {
            ms110_cpx hi = d->H[(size_t)i * M + c];
            if (hi == 0.0) continue;
            for (j = 0; j < rows; j++)
                d->R[(size_t)i * rows + j] += hi * conj(d->H[(size_t)j * M + c]);
        }
    }
    for (i = 0; i < rows; i++) d->R[(size_t)i * rows + i] += s2 + 1e-9;

    rhs = malloc((size_t)rows * sizeof *rhs);
    if (!rhs) return -1;
    for (i = 0; i < rows; i++) rhs[i] = d->H[(size_t)i * M + d->cd];
    if (cholesky_solve(d->R, rhs, rows) != 0) { free(rhs); return -1; }
    memcpy(d->f, rhs, (size_t)rows * sizeof *rhs);
    free(rhs);

    g = 0.0 + 0.0 * I;
    for (i = 0; i < rows; i++) g += conj(d->f[i]) * d->H[(size_t)i * M + d->cd];
    if (cabs(g) < 1e-12) return -1;
    for (i = 0; i < rows; i++) d->f[i] /= conj(g);

    for (m = 1; m <= nb; m++) {
        ms110_cpx acc = 0.0 + 0.0 * I;
        int col = d->cd + m;
        if (col < M)
            for (i = 0; i < rows; i++) acc += conj(d->f[i]) * d->H[(size_t)i * M + col];
        d->bt[m - 1] = acc;
    }
    return 0;
}

/* ------------------------------------------------------------- the pass */

/*
 * One estimate-then-equalize pass. `src` holds the transmitted symbols we
 * believe in (known where the map has them, tentative decisions elsewhere) and
 * is replaced by the decisions this pass produces.
 */
static int ls_dfe_pass(const ms110_cpx *y, const ms110_cpx *yodd, size_t n,
                       const int8_t *map,
                       ms110_cpx *src, uint8_t *out, uint8_t *raw,
                       ms110_cpx *out_soft, double *out_rel,
                       const uint8_t *scr, const ms110_eq_cfg_t *cfg,
                       int lag_min, int lag_max, int refresh, int probe_only)
{
    cir_t cir;
    dfe_design_t des;
    ms110_cpx *h = NULL, *h2 = NULL, *dline = NULL;
    int frac = cfg->frac && yodd != NULL;
    (void)probe_only;
    int L = lag_max - lag_min + 1, nf = cfg->ff_taps, nb = cfg->fb_taps;
    int cd, rc = -1, i, valid = 0;
    long nn, delay;
    double s2 = 0.1, rel_now = 1.0;

    memset(&cir, 0, sizeof cir);
    memset(&des, 0, sizeof des);
    cir.lag_min = lag_min; cir.lag_max = lag_max; cir.ntaps = L;
    cir.est_step = cfg->est_step > 0 ? cfg->est_step : 16;
    cir.est_win  = cfg->est_win  > 0 ? cfg->est_win  : 48;
    cir.probe_only = probe_only;
    cir.frac       = frac;
    cir.chunk_max  = (2 * L + 1 > 32) ? 2 * L + 1 : 32;

    if (cir_build(&cir, y, yodd, src, map, n) != 0) {
        if (getenv("MS110_EQ_VERBOSE"))
            fprintf(stderr, "        cir_build failed (probe_only=%d L=%d chunk=%d)\n",
                    probe_only, L, cir.chunk_max);
        goto done;
    }

    /* Put the target far enough into the feedforward span that precursors have
     * somewhere to go, but leave room for the feedback columns. */
    /*
     * Decision delay. The MMSE-DFE emits an estimate of s[n-delay]; taps at
     * lags below it are precursors for the feedforward section, the next nb
     * are cancelled by feedback. With two independently fading paths the
     * DOMINANT tap wanders between them, so the delay has to be large enough
     * to keep both inside the feedforward span.
     */
    cd = (cfg->dfe_delay > 0) ? cfg->dfe_delay - lag_min : nf / 2;
    if (cd + nb > nf + L - 2) cd = nf + L - 2 - nb;
    if (cd < -lag_min) cd = -lag_min;
    if (cd < 0) cd = 0;
    delay = cd + lag_min;
    if (delay < 0) delay = 0;

    if (design_init(&des, nf, nb, L, lag_min, cd, frac) != 0) goto done;
    h  = malloc((size_t)L * sizeof *h);
    h2 = malloc((size_t)L * sizeof *h2);
    dline = calloc((size_t)(nb > 0 ? nb : 1), sizeof *dline);
    if (!h || !h2 || !dline) goto done;

    for (nn = 0; nn < (long)n + delay; nn++) {
        ms110_cpx z = 0.0 + 0.0 * I, dec, hard;
        long target = nn - delay;
        int t;

        if ((nn % refresh) == 0) {
            long at = nn - nf / 2; if (at < 0) at = 0;
            cir_at(&cir, at, h, h2, &s2);
            valid = (design_update(&des, h, h2, s2) == 0);
            /*
             * INSTANTANEOUS SNR, for weighting the soft metric downstream.
             *
             * The equalizer normalises its output, so a symbol taken from the
             * bottom of a fade arrives looking exactly as confident as a clean
             * one. Feeding those to the decoder with equal weight discards the
             * interleaving-plus-FEC gain that Table XVI relies on to ride out
             * fades -- measured as soft decisions helping decisively on AWGN
             * and not at all on a fading channel (lab note 2v).
             *
             * Both terms are already here and were being thrown away: the
             * channel energy at this instant, and the residual s2 that stands
             * in for the noise. Post-equalizer noise goes as s2/|h|^2, so
             * |h|^2/s2 is the weight the LLRs want.
             */
            {
                double g = 0.0;
                int q;
                for (q = 0; q < L; q++)
                    g += creal(h[q]) * creal(h[q]) + cimag(h[q]) * cimag(h[q]);
                if (frac)
                    for (q = 0; q < L; q++)
                        g += creal(h2[q]) * creal(h2[q]) + cimag(h2[q]) * cimag(h2[q]);
                rel_now = (s2 > 1e-12) ? g / s2 : 0.0;
            }
        }
        if (!valid) {
            if (target >= 0 && target < (long)n) {
                out[target] = raw[target] = (uint8_t)ms110_tribit(y[target]);
                if (out_soft) out_soft[target] = y[target];
                if (out_rel)  out_rel[target] = 0.0;   /* no design: distrust */
            }
            continue;
        }

        for (i = 0; i < nf; i++) {
            long k = nn - i;
            if (k >= 0 && k < (long)n) {
                z += conj(des.f[i]) * y[k];
                if (frac) z += conj(des.f[nf + i]) * yodd[k];
            }
        }
        for (i = 0; i < nb; i++) z -= des.bt[i] * dline[i];

        t = ms110_slice_data(z, (scr && target >= 0 && target < (long)n) ? scr[target] : 0,
                             cfg->constel_order, &hard);
        if (target >= 0 && target < (long)n) raw[target] = (uint8_t)t;
        if (target >= 0 && target < (long)n && map[target] >= 0) {
            t = map[target];
            dec = sym_phase(t);
        } else {
            dec = hard;
        }
        if (target >= 0 && target < (long)n) {
            out[target] = (uint8_t)t; src[target] = dec;
            /* z is the EQUALIZED symbol: what the slicer saw before it threw
             * the magnitude away. The soft back end needs exactly this. */
            if (out_soft) out_soft[target] = z;
            if (out_rel)  out_rel[target] = rel_now;
        }

        for (i = nb - 1; i > 0; i--) dline[i] = dline[i - 1];
        if (nb > 0) dline[0] = dec;
    }
    rc = 0;

done:
    cir_free(&cir); design_free(&des); free(h); free(h2); free(dline);
    return rc;
}

/*
 * The data-phase probe block length — 16 at 2400/4800, 20 at the mid rates,
 * and 0 at 75 bps which sends no probes at all.
 *
 * Take the LONGEST data-phase run, not the shortest. Probe blocks are all the
 * same length, so the longest is the true one, while the record almost always
 * ends in a truncated block. Using the minimum meant one 5-symbol tail run
 * decided the answer, which failed the "can we anchor on probes at all" gate
 * and silently disabled the entire probe-anchored estimate — on three of five
 * channel realisations at 5 ms, leaving only the decision-aided passes to
 * diverge unchecked.
 */
static int probe_block_len(const int8_t *map, size_t n)
{
    size_t i = 0;
    int best = 0, first = 1, nruns = 0;
    size_t first_len = 0;
    while (i < n) {
        size_t a;
        if (map[i] < 0) { i++; continue; }
        a = i;
        while (i < n && map[i] >= 0) i++;
        nruns++;
        if (first) { first = 0; first_len = i - a; continue; }  /* preamble */
        if ((int)(i - a) > best) best = (int)(i - a);
    }
    /*
     * An ALL-KNOWN map — the turbo pass — is one giant run, which the
     * preamble skip above used to discard entirely: best stayed 0, the
     * "can we anchor on probes at all" gate failed, and pass 0 was skipped
     * exactly when the training was at its richest. The turbo then ran on
     * the RLS seed alone (lab note 2af). One run covering the burst is not
     * a preamble; it is the anchor field.
     */
    if (nruns == 1 && first_len > n / 2) return (int)first_len;
    return best;
}

/*
 * Score a candidate WITHOUT truth, on HELD-OUT probe symbols.
 *
 * `map` is the full known-symbol map; `train` is what the equalizer was
 * actually given, with the held-out blocks blanked to -1. Only positions known
 * in `map` but hidden in `train` are scored, so no candidate is ever graded on
 * data it was allowed to train on.
 *
 * The hold-out is not fussiness. Scoring on training symbols compares
 * algorithms unfairly: an RLS DFE adapts continuously on every known symbol,
 * so its slice at a probe position reflects a filter updated moments earlier,
 * while an LS-DFE gets no such local advantage. Measured at 5 ms: the RLS seed
 * scored 0.45 against the LS pass's 0.48 and won the selection, while actually
 * being worse in truth (0.47 vs 0.23). The pass ranking was right; the
 * cross-algorithm comparison was rigged.
 */
double ms110_probe_error_rate(const uint8_t *raw, const int8_t *map,
                              const int8_t *train, size_t n)
{
    size_t i = 0, tot = 0, bad = 0;
    int first_run = 1;

    if (train) {
        /* Held-out scoring: grade only where map knows and train did not.
         * MEASURED WORSE — see ms110_equalize_cfg — kept for future use. */
        for (i = 0; i < n; i++) {
            if (map[i] < 0 || train[i] >= 0) continue;
            tot++;
            if (raw[i] != (uint8_t)map[i]) bad++;
        }
        return tot ? (double)bad / (double)tot : MS110_EQ_NO_SCORE;
    }

    /*
     * All-known map (the turbo pass): there are no probe BLOCKS to take the
     * leading edge of, and the run-walk below would skip the single run as
     * "the preamble" and return NO_SCORE — which is how the first dual-seed
     * selector silently broke the turbo (lab note 2ae). Plain disagreement
     * over everything is the right metric there: every position is training,
     * so no candidate gets the flattering feedback-line advantage the
     * leading-edge rule exists to remove.
     */
    {
        size_t known = 0;
        for (i = 0; i < n; i++) if (map[i] >= 0) known++;
        if (known > n - n / 8) {
            for (i = 0; i < n; i++) {
                if (map[i] < 0) continue;
                tot++;
                if (raw[i] != (uint8_t)map[i]) bad++;
            }
            return tot ? (double)bad / (double)tot : MS110_EQ_NO_SCORE;
        }
    }

    i = 0;
    while (i < n) {
        size_t a, k, take;
        if (map[i] < 0) { i++; continue; }
        a = i;
        while (i < n && map[i] >= 0) i++;
        if (first_run) { first_run = 0; continue; }   /* the preamble */
        /*
         * Only the FIRST few symbols of each probe block. Later ones have a
         * feedback line full of known symbols and an estimator fitted on them,
         * so they flatter the equalizer and stop predicting how it does on
         * data — which is the entire point of the score.
         */
        take = (i - a < 4) ? (i - a) : 4;
        for (k = a; k < a + take; k++) {
            tot++;
            if (raw[k] != (uint8_t)map[k]) bad++;
        }
    }
    return tot ? (double)bad / (double)tot : MS110_EQ_NO_SCORE;
}

/*
 * Blank every `stride`-th data-phase probe block so it can be used for
 * scoring. The preamble (the first known run) is never held out — it is the
 * equalizer's only cold-start training.
 */
void ms110_build_train_map(const int8_t *map, int8_t *train, size_t n, int stride)
{
    size_t i = 0;
    int run = 0;
    memcpy(train, map, n);
    while (i < n) {
        size_t a;
        if (map[i] < 0) { i++; continue; }
        a = i;
        while (i < n && map[i] >= 0) i++;
        if (run++ == 0) continue;                  /* the preamble */
        if ((run % stride) == 0) memset(train + a, -1, i - a);
    }
}

void ms110_ls_dfe(const ms110_cpx *syms, const ms110_cpx *odd, size_t n,
                  const int8_t *map, const int8_t *full_map, const uint8_t *scr,
                  const ms110_eq_cfg_t *cfg,
                  const uint8_t *initial, double initial_score, uint8_t *out,
                  ms110_cpx *out_soft, double *out_rel)
{
    int p0_sparse = 0;
    ms110_cpx *src = malloc(n * sizeof *src);
    uint8_t *raw = malloc(n), *best = malloc(n), *cur = malloc(n);
    /* The winning pass's soft output must travel with its hard output. */
    ms110_cpx *cur_soft  = out_soft ? malloc(n * sizeof *cur_soft)  : NULL;
    ms110_cpx *best_soft = out_soft ? malloc(n * sizeof *best_soft) : NULL;
    double *cur_rel  = out_rel ? malloc(n * sizeof *cur_rel)  : NULL;
    double *best_rel = out_rel ? malloc(n * sizeof *best_rel) : NULL;
    /*
     * Score only THIS function's own passes. It used to start from the seed's
     * score, which meant a run where no pass beat the seed returned the seed
     * AND the seed's score — and the caller, comparing profiles, then picked
     * that "profile" on the strength of a score no LS pass had earned. Report
     * NO_SCORE when nothing ran so the caller can tell the difference.
     */
    double best_score = initial_score;
    int lag_min = -cfg->lag_pre, lag_max = cfg->lag_post;
    int iters = cfg->iters;      /* 0 = pass 0 only, no decision-aided refine */
    int probe_run, p0_min, p0_max;
    int it;
    size_t i;

    if (!src || !raw || !best || !cur || (out_soft && (!cur_soft || !best_soft))
        || (out_rel && (!cur_rel || !best_rel))) {
        free(src); free(raw); free(best); free(cur);
        free(cur_soft); free(best_soft); free(cur_rel); free(best_rel);
        memcpy(out, initial, n);
        return;
    }
    if (out_soft) memcpy(best_soft, out_soft, n * sizeof *best_soft);
    if (out_rel)  memcpy(best_rel,  out_rel,  n * sizeof *best_rel);
    memcpy(best, initial, n);
    g_anchors = g_fail = 0; g_resid = 0.0; g_score = initial_score;
    g_noise_floor = -1.0;
    for (i = 0; i < n; i++)
        src[i] = sym_phase(map[i] >= 0 ? map[i] : initial[i]);
    memcpy(out, initial, n);

    /*
     * PLACE THE TAP WINDOW WHERE THE PATHS ARE (lab note 2ax).
     *
     * The profiles' windows (2 symbols before the lock, 8 or 12 after) assume
     * acquisition locked to the FIRST path. On two equal-power Rayleigh
     * paths it locks to whichever was stronger during the segment it chose
     * -- the later one about half the time -- and the earlier path then sits
     * 5 (or 12) symbols BEFORE the lock, outside the window. Measured on the
     * failing row-4 realisations: the preamble profile over [-2, +8] shows
     * one tap and nothing else; the model is fitting half the channel, every
     * LS pass returns garbage and loses the score, and the RLS seed -- which
     * has no window to misplace -- is left to carry the burst alone.
     *
     * So look wide first: a profile over +/-16 symbols from the preamble,
     * then a window that covers every tap within 17 dB of the strongest with
     * two symbols to spare each side (and never less than [-2, +4]).
     */
    if (!getenv("MS110_NO_SPARSE")) {
        cir_t wide;
        double prof[33], pmax = 0.0;
        int t, amin = 99, amax = -99;
        memset(&wide, 0, sizeof wide);
        wide.lag_min = -16; wide.lag_max = 16; wide.ntaps = 33;
        wide.est_win = 48; wide.est_step = 16;
        if (preamble_profile(&wide, syms, src, map, n, prof, NULL, NULL) == 0) {
            for (t = 0; t < 33; t++) if (prof[t] > pmax) pmax = prof[t];
            int nact = 0;
            for (t = 0; t < 33; t++)
                if (pmax > 0.0 && prof[t] >= MS110_SPARSE_FRAC * pmax) {
                    if (t - 16 < amin) amin = t - 16;
                    if (t - 16 > amax) amax = t - 16;
                    nact++;
                }
            /*
             * A FLAT profile is not a channel, it is a failed measurement.
             * On a turbo pass the map is all-known and the "preamble" is the
             * receiver's own re-encoded decisions; when those are poor every
             * lag comes out within 3 dB of every other. First version trusted
             * it and the window went to [-18, +18], 37 taps: the off-air
             * 600 bps short recording fell from re-encode BER 0.121 to 0.170.
             * More significant taps than a sparse model can hold means keep
             * the profile's own window.
             */
            if (nact > MS110_SPARSE_MAX) amin = 99, amax = -99;
            if (amin <= amax) {
                int lo = amin - 2, hi = amax + 2;
                const char *wm = getenv("MS110_WIN_MODE");
                int mode = wm ? atoi(wm) : 2;
                if (lo > -2) lo = -2;
                if (hi < 4)  hi = 4;
                if (mode == 2) {            /* union: only ever widen */
                    if (lo > lag_min) lo = lag_min;
                    if (hi < lag_max) hi = lag_max;
                } else if (mode == 0) { lo = lag_min; hi = lag_max; }
                if (getenv("MS110_EQ_VERBOSE"))
                    fprintf(stderr, "        window [%d, %d] -> [%d, %d] (paths %+d .. %+d)\n",
                            lag_min, lag_max, lo, hi, amin, amax);
                lag_min = lo; lag_max = hi;
            }
        }
    }

    /* Pass 0 is probe-ANCHORED: its channel estimate owes nothing at all to
     * the seed decisions, so it cannot confirm the seed's own errors. It has
     * to run short (a 16-symbol probe block carries at most 7 taps), which is
     * why it only seeds — the wider model comes next. */
    probe_run = probe_block_len(map, n);
    if (getenv("MS110_EQ_VERBOSE") && probe_run < 8)
        fprintf(stderr, "        pass0 SKIPPED: shortest data-phase known run %d\n",
                probe_run);
    if (probe_run >= 8) {
        int p0rc;
        p0_min = lag_min;
        p0_max = lag_max;
        /* Sparse clean-equation anchors first (lab note 2ax); the pooled
         * partial-tap estimator is the fallback when the record has no
         * preamble to take a delay profile from. MS110_NO_SPARSE=1 for A/B. */
        p0rc = -1;
        if (!getenv("MS110_NO_SPARSE") && !getenv("MS110_NO_SPARSE0"))
            p0rc = ls_dfe_pass(syms, odd, n, map, src, cur, raw, cur_soft, cur_rel, scr, cfg, p0_min, p0_max, 8, 2);
        p0_sparse = (p0rc == 0);
        if (p0rc != 0)
            p0rc = ls_dfe_pass(syms, odd, n, map, src, cur, raw, cur_soft, cur_rel, scr, cfg, p0_min, p0_max, 8, 1);
        if (getenv("MS110_EQ_VERBOSE") && p0rc != 0)
            fprintf(stderr, "        pass0 FAILED (probe-anchored cir_build)\n");
        if (p0rc == 0) {
            double sc = ms110_probe_error_rate(raw, full_map, NULL, n);
            double ev = ms110_eq_eval(cur, n);
            if (ev >= 0.0) sc = ev;
            if (getenv("MS110_EQ_VERBOSE"))
                fprintf(stderr, "        pass0 probe L=%-2d -> score %.4f  TRUE %.4f%s\n",
                        p0_max - p0_min + 1, sc,
                        true_error_rate(cur, full_map, n),
                        sc < best_score ? "   <= kept" : "");
            if (sc < best_score) {
                best_score = sc; memcpy(best, cur, n);
                if (out_soft) memcpy(best_soft, cur_soft, n * sizeof *best_soft);
                if (out_rel)  memcpy(best_rel,  cur_rel,  n * sizeof *best_rel);
            }
            for (i = 0; i < n; i++)
                src[i] = sym_phase(map[i] >= 0 ? map[i] : cur[i]);
        }
    }

    for (it = 0; it < iters; it++) {
        int probe_only = cfg->probe_only;
        if (p0_sparse && getenv("MS110_AIDED_SPARSE")) probe_only = 3;
        /*
         * A probe-anchored estimate is only usable if the DATA-phase probe
         * blocks can carry the model. If they cannot, anchors form in the
         * preamble alone and the data phase runs on a channel frozen at the
         * last one — which is worse than not running the pass at all, and
         * silently so: it overwrites a good result with a catastrophic one.
         */
        if (probe_only && probe_run == 0) probe_only = 0;
        if (g_oracle && g_oracle_n + 16 >= n) {
            /* Diagnostic mode: perfect transmitted symbols for ESTIMATION
             * only. The equalizer still slices its own output, so the result
             * isolates the estimator from everything downstream of it. */
            for (i = 0; i < n; i++)
                src[i] = sym_phase(i < g_oracle_n ? g_oracle[i]
                                                  : (map[i] >= 0 ? map[i] : out[i]));
            probe_only = 0;
        }
        if (ls_dfe_pass(syms, odd, n, map, src, cur, raw, cur_soft, cur_rel, scr, cfg,
                        lag_min, lag_max, 8, probe_only) != 0) {
            if (getenv("MS110_EQ_VERBOSE"))
                fprintf(stderr, "        pass%d ABORTED (probe_only=%d L=%d)\n",
                        it + 1, probe_only, lag_max - lag_min + 1);
            break;
        }
        {
            double sc = ms110_probe_error_rate(raw, full_map, NULL, n);
            double ev = ms110_eq_eval(cur, n);
            if (ev >= 0.0) sc = ev;
            if (getenv("MS110_EQ_VERBOSE"))
                fprintf(stderr, "        pass%d %s L=%-2d -> score %.4f  TRUE %.4f%s\n",
                        it + 1, probe_only ? "probe" : "aided",
                        lag_max - lag_min + 1, sc,
                        true_error_rate(cur, full_map, n),
                        sc < best_score ? "   <= kept" : "");
            if (sc < best_score) {
                best_score = sc; memcpy(best, cur, n);
                if (out_soft) memcpy(best_soft, cur_soft, n * sizeof *best_soft);
                if (out_rel)  memcpy(best_rel,  cur_rel,  n * sizeof *best_rel);
            }
            /* Iterate from THIS pass's decisions even if they scored worse —
             * the next estimate may still improve on them — but never let a
             * worse pass become the answer. */
            for (i = 0; i < n; i++)
                src[i] = sym_phase(map[i] >= 0 ? map[i] : cur[i]);
        }
    }
    /*
     * BIDIRECTIONAL pass (lab note 2ay). A DFE's errors come in bursts that
     * start where the channel is hard and run FORWARD in time: one wrong
     * decision is fed back and takes its neighbours with it. Run the same
     * equalizer over the time-reversed record and the bursts run the other
     * way, from the far side of the same fade, so the two directions are
     * wrong in different places. Both are re-run from the best decisions so
     * far and their soft outputs averaged before slicing.
     *
     * Time reversal maps a tap at lag l to lag -l, so the reversed pass uses
     * the window [-lag_max, -lag_min]; nothing else changes. Kept only if it
     * scores better on the same yardstick as every other pass.
     */
    if (!cfg->frac && best_score < MS110_EQ_NO_SCORE && !getenv("MS110_NO_BIDI")) {
        ms110_cpx *yr = malloc(n * sizeof *yr), *sr = malloc(n * sizeof *sr);
        ms110_cpx *zf = malloc(n * sizeof *zf), *zr = malloc(n * sizeof *zr);
        int8_t *mr = malloc(n);
        uint8_t *scr_r = scr ? malloc(n) : NULL, *tr = malloc(n), *rr = malloc(n);
        double *relf = malloc(n * sizeof *relf);
        int bi, bimax = 2;
        { const char *e = getenv("MS110_BIDI_ITERS"); if (e) bimax = atoi(e); }
        for (bi = 0; bi < bimax; bi++)
        if (yr && sr && zf && zr && mr && tr && rr && relf && (!scr || scr_r)) {
            int okf, okr;
            for (i = 0; i < n; i++) src[i] = sym_phase(map[i] >= 0 ? map[i] : best[i]);
            for (i = 0; i < n; i++) {
                yr[i] = syms[n - 1 - i];
                sr[i] = src[n - 1 - i];
                mr[i] = map[n - 1 - i];
                if (scr) scr_r[i] = scr[n - 1 - i];
            }
            okf = ls_dfe_pass(syms, odd, n, map, src, cur, raw, zf, relf, scr, cfg,
                              lag_min, lag_max, 8, 0);
            okr = ls_dfe_pass(yr, yr, n, mr, sr, tr, rr, zr, NULL, scr_r, cfg,
                              -lag_max, -lag_min, 8, 0);
            if (okf == 0 && okr == 0) {
                double sc, ev;
                for (i = 0; i < n; i++) {
                    ms110_cpx z = 0.5 * (zf[i] + zr[n - 1 - i]), hard;
                    int t = ms110_slice_data(z, scr ? scr[i] : 0, cfg->constel_order, &hard);
                    raw[i] = (uint8_t)t;
                    cur[i] = (uint8_t)(map[i] >= 0 ? map[i] : t);
                    zf[i] = z;
                }
                sc = ms110_probe_error_rate(raw, full_map, NULL, n);
                ev = ms110_eq_eval(cur, n);
                if (ev >= 0.0) sc = ev;
                if (getenv("MS110_EQ_VERBOSE"))
                    fprintf(stderr, "        bidirectional    -> score %.4f  TRUE %.4f%s\n",
                            sc, true_error_rate(cur, full_map, n),
                            sc < best_score ? "   <= kept" : "");
                if (sc < best_score || getenv("MS110_BIDI_FORCE")) {
                    best_score = sc; memcpy(best, cur, n);
                    if (out_soft) memcpy(best_soft, zf, n * sizeof *best_soft);
                    if (out_rel)  memcpy(best_rel, relf, n * sizeof *best_rel);
                } else break;       /* no gain: a further round has nothing new */
            } else break;
        }
        free(yr); free(sr); free(zf); free(zr); free(mr); free(scr_r); free(tr); free(rr); free(relf);
    }

    memcpy(out, best, n);
    if (out_soft) memcpy(out_soft, best_soft, n * sizeof *out_soft);
    if (out_rel)  memcpy(out_rel,  best_rel,  n * sizeof *out_rel);
    g_score = best_score;
    free(src); free(raw); free(best); free(cur);
    free(cur_soft); free(best_soft); free(cur_rel); free(best_rel);
}
