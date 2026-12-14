/*
 * ms110dfe — white-box unit test of the LS estimate -> interpolate -> design
 * -> DFE pipeline against a KNOWN rotating two-tap channel.
 * Copyright (c) 2026 Pieter Ibelings. SPDX-License-Identifier: MIT
 *
 * Built for lab note 2ai. The receiver-level evidence says the 5 Hz fault is
 * downstream of the estimation equations: feeding them PERFECT symbols makes
 * the aided passes worse (TRUE 0.71 vs the probe-only 0.63). This test
 * removes the receiver entirely — the channel is synthesised here with taps
 * that rotate DETERMINISTICALLY, so at every stage the exact truth is known:
 *
 *   stage 1  cir_build anchors      vs the true h at each anchor centre
 *   stage 2  cir_at interpolation   vs the true h between anchors
 *   stage 3  the full ls_dfe_pass   vs the true transmitted tribits
 *
 * Whichever stage first diverges from truth is the fault. No decision
 * feedback can hide it: the symbols fed to estimation are the true ones.
 *
 * The channel: g1(t) = e^{+j 2 pi f t} at delay 0, g2(t) = 0.7 e^{-j 2 pi f t
 * + 1} at delay 5 symbols (~2 ms at 2400 baud). Counter-rotating taps are the
 * cleanest possible probe of phase handling — constant amplitudes, pure
 * rotation, f swept 0 / 1 / 2.5 / 5 Hz. (2-sigma Doppler BW ~2f, so f = 2.5
 * corresponds to the Table XVI "5 Hz" rows.)
 *
 * White-box on purpose: the stages are static, so this includes chanest.c
 * directly and links its dependencies rather than the library.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#include "../src/chanest.c"     /* white-box: statics become visible */
#include "chansim.h"            /* real Rayleigh gains for the second sweep */

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define N      9600            /* 4 s at 2400 baud */
#define DELAY  5               /* second tap, symbols */

static uint32_t rs;
static double frand(void) { rs ^= rs<<13; rs ^= rs>>17; rs ^= rs<<5;
                            return ((double)rs + 1.0) / 4294967297.0; }

int main(void)
{
    static uint8_t tri[N];
    static ms110_cpx s[N], y[N], g1[N], g2[N];
    static int8_t map[N];
    double fsweep[4] = { 0.0, 1.0, 2.5, 5.0 };
    int fi;

    for (fi = 0; fi < 4; fi++) {
        double f = fsweep[fi];
        size_t i;
        ms110_eq_cfg_t cfg;
        cir_t cir;
        double anchor_err = 0.0, interp_err = 0.0, hnorm = 0.0;
        int na = 0, ni = 0;

        rs = 12345;
        /* symbols: random 8PSK; map: 480-symbol known preamble then 32U+16K */
        for (i = 0; i < N; i++) {
            tri[i] = (uint8_t)(frand() * 8.0);
            s[i] = sym_phase(tri[i]);
            if (i < 480)                map[i] = (int8_t)tri[i];
            else if ((i - 480) % 48 >= 32) map[i] = (int8_t)tri[i];
            else                        map[i] = -1;
        }
        /* the known channel, plus light noise (~30 dB) */
        for (i = 0; i < N; i++) {
            double ph = 2.0 * M_PI * f * (double)i / 2400.0;
            g1[i] = cos(ph) + sin(ph) * I;
            g2[i] = 0.7 * (cos(1.0 - ph) + sin(1.0 - ph) * I);
            y[i] = g1[i] * s[i]
                 + ((i >= DELAY) ? g2[i] * s[i - DELAY] : 0.0)
                 + 0.03 * ((frand() - 0.5) + (frand() - 0.5) * I);
        }

        ms110_eq_default(&cfg);
        memset(&cir, 0, sizeof cir);
        cir.lag_min = -2; cir.lag_max = 8;
        cir.ntaps = 11;
        cir.est_step = cfg.est_step;
        cir.est_win  = cfg.est_win;
        cir.probe_only = 1;
        cir.chunk_max = 0;
        cir.frac = 0;

        if (cir_build(&cir, y, y, s, map, N) != 0) {
            printf("f=%.1f: cir_build FAILED\n", f);
            continue;
        }

        /* stage 1: anchors vs truth at their centres */
        {
            int a;
            for (a = 0; a < cir.nest; a++) {
                long c0 = cir.centre[a];
                ms110_cpx *h = cir.h + (size_t)a * cir.ntaps;
                double e = 0.0, hn = 0.0;
                int t;
                if (c0 >= N) continue;
                for (t = 0; t < cir.ntaps; t++) {
                    int lag = cir.lag_min + t;
                    ms110_cpx truth = (lag == 0) ? g1[c0]
                                     : (lag == DELAY) ? g2[c0] : 0.0;
                    e  += cabs(h[t] - truth) * cabs(h[t] - truth);
                    hn += cabs(truth) * cabs(truth);
                }
                anchor_err += e; hnorm += hn; na++;
            }
        }
        /* stage 2: interpolation at points BETWEEN anchors */
        {
            long p;
            double e = 0.0, hn = 0.0;
            ms110_cpx h[32];
            double nz;
            cir.cursor = 0;
            for (p = 500; p < N - 10; p += 7) {
                int t;
                cir_at(&cir, p, h, NULL, &nz);
                for (t = 0; t < cir.ntaps; t++) {
                    int lag = cir.lag_min + t;
                    ms110_cpx truth = (lag == 0) ? g1[p]
                                     : (lag == DELAY) ? g2[p] : 0.0;
                    e  += cabs(h[t] - truth) * cabs(h[t] - truth);
                    hn += cabs(truth) * cabs(truth);
                }
                ni++;
            }
            interp_err = e / (hn > 0 ? hn : 1.0);
        }

        /* stage 3: the full pass, oracle symbols into estimation */
        {
            static uint8_t out[N], raw[N];
            static ms110_cpx src2[N];
            size_t bad = 0, tot = 0;
            for (i = 0; i < N; i++) src2[i] = s[i];   /* oracle decisions */
            if (ls_dfe_pass(y, y, N, map, src2, out, raw, NULL, NULL,
                            NULL, &cfg, -2, 8, 8, 0) == 0) {
                for (i = 480; i < N; i++) {
                    if (map[i] >= 0) continue;
                    tot++;
                    if (out[i] != tri[i]) bad++;
                }
            }
            printf("f=%4.1f Hz:  anchors %3d, err/pwr %.4f   interp err/pwr %.4f   "
                   "DFE data SER %.4f (%zu/%zu)\n",
                   f, na, hnorm > 0 ? anchor_err / hnorm : -1.0, interp_err,
                   tot ? (double)bad / (double)tot : -1.0, bad, tot);
        }
        cir_free(&cir);
    }

    /*
     * Second sweep: REAL Rayleigh fading (chansim's own gains) instead of the
     * deterministic rotation, still with perfect timing and zero carrier
     * error. Separates "the pipeline cannot handle amplitude fades" from
     * "the pipeline is fine and the FRONT END feeds it a biased signal".
     */
    printf("\n-- Rayleigh taps (2-sigma BW), perfect timing/carrier --\n");
    for (fi = 1; fi < 4; fi++) {
        double bw = fsweep[fi] * 2.0;    /* f was sigma-ish; BW = 2 sigma */
        size_t i;
        ms110_eq_cfg_t cfg;
        ms110_cpx *r1 = fading_sequence(N, 2400.0, bw, 111);
        ms110_cpx *r2 = fading_sequence(N, 2400.0, bw, 222);
        static uint8_t out[N], raw[N];
        static ms110_cpx src2[N];
        size_t bad = 0, tot = 0;

        if (!r1 || !r2) break;
        rs = 12345;
        for (i = 0; i < N; i++) {
            tri[i] = (uint8_t)(frand() * 8.0);
            s[i] = sym_phase(tri[i]);
            if (i < 480)                map[i] = (int8_t)tri[i];
            else if ((i - 480) % 48 >= 32) map[i] = (int8_t)tri[i];
            else                        map[i] = -1;
        }
        for (i = 0; i < N; i++) {
            y[i] = r1[i] * s[i]
                 + ((i >= DELAY) ? 0.7 * r2[i] * s[i - DELAY] : 0.0)
                 + 0.03 * ((frand() - 0.5) + (frand() - 0.5) * I);
            src2[i] = s[i];
        }
        ms110_eq_default(&cfg);
        if (ls_dfe_pass(y, y, N, map, src2, out, raw, NULL, NULL,
                        NULL, &cfg, -2, 8, 8, 0) == 0) {
            for (i = 480; i < N; i++) {
                if (map[i] >= 0) continue;
                tot++;
                if (out[i] != tri[i]) bad++;
            }
        }
        {   /* aided with POISONED training: the turbo's real situation.
             * Corrupt a fraction of the oracle decisions and re-measure —
             * answers whether the ~0.1 fixed point is fundamental (poison
             * caps aided estimation) or a receiver bug (it should converge). */
            double poison[3] = { 0.02, 0.05, 0.10 };
            int pi;
            for (pi = 0; pi < 3; pi++) {
                size_t badp = 0, totp = 0;
                static ms110_cpx src3[N];
                for (i = 0; i < N; i++) {
                    src3[i] = src2[i];
                    if (i >= 480 && map[i] < 0 && frand() < poison[pi])
                        src3[i] = sym_phase((uint8_t)(frand() * 8.0));
                }
                if (ls_dfe_pass(y, y, N, map, src3, out, raw, NULL, NULL,
                                NULL, &cfg, -2, 8, 8, 0) == 0) {
                    for (i = 480; i < N; i++) {
                        if (map[i] >= 0) continue;
                        totp++;
                        if (out[i] != tri[i]) badp++;
                    }
                }
                printf("    aided, %2.0f%% poisoned training: SER %.4f\n",
                       poison[pi] * 100.0,
                       totp ? (double)badp / (double)totp : -1.0);
            }
        }
        {   /* pass0-exact: probe-anchored estimation, no decisions at all */
            size_t bad0 = 0, tot0 = 0;
            if (ls_dfe_pass(y, y, N, map, src2, out, raw, NULL, NULL,
                            NULL, &cfg, -2, 8, 8, 1) == 0) {
                for (i = 480; i < N; i++) {
                    if (map[i] >= 0) continue;
                    tot0++;
                    if (out[i] != tri[i]) bad0++;
                }
            }
            printf("2-sigma %4.1f Hz:  aided SER %.4f (%zu/%zu)   probe-only SER %.4f (%zu/%zu)\n",
                   bw, tot ? (double)bad / (double)tot : -1.0, bad, tot,
                   tot0 ? (double)bad0 / (double)tot0 : -1.0, bad0, tot0);
            {   /* sparse probe-anchored estimation (lab note 2ax) */
                size_t bad2 = 0, tot2 = 0;
                if (ls_dfe_pass(y, y, N, map, src2, out, raw, NULL, NULL,
                                NULL, &cfg, -2, 8, 8, 2) == 0) {
                    for (i = 480; i < N; i++) {
                        if (map[i] >= 0) continue;
                        tot2++;
                        if (out[i] != tri[i]) bad2++;
                    }
                }
                printf("                  SPARSE probe-only SER %.4f (%zu/%zu)\n",
                       tot2 ? (double)bad2 / (double)tot2 : -1.0, bad2, tot2);
            }
        }
        free(r1); free(r2);
    }

    /* Gap hunt (lab note 2al): add receiver realities one at a time,
     * aided estimation, 10% poison, 2-sigma 5 Hz. */
    printf("\n-- gap hunt: aided, 10%% poison, 2-sigma 5 Hz --\n");
    {
        int variant;
        for (variant = 0; variant < 6; variant++) {
            ms110_cpx *r1 = fading_sequence(N, 2400.0, 5.0, 111);
            ms110_cpx *r2 = fading_sequence(N, 2400.0, 5.0, 222);
            static uint8_t out2[N], raw2[N];
            static ms110_cpx src3[N];
            ms110_eq_cfg_t cfg;
            size_t i, bad = 0, tot = 0;
            double frtap[16], fe = 0.0;
            int k2;
            for (k2 = 0; k2 < 16; k2++) {          /* RRC at lag k, delay 4.8 */
                double t = (double)k2 - 8.0 + 0.2, a = 0.35, num, den, v;
                num = sin(M_PI*t*(1-a)) + 4*a*t*cos(M_PI*t*(1+a));
                den = M_PI*t*(1 - (4*a*t)*(4*a*t));
                v = (fabs(t) < 1e-9) ? (1-a+4*a/M_PI)
                  : (fabs(fabs(4*a*t)-1) < 1e-9) ? 0.0 : num/den;
                frtap[k2] = v; fe += v*v;
            }
            fe = sqrt(fe);
            for (k2 = 0; k2 < 16; k2++) frtap[k2] /= fe;
            if (!r1 || !r2) break;
            rs = 777;
            for (i = 0; i < N; i++) {
                tri[i] = (uint8_t)(frand() * 8.0);
                s[i] = sym_phase(tri[i]);
                if (i < 480)                map[i] = (int8_t)tri[i];
                else if ((i - 480) % 48 >= 32) map[i] = (int8_t)tri[i];
                else                        map[i] = -1;
            }
            if (variant >= 2)   /* real probes: deterministic, not random */
                for (i = 480; i < N; i++)
                    if (map[i] >= 0) {
                        tri[i] = (uint8_t)((i * 5 + 3) & 7);
                        s[i] = sym_phase(tri[i]);
                        map[i] = (int8_t)tri[i];
                    }
            for (i = 0; i < N; i++) {
                ms110_cpx tap2 = 0.0;
                if (variant >= 1) {
                    for (k2 = 0; k2 < 16; k2++) {
                        long q = (long)i - 5 - (k2 - 8);
                        if (q >= 0 && q < (long)N) tap2 += frtap[k2] * s[q];
                    }
                    tap2 *= (variant >= 4 ? 1.0 : 0.7) * r2[i];
                } else {
                    tap2 = (i >= DELAY) ? 0.7 * r2[i] * s[i - DELAY] : 0.0;
                }
                y[i] = r1[i] * s[i] + tap2
                     + 0.03 * ((frand() - 0.5) + (frand() - 0.5) * I);
                if (variant >= 3) {
                    double ph = 2.0 * M_PI * 0.9 * (double)i / 2400.0;
                    y[i] *= cos(ph) + sin(ph) * I;
                }
                src3[i] = s[i];
                if (i >= 480 && map[i] < 0 &&
                    frand() < (variant >= 5 ? 0.27 : 0.10))
                    src3[i] = sym_phase((uint8_t)(frand() * 8.0));
            }
            ms110_eq_default(&cfg);
            if (ls_dfe_pass(y, y, N, map, src3, out2, raw2, NULL, NULL,
                            NULL, &cfg, -2, 8, 8, 0) == 0) {
                for (i = 480; i < N; i++) {
                    if (map[i] >= 0) continue;
                    tot++;
                    if (out2[i] != tri[i]) bad++;
                }
            }
            printf("  +%s: SER %.4f\n",
                   variant == 0 ? "nothing (baseline)" :
                   variant == 1 ? "fractional RRC tap" :
                   variant == 2 ? "  + real probes  " :
                   variant == 3 ? "  + 0.9 Hz carrier" :
                   variant == 4 ? "  + EQUAL power  " : "  + 27% poison   ",
                   tot ? (double)bad / (double)tot : -1.0);
            free(r1); free(r2);
        }
    }
    return 0;
}
