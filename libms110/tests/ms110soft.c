/*
 * ms110soft — hard vs soft decisions over AWGN, measured end to end.
 * Copyright (c) 2026 Pieter Ibelings. SPDX-License-Identifier: MIT
 *
 * This bench exists because the transmitter does. Before it, measuring a
 * coding gain meant asking the generator for files at each SNR; now the whole
 * sweep runs in-process, which is the point of having built the TX first.
 *
 * Method: transmit a known payload, add complex AWGN at a stated Es/N0, decode
 * both ways, count byte errors against the payload that was actually sent. No
 * truth is inferred -- the payload IS the truth.
 *
 * SNR here is Es/N0 per SYMBOL, stated plainly because it is easy to quote a
 * flattering number otherwise. It is NOT Table XVI's figure, which is signal
 * and noise power measured in 3 kHz; comparing these numbers to the standard's
 * directly would be wrong. What this measures is the DIFFERENCE between two
 * decoders on identical waveforms and identical noise, which is exactly the
 * quantity soft decisions are supposed to move.
 *
 * Both decoders see the SAME noise realisation at each point -- the generator
 * is re-seeded per trial -- so the comparison is paired and a difference is
 * not a lucky draw.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#include "dsp.h"

static const char *PAYLOAD_TEXT = "MS110 REFERENCE 0123456789 ";
#define PAYLOAD_BYTES 96

/* Reproducible Gaussian noise: xorshift + Box-Muller, no libc RNG. */
static uint32_t rng_state;
static void rng_seed(uint32_t s) { rng_state = s ? s : 1u; }
static double rng_u(void)
{
    rng_state ^= rng_state << 13; rng_state ^= rng_state >> 17;
    rng_state ^= rng_state << 5;
    return ((double)rng_state + 1.0) / 4294967297.0;
}
static void rng_gauss(double *a, double *b)
{
    double u1 = rng_u(), u2 = rng_u();
    double r = sqrt(-2.0 * log(u1));
    *a = r * cos(2.0 * M_PI * u2);
    *b = r * sin(2.0 * M_PI * u2);
}

struct result { uint8_t data[4096]; size_t len; int eom; };

static void on_frame(const ms110_frame_t *f, void *user)
{
    struct result *r = user;
    r->eom |= f->saw_eom;
    if (r->len == 0 && f->len) {
        size_t n = f->len < sizeof r->data ? f->len : sizeof r->data;
        memcpy(r->data, f->data, n);
        r->len = n;
    }
}

/* Returns byte errors against the transmitted payload (payload length = max). */
static size_t decode_once(const float *iq, size_t nsamp, double fs,
                          const uint8_t *payload, size_t nbytes, int soft)
{
    struct result res;
    ms110_rx_t *rx;
    size_t bad = 0, i;

    memset(&res, 0, sizeof res);
    ms110_set_soft_decisions(soft);
    rx = ms110_rx_create(fs);
    if (!rx) return nbytes;
    ms110_rx_set_frame_callback(rx, on_frame, &res);
    ms110_rx_set_sideband(rx, MS110_SIDEBAND_USB);
    ms110_rx_process_cf32(rx, iq, nsamp);
    ms110_rx_flush(rx);
    ms110_rx_destroy(rx);

    if (res.len == 0) return nbytes;          /* no decode at all */
    for (i = 0; i < nbytes; i++)
        if (i >= res.len || res.data[i] != payload[i]) bad++;
    return bad;
}

int main(int argc, char **argv)
{
    static const struct { const char *tag; ms110_rate_t r; ms110_interleave_t il; }
    MODES[] = {
        { "600S",  MS110_RATE_600,  MS110_INTERLEAVE_SHORT },
        { "1200S", MS110_RATE_1200, MS110_INTERLEAVE_SHORT },
        { "2400S", MS110_RATE_2400, MS110_INTERLEAVE_SHORT },
        { "300S",  MS110_RATE_300,  MS110_INTERLEAVE_SHORT },
        { "150S",  MS110_RATE_150,  MS110_INTERLEAVE_SHORT },
        { "75S",   MS110_RATE_75,   MS110_INTERLEAVE_SHORT }
    };
    static const double SNRS[] = { 14, 12, 10, 8, 6, 4, 2, 0 };
    int trials = (argc > 1) ? atoi(argv[1]) : 3;
    uint8_t payload[PAYLOAD_BYTES];
    size_t len = strlen(PAYLOAD_TEXT), i, m, si;
    int t;

    for (i = 0; i < PAYLOAD_BYTES; i++) payload[i] = (uint8_t)PAYLOAD_TEXT[i % len];

    printf("Hard vs soft decisions, AWGN, %d trial(s) per point.\n", trials);
    printf("Byte errors out of %d, paired noise. Es/N0 per symbol,"
           " NOT Table XVI's 3 kHz figure.\n\n", PAYLOAD_BYTES);
    printf("  mode    Es/N0    hard    soft\n");

    for (m = 0; m < sizeof MODES / sizeof MODES[0]; m++) {
        ms110_tx_cfg_t cfg;
        uint8_t *sym = NULL;
        float *iq = NULL, *noisy = NULL;
        size_t nsym, nsamp;
        double sigpow = 0.0;

        ms110_tx_cfg_init(&cfg);
        cfg.rate = MODES[m].r;
        cfg.interleave = MODES[m].il;
        cfg.ramp_ms = 0.0;              /* ramping would bias the noise scaling */
        nsym = ms110_tx_symbols(payload, PAYLOAD_BYTES, &cfg, &sym);
        if (!nsym) { printf("  %s: TX failed\n", MODES[m].tag); continue; }
        nsamp = ms110_tx_modulate(sym, nsym, &cfg, &iq, NULL);
        free(sym);
        if (!nsamp) { printf("  %s: modulate failed\n", MODES[m].tag); continue; }

        for (i = 0; i < nsamp; i++)
            sigpow += (double)iq[2*i] * iq[2*i] + (double)iq[2*i+1] * iq[2*i+1];
        sigpow /= (double)nsamp;

        noisy = malloc(2 * nsamp * sizeof *noisy);
        if (!noisy) { free(iq); continue; }

        for (si = 0; si < sizeof SNRS / sizeof SNRS[0]; si++) {
            size_t hard_bad = 0, soft_bad = 0;
            /*
             * Es/N0 -> per-sample noise. The matched filter integrates the
             * sps samples of a symbol COHERENTLY, so per-symbol SNR is sps
             * times the per-sample SNR: the per-sample noise power must be
             * sps*sigpow/snr, and sigma is per component, hence the 2.
             *
             * Getting this wrong is silent and flattering. The first version
             * dropped the sps factor and reported a clean decode at "3 dB"
             * for every mode -- it was really testing 16 dB.
             */
            double snr = pow(10.0, SNRS[si] / 10.0);
            double sps = cfg.sample_rate_hz / 2400.0;
            double sigma = sqrt(sps * sigpow / snr / 2.0);

            for (t = 0; t < trials; t++) {
                rng_seed((uint32_t)(1000 + 97 * si + 7919 * t + 31 * m));
                for (i = 0; i < nsamp; i++) {
                    double a, b;
                    rng_gauss(&a, &b);
                    noisy[2*i]     = (float)(iq[2*i]     + sigma * a);
                    noisy[2*i + 1] = (float)(iq[2*i + 1] + sigma * b);
                }
                hard_bad += decode_once(noisy, nsamp, cfg.sample_rate_hz,
                                        payload, PAYLOAD_BYTES, 0);
                soft_bad += decode_once(noisy, nsamp, cfg.sample_rate_hz,
                                        payload, PAYLOAD_BYTES, 1);
            }
            printf("  %-6s %5.0f dB  %6.1f  %6.1f%s\n", MODES[m].tag, SNRS[si],
                   (double)hard_bad / trials, (double)soft_bad / trials,
                   soft_bad < hard_bad ? "   soft better"
                                       : (soft_bad > hard_bad ? "   HARD better" : ""));
        }
        printf("\n");
        free(iq); free(noisy);
    }
    return 0;
}
