/*
 * ms110xvi — MIL-STD-188-110D Table XVI, the release gate.
 * Copyright (c) 2026 Pieter Ibelings. SPDX-License-Identifier: MIT
 *
 * Rung 5 of the ladder in ../../README.md, and the only rung a matched pair of
 * mistakes cannot fake: the thresholds are published, third-party, and were
 * set before this code existed.
 *
 * The table, read from the standard (5.3.2.5 and Table XVI, page 39):
 *
 *   rate  paths     multipath  fadingBW  SNR   coded BER
 *   4800  1 Fixed      -          -      17    1.0E-3
 *   4800  2 Fading    2 ms      0.5 Hz   27    1.0E-3
 *   2400  1 Fixed      -          -      10    1.0E-5
 *   2400  2 Fading    2 ms      1 Hz     18    1.0E-5
 *   2400  2 Fading    2 ms      5 Hz     30    1.0E-3
 *   2400  2 Fading    5 ms      1 Hz     30    1.0E-5
 *   1200  2 Fading    2 ms      1 Hz     11    1.0E-5
 *    600  2 Fading    2 ms      1 Hz      7    1.0E-5
 *    300  2 Fading    5 ms      5 Hz      7    1.0E-5
 *    150  2 Fading    5 ms      5 Hz      5    1.0E-5
 *     75  2 Fading    5 ms      5 Hz      2    1.0E-5
 *
 * Conditions that are easy to get wrong, all from 5.3.2.5:
 *
 *   - "employing the MAXIMUM INTERLEAVING PERIOD" -> every row is LONG
 *     interleave. Testing short would be measuring an easier problem.
 *   - "two independent but equal average power Rayleigh paths" -> both taps
 *     0 dB, independent fading, Gaussian Doppler at the stated 2-sigma BW.
 *   - "Both signal and noise powers are measured in a 3-kHz bandwidth."
 *     This is NOT Es/N0. See snr_sigma() below.
 *   - "Coded BER" -> after FEC, on the user bits.
 *
 * HOW A VERDICT IS REACHED, because a BER of 1e-5 cannot be MEASURED cheaply.
 * Observing ~100 errors at 1e-5 needs 1e7 bits, which at 75 bps is 37 hours of
 * simulated audio per point. Demonstrating the requirement is met needs far
 * less: with zero errors in N bits the one-sided 95% upper bound on the BER is
 * about 3/N, so N = 3e5 bits already bounds it below 1e-5.
 *
 * So each row reports bits, errors, the measured BER and that upper bound, and
 * one of:
 *
 *   PASS    upper bound at 95% is at or below the target -- the requirement is
 *           demonstrated, even if the true BER is not precisely known
 *   FAIL    the measured BER is above the target, with errors actually seen
 *   THIN    not enough bits yet to distinguish the two. NOT a pass.
 *
 * Reporting THIN rather than rounding it to a pass is the whole point of
 * having a gate.
 *
 * Usage:  ms110xvi [--bits N] [--row K] [--rate R] [--seed S] [--fs HZ]
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#include "dsp.h"
#include "chansim.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ------------------------------------------------------------ the table */

typedef struct {
    int          rate_bps;
    ms110_rate_t rate;
    int          fading;          /* 0 = 1 Fixed path, 1 = 2 Fading paths */
    double       multipath_ms;
    double       fading_bw_hz;
    double       snr_db;
    double       target_ber;
} xvi_row_t;

static const xvi_row_t ROWS[] = {
    { 4800, MS110_RATE_4800, 0, 0.0, 0.0, 17.0, 1.0e-3 },
    { 4800, MS110_RATE_4800, 1, 2.0, 0.5, 27.0, 1.0e-3 },
    { 2400, MS110_RATE_2400, 0, 0.0, 0.0, 10.0, 1.0e-5 },
    { 2400, MS110_RATE_2400, 1, 2.0, 1.0, 18.0, 1.0e-5 },
    { 2400, MS110_RATE_2400, 1, 2.0, 5.0, 30.0, 1.0e-3 },
    { 2400, MS110_RATE_2400, 1, 5.0, 1.0, 30.0, 1.0e-5 },
    { 1200, MS110_RATE_1200, 1, 2.0, 1.0, 11.0, 1.0e-5 },
    {  600, MS110_RATE_600,  1, 2.0, 1.0,  7.0, 1.0e-5 },
    {  300, MS110_RATE_300,  1, 5.0, 5.0,  7.0, 1.0e-5 },
    {  150, MS110_RATE_150,  1, 5.0, 5.0,  5.0, 1.0e-5 },
    {   75, MS110_RATE_75,   1, 5.0, 5.0,  2.0, 1.0e-5 }
};

/* ------------------------------------------------------------ machinery */

struct got { uint8_t *data; size_t len, cap; int eom; };

static void on_frame(const ms110_frame_t *f, void *user)
{
    struct got *g = user;
    if (g->len == 0 && f->len) {
        size_t n = f->len < g->cap ? f->len : g->cap;
        memcpy(g->data, f->data, n);
        g->len = n;
    }
    g->eom |= f->saw_eom;
}

/*
 * Noise amplitude for a Table XVI SNR.
 *
 * The signal occupies the 3 kHz channel, so its power in 3 kHz is its total
 * power. The noise is white across the whole simulated band, so only the
 * fraction 3000/fs of it lands in the measurement bandwidth:
 *
 *     SNR_3k = Psig / (Pnoise_total * 3000 / fs)
 *
 * Hence Pnoise_total = Psig * fs / (3000 * snr), split evenly between the two
 * quadrature components.
 *
 * This is NOT Es/N0, which is what tests/ms110soft.c reports. At 2400 baud in
 * 3 kHz the two differ by 10*log10(3000/2400) = 0.97 dB, so quoting one for
 * the other would flatter every result by about a decibel -- small enough to
 * look plausible and large enough to turn a fail into a pass.
 */
static double snr_sigma(double sigpow, double snr_db, double fs)
{
    double snr = pow(10.0, snr_db / 10.0);
    return sqrt(sigpow * fs / (3000.0 * snr) / 2.0);
}

static size_t bit_errors(const uint8_t *a, const uint8_t *b, size_t nbytes)
{
    size_t i, bad = 0;
    int k;
    for (i = 0; i < nbytes; i++) {
        int d = a[i] ^ b[i];
        for (k = 0; k < 8; k++) if ((d >> k) & 1) bad++;
    }
    return bad;
}

/*
 * TX/RX sample-clock offset (task 13). The bench transmitter and receiver
 * otherwise share one clock, which no pair of real radios does: soundcards
 * and SDRs disagree by tens of ppm, and over a 14-second long-interleave
 * burst 20 ppm is ~0.7 symbol of timing drift that nothing in the receiver
 * tracks. MS110_XVI_PPM applies the offset by linear-interpolation
 * resampling of the clean TX signal — the cheap model of a transmitter whose
 * crystal runs fast or slow.
 */
static size_t apply_ppm(const ms110_cpx *x, size_t n, double ppm, ms110_cpx *y)
{
    double step = 1.0 + ppm * 1e-6;
    double t = 0.0;
    size_t k = 0;
    while (1) {
        size_t i0 = (size_t)t;
        double f = t - (double)i0;
        if (i0 + 1 >= n) break;
        y[k++] = x[i0] * (1.0 - f) + x[i0 + 1] * f;
        t += step;
    }
    return k;
}

/* One burst through the channel. Returns bits compared, sets *errs. */
static size_t run_burst(const xvi_row_t *r, double fs, size_t payload_bytes,
                        uint64_t seed, size_t *errs, int *decoded)
{
    ms110_tx_cfg_t cfg;
    uint8_t *payload = NULL, *sym = NULL;
    float *iq = NULL, *noisy = NULL;
    ms110_cpx *clean = NULL, *faded = NULL;
    struct got got;
    ms110_rx_t *rx;
    size_t nsym, nsamp, i, nbits = 0;
    double sigpow = 0.0, sigma;
    sm64_t rng;
    tap_t taps[2];
    int ntaps;

    *errs = 0; *decoded = 0;
    memset(&got, 0, sizeof got);

    payload = malloc(payload_bytes);
    got.data = malloc(payload_bytes + 64);
    got.cap = payload_bytes + 64;
    if (!payload || !got.data) goto done;

    rng.s = seed ? seed : 1;
    for (i = 0; i < payload_bytes; i++)
        payload[i] = (uint8_t)(sm64_next(&rng) & 0xFF);

    ms110_tx_cfg_init(&cfg);
    if (getenv("MS110_TX_NARROW")) ms110_tx_cfg_narrow(&cfg);   /* A/B the narrow TX filter */
    cfg.rate = r->rate;
    /*
     * 5.3.2.5: "employing the maximum interleaving period" -> LONG, except at
     * 4800 bps where there is no interleaving to maximise. 4800 is uncoded
     * (Table V) and Table XI assigns it only the SHORT code, marking long
     * "reserved"; the receiver bypasses the interleaver there regardless.
     * Forcing LONG at 4800 is not a legal configuration -- it keeps the same
     * D1/D2 but silently moves the block length to 11520, which relocates
     * every D1/D2 probe. The corpus file is named 4800_No_Interleave for the
     * same reason.
     */
    cfg.interleave = (r->rate == MS110_RATE_4800)
                   ? MS110_INTERLEAVE_ZERO : MS110_INTERLEAVE_LONG;
    /* Diagnostic only -- 5.3.2.5 mandates the maximum interleaving period, so
     * a SHORT result is not a Table XVI result. See lab note 2x. */
    if (getenv("MS110_XVI_SHORT") && r->rate != MS110_RATE_4800)
        cfg.interleave = MS110_INTERLEAVE_SHORT;
    cfg.sample_rate_hz = fs;
    cfg.ramp_ms = 0.0;               /* ramping would bias the power measure */
    cfg.amplitude = 0.5;

    nsym = ms110_tx_symbols(payload, payload_bytes, &cfg, &sym);
    if (!nsym) goto done;
    nsamp = ms110_tx_modulate(sym, nsym, &cfg, &iq, NULL);
    if (!nsamp) goto done;
    /*
     * MS110_XVI_ORACLE: hand the estimator the TRANSMITTED symbols, so it
     * estimates the channel from perfect decisions while the equalizer still
     * slices its own output. If the row still fails with a perfect estimate,
     * the estimator is not what is limiting it -- which is the difference
     * between tuning regularisation and rethinking the structure.
     */
    if (getenv("MS110_XVI_ORACLE")) ms110_ls_set_oracle(sym, nsym);
    else                            ms110_ls_set_oracle(NULL, 0);

    clean = malloc(nsamp * sizeof *clean);
    faded = malloc(nsamp * sizeof *faded);
    noisy = malloc(2 * nsamp * sizeof *noisy);
    if (!clean || !faded || !noisy) goto done;
    for (i = 0; i < nsamp; i++) clean[i] = iq[2*i] + iq[2*i+1] * I;

    {
        const char *e = getenv("MS110_XVI_PPM");
        if (e) {
            ms110_cpx *skew = malloc(nsamp * sizeof *skew);
            if (skew) {
                nsamp = apply_ppm(clean, nsamp, atof(e), skew);
                memcpy(clean, skew, nsamp * sizeof *clean);
                free(skew);
            }
        }
    }

    /* Two independent equal-power Rayleigh paths, or one fixed path. */
    if (r->fading) {
        taps[0].delay_sec = 0.0;
        taps[0].power_db  = 0.0;
        taps[0].doppler_hz = r->fading_bw_hz;
        taps[1].delay_sec = r->multipath_ms / 1000.0;
        taps[1].power_db  = 0.0;
        taps[1].doppler_hz = r->fading_bw_hz;
        ntaps = 2;
    } else {
        taps[0].delay_sec = 0.0;
        taps[0].power_db  = 0.0;
        taps[0].doppler_hz = 0.0;
        ntaps = 1;
    }
    if (apply_channel(clean, nsamp, fs, taps, ntaps, seed * 7919u + 13u, faded) != 0)
        goto done;

    /* Measure the signal power AFTER the channel: the SNR is specified at the
     * receiver, and a two-path fading channel does not preserve power in any
     * one realisation. */
    for (i = 0; i < nsamp; i++)
        sigpow += creal(faded[i]) * creal(faded[i]) + cimag(faded[i]) * cimag(faded[i]);
    sigpow /= (double)nsamp;
    sigma = snr_sigma(sigpow, r->snr_db, fs);

    for (i = 0; i < nsamp; i++) {
        noisy[2*i]     = (float)(creal(faded[i]) + sigma * sm64_gauss(&rng));
        noisy[2*i + 1] = (float)(cimag(faded[i]) + sigma * sm64_gauss(&rng));
    }

    rx = ms110_rx_create(fs);
    if (!rx) goto done;
    ms110_rx_set_frame_callback(rx, on_frame, &got);
    ms110_rx_set_sideband(rx, MS110_SIDEBAND_USB);
    ms110_rx_process_cf32(rx, noisy, nsamp);
    ms110_rx_flush(rx);
    ms110_rx_destroy(rx);

    /*
     * A burst that never syncs contributes NOTHING -- not zero errors, and
     * not a full count of them. Acquisition failure is a real and separate
     * result, reported as its own column, and silently folding it into the
     * BER would either flatter the number or swamp it.
     */
    if (got.len == 0) goto done;
    *decoded = 1;
    if (getenv("MS110_XVI_DEBUG"))
        fprintf(stderr, "      burst: sent %zu got %zu eom=%d | sent %02x %02x %02x %02x | got %02x %02x %02x %02x\n",
                payload_bytes, got.len, got.eom,
                payload[0], payload[1], payload[2], payload[3],
                got.data[0], got.data[1], got.data[2], got.data[3]);
    {
        size_t cmp = got.len < payload_bytes ? got.len : payload_bytes;
        *errs = bit_errors(payload, got.data, cmp);
        /* Bits the decoder dropped are still errors: it lost them. */
        if (got.len < payload_bytes) *errs += (payload_bytes - got.len) * 8;
        nbits = payload_bytes * 8;
    }

done:
    ms110_ls_set_oracle(NULL, 0);
    free(payload); free(got.data); free(sym); free(iq);
    free(clean); free(faded); free(noisy);
    return nbits;
}

int main(int argc, char **argv)
{
    size_t want_bits = 300000;         /* 3/N <= 1e-5 -> demonstrates 1e-5 */
    int only_row = -1, only_rate = 0, a;
    double fs = 9600.0;                /* 4 samples/symbol: 5x cheaper than 48k */
    uint64_t seed = 12345;
    double snr_override = -999.0;   /* diagnostic: sweep a row off its table SNR */
    size_t nrows = sizeof ROWS / sizeof ROWS[0], ri;

    for (a = 1; a < argc; a++) {
        if      (!strcmp(argv[a], "--bits") && a + 1 < argc) want_bits = (size_t)atof(argv[++a]);
        else if (!strcmp(argv[a], "--row")  && a + 1 < argc) only_row = atoi(argv[++a]);
        else if (!strcmp(argv[a], "--rate") && a + 1 < argc) only_rate = atoi(argv[++a]);
        else if (!strcmp(argv[a], "--seed") && a + 1 < argc) seed = (uint64_t)atoll(argv[++a]);
        else if (!strcmp(argv[a], "--fs")   && a + 1 < argc) fs = atof(argv[++a]);
        else if (!strcmp(argv[a], "--snr")  && a + 1 < argc) snr_override = atof(argv[++a]);
    }

    printf("MIL-STD-188-110D Table XVI — serial (single-tone) minimum performance\n");
    printf("Long interleave (5.3.2.5 maximum interleaving period), SNR in 3 kHz,\n");
    printf("two equal-power Rayleigh paths, Gaussian Doppler at the 2-sigma BW.\n");
    printf("Target %.0e bits per row; PASS needs the 95%% upper bound at or below target.\n\n",
           (double)want_bits);
    printf("  rate  channel            SNR   target     bits    errs   meas BER   95%% bound  verdict\n");

    for (ri = 0; ri < nrows; ri++) {
        xvi_row_t rowbuf = ROWS[ri];
        const xvi_row_t *r = &rowbuf;
        if (snr_override > -900.0) rowbuf.snr_db = snr_override;
        size_t bits = 0, errs = 0, nb, e, bursts = 0, nosync = 0;
        size_t payload;
        double ber, bound;
        const char *verdict;
        char chan[40];

        if (only_row >= 0 && (int)ri != only_row) continue;
        if (only_rate && r->rate_bps != only_rate) continue;

        /* One interleaver block is 11520 symbols at long interleave; size the
         * payload so a burst carries a few blocks and the preamble overhead
         * stays small. */
        payload = (size_t)(r->rate_bps * 8);          /* ~8 s of user data */
        if (payload < 256) payload = 256;
        if (payload > 65536) payload = 65536;
        payload /= 8;

        while (bits < want_bits) {
            int dec = 0;
            nb = run_burst(r, fs, payload, seed + bursts * 104729u, &e, &dec);
            if (getenv("MS110_XVI_BURSTS") && dec && e)
                fprintf(stderr, "      burst %zu (seed %llu): %zu bit errors\n",
                        bursts, (unsigned long long)(seed + bursts * 104729u), e);
            bursts++;
            if (!dec) { nosync++; if (nosync > 40 && bits == 0) break; continue; }
            bits += nb;
            errs += e;
            /* Stop early once the verdict cannot change: enough errors to be
             * a clear fail. MS110_XVI_NOSTOP runs the full bit budget anyway:
             * a census of HOW MANY bursts fail needs the ones after the first. */
            if (!getenv("MS110_XVI_NOSTOP") &&
                errs > 200 && (double)errs / (double)bits > r->target_ber * 3.0) break;
        }

        if (r->fading)
            snprintf(chan, sizeof chan, "2 fade %.0fms/%.1fHz", r->multipath_ms, r->fading_bw_hz);
        else
            snprintf(chan, sizeof chan, "1 fixed");

        if (bits == 0) {
            printf("  %4d  %-18s %4.0f  %.0e        0       -          -           -   NO SYNC (%zu tries)\n",
                   r->rate_bps, chan, r->snr_db, r->target_ber, bursts);
            continue;
        }
        ber   = (double)errs / (double)bits;
        bound = (errs == 0) ? 3.0 / (double)bits : ber * (1.0 + 1.96 / sqrt((double)errs));
        if (bound <= r->target_ber)                   verdict = "PASS";
        else if (errs > 0 && ber > r->target_ber)     verdict = "FAIL";
        else                                          verdict = "THIN";

        printf("  %4d  %-18s %4.0f  %.0e  %7zu  %6zu   %8.2e   %8.2e   %s",
               r->rate_bps, chan, r->snr_db, r->target_ber, bits, errs, ber, bound,
               verdict);
        if (nosync) printf("  (%zu of %zu bursts never synced)", nosync, bursts);
        printf("\n");
        fflush(stdout);
    }
    return 0;
}
