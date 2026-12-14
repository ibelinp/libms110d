/*
 * libms110 — receiver: buffering, acquisition search, reporting.
 * Copyright (c) 2026 Pieter Ibelings. SPDX-License-Identifier: MIT
 *
 * Ported from the author's verified Swift reference implementation (not
 * part of this repository). Order of work is in the lab notes; item 1 (least-squares
 * channel estimation + MMSE-DFE, in equalize.c) is still the blocker.
 *
 * KNOWN LIMITATIONS, both on the ranked plan rather than hidden here:
 *   - the whole stream is buffered and analysed at flush() rather than
 *     incrementally; and
 *   - one burst is reported per stream. Both need the faster acquisition of
 *     lab-note item 3 before they are worth doing properly.
 */

#include <math.h>
#include <stdlib.h>
#include <string.h>
#include "dsp.h"

#define MAX_CANDIDATES 24
#define FREQ_STEP_HZ   25.0     /* the reference's --file grid */
#define MAX_PATTERN_ERRORS 2    /* of the 10 fixed preamble channel symbols */

struct ms110_rx {
    double            fs;
    int               sps;              /* samples per symbol; fs must divide 2400 */
    ms110_sync_cb     sync_cb;   void *sync_user;
    ms110_frame_cb    frame_cb;  void *frame_user;
    double            freq_half_range;
    ms110_sideband_t  sideband;
    double            min_sync_quality;
    double            t_seconds;        /* stream position, for reports */

    ms110_cpx        *buf;
    size_t            n, cap;
    int               analysed;
    int               complex_input;    /* set by process_cf32; see flush */
};

ms110_rx_t *ms110_rx_create(double sample_rate_hz)
{
    ms110_rx_t *rx;
    double sps = sample_rate_hz / MS110_SYMBOL_RATE;
    if (sample_rate_hz <= 0.0 || sps != (double)(int)sps) return NULL;
    rx = calloc(1, sizeof *rx);
    if (!rx) return NULL;
    rx->fs               = sample_rate_hz;
    rx->sps              = (int)sps;
    rx->freq_half_range  = 250.0;
    rx->sideband         = MS110_SIDEBAND_AUTO;
    rx->min_sync_quality = 0.0;
    return rx;
}

void ms110_rx_destroy(ms110_rx_t *rx)
{
    if (!rx) return;
    free(rx->buf);
    free(rx);
}

void ms110_rx_set_sync_callback(ms110_rx_t *rx, ms110_sync_cb cb, void *user)
{ if (rx) { rx->sync_cb = cb; rx->sync_user = user; } }

void ms110_rx_set_frame_callback(ms110_rx_t *rx, ms110_frame_cb cb, void *user)
{ if (rx) { rx->frame_cb = cb; rx->frame_user = user; } }

void ms110_rx_set_freq_search(ms110_rx_t *rx, double half_range_hz)
{ if (rx && half_range_hz > 0) rx->freq_half_range = half_range_hz; }

void ms110_rx_set_sideband(ms110_rx_t *rx, ms110_sideband_t sb)
{ if (rx) rx->sideband = sb; }

void ms110_rx_set_min_sync_quality(ms110_rx_t *rx, double q)
{ if (rx) rx->min_sync_quality = q; }

const char *ms110_version(void) { return "0.1.0"; }

/* ---------------------------------------------------------------- input */

static int reserve(ms110_rx_t *rx, size_t extra)
{
    size_t want = rx->n + extra;
    if (want <= rx->cap) return 0;
    {
        size_t cap = rx->cap ? rx->cap : 1u << 16;
        ms110_cpx *p;
        while (cap < want) cap *= 2;
        p = realloc(rx->buf, cap * sizeof *p);
        if (!p) return -1;
        rx->buf = p;
        rx->cap = cap;
    }
    return 0;
}

void ms110_rx_process_f32(ms110_rx_t *rx, const float *audio, size_t n)
{
    size_t i;
    if (!rx || !audio || reserve(rx, n) != 0) return;
    /* Real SSB audio goes in as I with Q = 0. The image at -2*carrier =
     * -3600 Hz sits far outside the matched filter's ~1.5 kHz passband, so it
     * is rejected without an explicit Hilbert transform. */
    for (i = 0; i < n; i++) rx->buf[rx->n + i] = (double)audio[i];
    rx->n += n;
    rx->t_seconds += (double)n / rx->fs;
}

void ms110_rx_process_cf32(ms110_rx_t *rx, const float *iq, size_t n_complex)
{
    size_t i;
    if (!rx || !iq || reserve(rx, n_complex) != 0) return;
    rx->complex_input = 1;
    for (i = 0; i < n_complex; i++)
        rx->buf[rx->n + i] = (double)iq[2 * i] + (double)iq[2 * i + 1] * I;
    rx->n += n_complex;
    rx->t_seconds += (double)n_complex / rx->fs;
}

/* ------------------------------------------------------------- analysis */

typedef struct {
    double score;
    long   at;
    double f;
    int    usb;
} rx_cand_t;

static int rx_cand_cmp(const void *a, const void *b)
{
    double x = ((const rx_cand_t *)a)->score, y = ((const rx_cand_t *)b)->score;
    return (x < y) ? 1 : (x > y) ? -1 : 0;
}

void ms110_rx_flush(ms110_rx_t *rx)
{
    int hlen, gd, i, ncand = 0, sb;
    rx_cand_t cands[2 * MAX_CANDIDATES];
    ms110_sync_result_t found[MAX_CANDIDATES];
    ms110_cpx *work = NULL, *mirror = NULL;
    int sidebands[2], nsides = 0;

    if (!rx || rx->analysed || rx->n == 0) return;
    rx->analysed = 1;

    hlen = ms110_rrc_taps(rx->sps);
    gd   = (hlen - 1) / 2;
    if (rx->n < (size_t)(MS110_ACQ_SYMS * rx->sps + hlen)) return;

    /*
     * Sideband. For REAL audio, mixing with -carrier selects the opposite
     * image, which conjugates the baseband and so un-mirrors a wrong-sideband
     * recording. That is the validated path -- it is how the LSB recordings in
     * recordings/ decode.
     *
     * It does NOT work for COMPLEX input. A complex capture has only one
     * image, so mixing with -carrier merely translates it; the conjugation
     * that real input got for free never happens, and the constellation stays
     * mirrored. It decodes to the random floor while still finding a preamble,
     * which is the worst kind of failure -- it looks like a lock.
     *
     * So complex LSB is handled explicitly: conjugate the capture, which maps
     * LSB to USB exactly, then search it with the positive carrier. Found by
     * the closed-loop test (tests/ms110loop.c); the path had never been
     * exercised, because every LSB recording in the corpus is real audio.
     */
    if (rx->sideband == MS110_SIDEBAND_USB) {
        sidebands[0] = 1; nsides = 1;
    } else if (rx->sideband == MS110_SIDEBAND_LSB) {
        sidebands[0] = 0; nsides = 1;
    } else {
        sidebands[0] = 1; sidebands[1] = 0; nsides = 2;
    }

    if (rx->complex_input && (nsides == 2 || sidebands[0] == 0)) {
        size_t k;
        mirror = malloc(rx->n * sizeof *mirror);
        if (mirror) for (k = 0; k < rx->n; k++) mirror[k] = conj(rx->buf[k]);
    }

    for (sb = 0; sb < nsides; sb++) {
        int usb = sidebands[sb];
        const ms110_cpx *src = rx->buf;
        double carrier = usb ? MS110_CARRIER_HZ : -MS110_CARRIER_HZ;
        int nf;
        if (!usb && rx->complex_input) {
            if (!mirror) continue;
            src = mirror; carrier = MS110_CARRIER_HZ;
        }
        nf = ms110_find_sync(src, rx->n, carrier, rx->fs, rx->sps,
                                 rx->freq_half_range, FREQ_STEP_HZ,
                                 found, MAX_CANDIDATES);
        for (i = 0; i < nf && ncand < (int)(sizeof cands / sizeof *cands); i++) {
            cands[ncand].score = found[i].score;
            cands[ncand].at    = found[i].start_sample;
            cands[ncand].f     = found[i].freq_hz;
            cands[ncand].usb   = usb;
            ncand++;
        }
    }
    if (ncand == 0) return;
    qsort(cands, (size_t)ncand, sizeof *cands, rx_cand_cmp);

    /*
     * Take candidates in score order rather than the global maximum. A strong
     * tonal burst — the "188-110 MOD" hybrid variant's 4/6-tone head, say —
     * can correlate nearly as well as a genuine preamble, so the receiver
     * requires an ASSIGNED Table XI code and a clean pattern match before it
     * commits (the lab notes, "strong tonal bursts cause false sync locks").
     */
    for (i = 0; i < ncand; i++) {
        long from = cands[i].at - 2L * gd, start = 0;
        double carrier = cands[i].usb ? MS110_CARRIER_HZ : -MS110_CARRIER_HZ;
        const ms110_cpx *src = rx->buf;
        ms110_decode_t dec;

        if (cands[i].score < rx->min_sync_quality) continue;
        if (from < 0) from = 0;
        if (!cands[i].usb && rx->complex_input) {
            if (!mirror) continue;
            src = mirror; carrier = MS110_CARRIER_HZ;
        }

        /* MS110_NO_EQ: A/B switch, same spirit as MS110_HARD. Kept because
         * the equalizer is not always a win -- see lab-note task 15. */
        if (ms110_decode_from(src, rx->n, from, cands[i].f, carrier,
                              rx->fs, rx->sps, getenv("MS110_NO_EQ") ? 0 : 1,
                              &dec, &start) != 0)
            continue;
        if (dec.pre.pattern_errors > MAX_PATTERN_ERRORS) { ms110_decode_free(&dec); continue; }

        if (rx->sync_cb) {
            ms110_sync_t s;
            memset(&s, 0, sizeof s);
            s.rate              = dec.rate;
            s.interleave        = dec.il;
            s.digital_voice     = dec.digital_voice;
            s.d1                = dec.pre.d1;
            s.d2                = dec.pre.d2;
            s.countdown         = dec.pre.countdown;
            s.time_s            = (double)start / rx->fs;
            s.carrier_offset_hz = cands[i].usb ? cands[i].f : -cands[i].f;
            s.sideband_inverted = !cands[i].usb;
            s.sync_quality      = cands[i].score;
            s.pattern_errors    = dec.pre.pattern_errors;
            rx->sync_cb(&s, rx->sync_user);
        }
        if (rx->frame_cb && dec.n_bytes > 0) {
            ms110_frame_t f;
            memset(&f, 0, sizeof f);
            f.data         = dec.bytes;
            f.len          = dec.n_bytes;
            f.rate         = dec.rate;
            f.interleave   = dec.il;
            f.time_s       = (double)start / rx->fs;
            f.saw_eom      = dec.saw_eom;
            f.ber_estimate = dec.ber_estimate;
            rx->frame_cb(&f, rx->frame_user);
        }
        ms110_decode_free(&dec);
        break;                      /* one burst per stream, for now */
    }
    free(work);
    free(mirror);
}
