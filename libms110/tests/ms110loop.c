/*
 * ms110loop — closed-loop test: transmit, modulate, receive, compare bytes.
 * Copyright (c) 2026 Pieter Ibelings. SPDX-License-Identifier: MIT
 *
 * This exercises what the symbol-stream test cannot: the MODULATOR and the
 * receiver's front end. ms110tx proves the tribit stream is right, but says
 * nothing about pulse shaping, the carrier, sideband handling or ramping.
 * Here the bytes have to survive all of it.
 *
 * READ THE RUNG BEFORE BELIEVING THE RESULT. This is rung 1 -- our receiver
 * decoding our transmitter. It cannot detect an error both share, which is
 * exactly how the AIS CRC bug survived (see ../../README.md). Its value is
 * narrower and still real: it catches modulator and front-end regressions
 * immediately, in one command, without needing a capture or the generator.
 *
 * What actually proves the waveform is testfiles (rung 1 against an
 * INDEPENDENT implementation), the off-air recordings (rung 4), and Table XVI
 * (rung 5, still unmeasured).
 *
 * The LSB case is worth its own row. Sideband is set on the complex baseband,
 * and Re{conj(x)} == Re{x} means an audio-path test can never see it -- so
 * this drives the IQ path, where getting it backwards is visible.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "internal.h"

static const char *PAYLOAD_TEXT = "MS110 REFERENCE 0123456789 ";
#define PAYLOAD_BYTES 96

struct result { uint8_t data[512]; size_t len; int frames, eom; double ber; };

static void on_frame(const ms110_frame_t *f, void *user)
{
    struct result *r = user;
    r->frames++;
    r->eom |= f->saw_eom;
    r->ber = f->ber_estimate;
    if (r->len == 0 && f->len) {
        size_t n = f->len < sizeof r->data ? f->len : sizeof r->data;
        memcpy(r->data, f->data, n);
        r->len = n;
    }
}

struct mode { const char *tag; ms110_rate_t rate; ms110_interleave_t il; };

static const struct mode MODES[] = {
    { "75S",   MS110_RATE_75,   MS110_INTERLEAVE_SHORT },
    { "150S",  MS110_RATE_150,  MS110_INTERLEAVE_SHORT },
    { "300S",  MS110_RATE_300,  MS110_INTERLEAVE_SHORT },
    { "600S",  MS110_RATE_600,  MS110_INTERLEAVE_SHORT },
    { "600L",  MS110_RATE_600,  MS110_INTERLEAVE_LONG  },
    { "1200S", MS110_RATE_1200, MS110_INTERLEAVE_SHORT },
    { "2400S", MS110_RATE_2400, MS110_INTERLEAVE_SHORT },
    { "2400L", MS110_RATE_2400, MS110_INTERLEAVE_LONG  },
    { "4800Z", MS110_RATE_4800, MS110_INTERLEAVE_ZERO  }
};

static int run_one(const struct mode *m, int use_iq, ms110_sideband_t sb,
                   const uint8_t *payload, size_t nbytes)
{
    ms110_tx_cfg_t cfg;
    uint8_t *sym = NULL;
    float *iq = NULL, *au = NULL;
    size_t nsym, nsamp;
    struct result res;
    ms110_rx_t *rx;
    int ok;

    memset(&res, 0, sizeof res);
    res.ber = -1;

    ms110_tx_cfg_init(&cfg);
    cfg.rate = m->rate;
    cfg.interleave = m->il;
    cfg.sideband = sb;

    nsym = ms110_tx_symbols(payload, nbytes, &cfg, &sym);
    if (!nsym) { printf("  %-6s %-3s FAIL: no symbols\n", m->tag, use_iq ? "iq" : "aud"); return 1; }

    nsamp = ms110_tx_modulate(sym, nsym, &cfg, use_iq ? &iq : NULL,
                              use_iq ? NULL : &au);
    free(sym);
    if (!nsamp) { printf("  %-6s FAIL: no samples\n", m->tag); return 1; }

    rx = ms110_rx_create(cfg.sample_rate_hz);
    if (!rx) { free(iq); free(au); return 1; }
    ms110_rx_set_frame_callback(rx, on_frame, &res);
    ms110_rx_set_sideband(rx, sb);
    if (use_iq) ms110_rx_process_cf32(rx, iq, nsamp);
    else        ms110_rx_process_f32(rx, au, nsamp);
    ms110_rx_flush(rx);
    ms110_rx_destroy(rx);
    free(iq); free(au);

    ok = (res.len == nbytes) && !memcmp(res.data, payload, nbytes) && res.eom;
    printf("  %-6s %-3s %-3s %s  %zu/%zu bytes%s",
           m->tag, use_iq ? "iq" : "aud",
           sb == MS110_SIDEBAND_LSB ? "lsb" : "usb",
           ok ? "ok  " : "FAIL", res.len, nbytes,
           res.eom ? ", EOM" : ", NO EOM");
    if (res.ber >= 0) printf(", re-encode BER %.4f", res.ber);
    printf("\n");
    return ok ? 0 : 1;
}

int main(void)
{
    uint8_t payload[PAYLOAD_BYTES];
    size_t len = strlen(PAYLOAD_TEXT), i, m;
    int fail = 0;

    for (i = 0; i < PAYLOAD_BYTES; i++) payload[i] = (uint8_t)PAYLOAD_TEXT[i % len];

    printf("Closed loop: TX -> modulate -> RX -> compare (rung 1, see header)\n");
    for (m = 0; m < sizeof MODES / sizeof MODES[0]; m++) {
        fail += run_one(&MODES[m], 0, MS110_SIDEBAND_USB, payload, PAYLOAD_BYTES);
        fail += run_one(&MODES[m], 1, MS110_SIDEBAND_USB, payload, PAYLOAD_BYTES);
    }
    /* Sideband only exists on the IQ path -- see the header. */
    printf("\nSideband (IQ only; the audio path cannot carry it):\n");
    fail += run_one(&MODES[6], 1, MS110_SIDEBAND_LSB, payload, PAYLOAD_BYTES);

    printf("\n  %s\n", fail ? "FAILURES" : "all closed-loop cases passed");
    return fail ? 1 : 0;
}
