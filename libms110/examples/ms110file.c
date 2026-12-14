/*
 * ms110file — decode a 48 kHz mono 16-bit WAV and report what is in it.
 * Copyright (c) 2026 Pieter Ibelings. SPDX-License-Identifier: MIT
 *
 * Usage: ms110file recording.wav
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "ms110.h"

static void on_sync(const ms110_sync_t *s, void *user)
{
    (void)user;
    printf("%8.2f s  %4d bps %-5s%s  D1/D2 %d/%d  %+6.1f Hz  %s  q=%.1f\n",
           s->time_s, (int)s->rate,
           s->interleave == MS110_INTERLEAVE_LONG ? "long" :
           s->interleave == MS110_INTERLEAVE_SHORT ? "short" : "zero",
           s->digital_voice ? " (digital voice)" : "",
           s->d1, s->d2, s->carrier_offset_hz,
           s->sideband_inverted ? "LSB" : "USB", s->sync_quality);
    /* Pattern errors are the trustworthy figure on a weak signal: sync_quality
     * scales with amplitude, but the 10 fixed preamble channel symbols are
     * either read correctly or they are not. */
    printf("           preamble pattern errors %d/10, countdown %d\n",
           s->pattern_errors, s->countdown);
}

static void on_frame(const ms110_frame_t *f, void *user)
{
    (void)user;
    printf("           frame: %zu bytes%s", f->len, f->saw_eom ? " (EOM)" : "");
    /* Re-encode disagreement: ~0 on a real decode, ~0.126 on noise. The only
     * corroboration when there is no EOM. -1 means the rate is uncoded. */
    if (f->ber_estimate >= 0) printf("  re-encode BER %.4f", f->ber_estimate);
    printf("\n");
}

int main(int argc, char **argv)
{
    const char *path = NULL;
    ms110_sideband_t sb = MS110_SIDEBAND_AUTO;
    double minq = 0.0, half_range = 250.0;
    for (int a = 1; a < argc; a++) {
        if      (!strcmp(argv[a], "--usb")) sb = MS110_SIDEBAND_USB;
        else if (!strcmp(argv[a], "--lsb")) sb = MS110_SIDEBAND_LSB;
        else if (!strcmp(argv[a], "--minq")  && a + 1 < argc) minq = atof(argv[++a]);
        else if (!strcmp(argv[a], "--range") && a + 1 < argc) half_range = atof(argv[++a]);
        else if (!path) path = argv[a];
    }
    if (!path) {
        fprintf(stderr, "usage: %s file.wav [--usb|--lsb] [--minq N] [--range HZ]\n",
                argv[0]);
        return 2;
    }
    FILE *fp = fopen(path, "rb");
    if (!fp) { perror(path); return 1; }

    /* Minimal RIFF walk: find fmt and data, require 16-bit PCM. */
    unsigned char hdr[12];
    if (fread(hdr, 1, 12, fp) != 12 || memcmp(hdr, "RIFF", 4) || memcmp(hdr + 8, "WAVE", 4)) {
        fprintf(stderr, "not a WAV\n"); fclose(fp); return 1;
    }
    unsigned rate = 0; int chans = 1, bits = 0; long data_len = 0;
    for (;;) {
        unsigned char ch[8];
        if (fread(ch, 1, 8, fp) != 8) break;
        unsigned sz = ch[4] | ch[5] << 8 | ch[6] << 16 | (unsigned)ch[7] << 24;
        if (!memcmp(ch, "fmt ", 4)) {
            unsigned char f[16];
            if (fread(f, 1, 16, fp) != 16) break;
            chans = f[2] | f[3] << 8;
            rate  = f[4] | f[5] << 8 | f[6] << 16 | (unsigned)f[7] << 24;
            bits  = f[14] | f[15] << 8;
            if (sz > 16) fseek(fp, (long)sz - 16, SEEK_CUR);
        } else if (!memcmp(ch, "data", 4)) { data_len = (long)sz; break; }
        else fseek(fp, (long)sz + (sz & 1), SEEK_CUR);
    }
    if (bits != 16 || !rate) { fprintf(stderr, "need 16-bit PCM\n"); fclose(fp); return 1; }

    ms110_rx_t *rx = ms110_rx_create((double)rate);
    if (!rx) {
        fprintf(stderr, "sample rate %u is not a multiple of 2400 — resample\n", rate);
        fclose(fp); return 1;
    }
    ms110_rx_set_sync_callback(rx, on_sync, NULL);
    ms110_rx_set_frame_callback(rx, on_frame, NULL);
    ms110_rx_set_sideband(rx, sb);
    ms110_rx_set_min_sync_quality(rx, minq);
    ms110_rx_set_freq_search(rx, half_range);

    printf("%s: %u Hz, %d ch, %.2f s\n", path, rate, chans,
           (double)data_len / (double)(rate * 2 * chans));

    short buf[4096]; float mono[4096];
    long left = data_len;
    while (left > 0) {
        size_t want = sizeof buf / sizeof *buf;
        size_t got = fread(buf, sizeof(short), want, fp);
        if (!got) break;
        left -= (long)(got * sizeof(short));
        size_t n = 0;
        for (size_t i = 0; i < got; i += (size_t)chans) mono[n++] = buf[i] / 32768.0f;
        ms110_rx_process_f32(rx, mono, n);
    }
    ms110_rx_flush(rx);
    ms110_rx_destroy(rx);
    fclose(fp);
    return 0;
}
