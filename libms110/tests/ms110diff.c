/*
 * ms110diff — differential test against the Swift reference transmitter.
 * Copyright (c) 2026 Pieter Ibelings. SPDX-License-Identifier: MIT
 *
 * Usage: ms110diff <burst.wav> [burst.tribits.txt] [--equalize] [--expect TEXT]
 *
 * The .tribits.txt sidecar is the transmitted 8-PSK symbol stream, preamble
 * first. Reproducing it proves FEC, interleaving, modified-Gray, framing,
 * probe insertion and scrambling are ALL correct at once — which is a much
 * sharper instrument than an end-to-end payload compare, because it says WHERE
 * a port went wrong rather than only that it did.
 *
 * This is rung 1 of the conformance ladder against a co-developed pair, so it
 * proves the PORT, not the waveform. The waveform is proved by the recordings
 * and by Table XVI. See ../../README.md.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "dsp.h"

/* ------------------------------------------------------------------- WAV */

static ms110_cpx *read_wav(const char *path, size_t *n_out, double *fs_out,
                           int *chans_out)
{
    FILE *fp = fopen(path, "rb");
    unsigned char hdr[12], ch[8];
    unsigned rate = 0, sz;
    int chans = 1, bits = 0;
    long data_len = 0;
    short *pcm;
    ms110_cpx *out;
    size_t frames, i;

    if (!fp) { perror(path); return NULL; }
    if (fread(hdr, 1, 12, fp) != 12 || memcmp(hdr, "RIFF", 4) || memcmp(hdr + 8, "WAVE", 4)) {
        fprintf(stderr, "%s: not a WAV\n", path); fclose(fp); return NULL;
    }
    for (;;) {
        if (fread(ch, 1, 8, fp) != 8) break;
        sz = ch[4] | ch[5] << 8 | ch[6] << 16 | (unsigned)ch[7] << 24;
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
    if (bits != 16 || !rate || data_len <= 0) {
        fprintf(stderr, "%s: need 16-bit PCM\n", path); fclose(fp); return NULL;
    }
    frames = (size_t)data_len / (size_t)(2 * chans);
    pcm = malloc((size_t)data_len);
    out = malloc(frames * sizeof *out);
    if (!pcm || !out) { free(pcm); free(out); fclose(fp); return NULL; }
    if (fread(pcm, 1, (size_t)data_len, fp) != (size_t)data_len) frames = 0;
    fclose(fp);

    /* Stereo is the generator's IQ layout: I in ch0, Q in ch1. Mono is the
     * real SSB audio, fed as I with Q = 0. */
    for (i = 0; i < frames; i++) {
        double re = pcm[i * (size_t)chans] / 32768.0;
        double im = (chans >= 2) ? pcm[i * (size_t)chans + 1] / 32768.0 : 0.0;
        out[i] = re + im * I;
    }
    free(pcm);
    *n_out = frames; *fs_out = (double)rate; *chans_out = chans;
    return out;
}

/* ------------------------------------------------------------- tribits */

static uint8_t *read_tribits(const char *path, size_t *n_out)
{
    FILE *fp = fopen(path, "rb");
    uint8_t *out;
    size_t n = 0, cap = 1 << 16;
    int c;
    if (!fp) { perror(path); return NULL; }
    out = malloc(cap);
    if (!out) { fclose(fp); return NULL; }
    while ((c = fgetc(fp)) != EOF) {
        if (c < '0' || c > '7') continue;
        if (n == cap) {
            uint8_t *p = realloc(out, cap * 2);
            if (!p) { free(out); fclose(fp); return NULL; }
            out = p; cap *= 2;
        }
        out[n++] = (uint8_t)(c - '0');
    }
    fclose(fp);
    *n_out = n;
    return out;
}

/* ---------------------------------------------------------------- main */

int main(int argc, char **argv)
{
    const char *wav = NULL, *trib = NULL, *expect = NULL, *onair_in = NULL;
    int equalize = 0, i, rc = 1, in_rate = 600, in_long = 1;
    size_t n = 0, ntrib = 0, cmp, mism = 0, k;
    double fs = 0.0;
    int chans = 0, sps;
    ms110_cpx *x = NULL;
    uint8_t *ref = NULL;
    ms110_sync_result_t found[8];
    int nf;
    ms110_decode_t dec;
    long best_from = -1, burst_start = 0;
    double best_f = 0.0;

    for (i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "--onair") && i + 1 < argc) onair_in = argv[++i];
        else if (!strcmp(argv[i], "--rate") && i + 1 < argc) in_rate = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--short")) in_long = 0;
        else if (!strcmp(argv[i], "--long"))  in_long = 1;
        else if (!strcmp(argv[i], "--equalize")) equalize = 1;
        else if (!strcmp(argv[i], "--expect") && i + 1 < argc) expect = argv[++i];
        else if (!wav) wav = argv[i];
        else if (!trib) trib = argv[i];
    }
    /*
     * Late-entry back end: run deframing, MGD, deinterleaving and Viterbi over
     * an on-air symbol stream recovered by something other than this library's
     * preamble acquisition. A real link is captured mid-transmission and never
     * shows a preamble (lab-note item 2b). The stream must start at an
     * interleaver-block boundary that is also a scrambler reset.
     */
    if (onair_in) {
        size_t non = 0;
        uint8_t *on = read_tribits(onair_in, &non);
        uint8_t *bytes;
        int eom = 0, fz = 0, fl = 0;
        double ber = -1.0;
        long nb;
        if (!on) return 1;
        bytes = malloc(non + 8);
        if (!bytes) { free(on); return 1; }
        nb = ms110_backend(on, non, 0, (ms110_rate_t)in_rate,
                           in_long ? MS110_INTERLEAVE_LONG : MS110_INTERLEAVE_SHORT,
                           bytes, non + 8, &eom, &fz, &fl, &ber);
        printf("%s: %zu on-air symbols, %d bps %s  ->  %ld bytes%s",
               onair_in, non, in_rate, in_long ? "long" : "short",
               nb, eom ? " (EOM)" : " (no EOM)");
        if (eom) printf("  flush %d/%d zeros", fz, fl);
        if (ber >= 0) printf("  re-encode BER %.4f", ber);
        printf("\n");
        if (nb > 0) {
            long m = nb < 64 ? nb : 64, k2;
            printf("   first %ld bytes: ", m);
            for (k2 = 0; k2 < m; k2++) printf("%02x", bytes[k2]);
            printf("\n   as text: \"");
            for (k2 = 0; k2 < m; k2++)
                putchar((bytes[k2] >= 32 && bytes[k2] < 127) ? bytes[k2] : '.');
            printf("\"\n");
        }
        free(on); free(bytes);
        return 0;
    }
    if (!wav) {
        fprintf(stderr, "usage: %s <burst.wav> [burst.tribits.txt] "
                        "[--equalize] [--expect TEXT]\n"
                        "       %s --onair <tribits.txt> --rate N [--long|--short]\n",
                argv[0], argv[0]);
        return 2;
    }

    x = read_wav(wav, &n, &fs, &chans);
    if (!x) return 1;
    if (fs <= 0.0 || fs / MS110_SYMBOL_RATE != (double)(int)(fs / MS110_SYMBOL_RATE)) {
        fprintf(stderr, "sample rate %.0f is not a multiple of 2400\n", fs);
        free(x); return 1;
    }
    sps = (int)(fs / MS110_SYMBOL_RATE);
    if (trib) { ref = read_tribits(trib, &ntrib); if (!ref) { free(x); return 1; } }

    printf("%-34s %.0f Hz %dch %7.2f s  ", strrchr(wav, '/') ? strrchr(wav, '/') + 1 : wav,
           fs, chans, (double)n / fs);
    fflush(stdout);

    nf = ms110_find_sync(x, n, MS110_CARRIER_HZ, fs, sps, 250.0, 25.0, found, 8);
    if (nf <= 0) { printf("NO SYNC\n"); goto done; }
    best_from = found[0].start_sample - (long)(ms110_rrc_taps(sps) - 1);
    if (best_from < 0) best_from = 0;
    best_f = found[0].freq_hz;

    if (ms110_decode_from(x, n, best_from, best_f, MS110_CARRIER_HZ, fs, sps,
                          equalize, &dec, &burst_start) != 0) {
        printf("NO PREAMBLE / unassigned Table XI code\n");
        goto done;
    }

    printf("%4d bps %-5s D1/D2 %d/%d cd %2d err %d/10 %+6.1f Hz\n",
           (int)dec.rate,
           dec.il == MS110_INTERLEAVE_LONG ? "long" : "short",
           dec.pre.d1, dec.pre.d2, dec.pre.countdown, dec.pre.pattern_errors, best_f);

    if (ref) {
        /* If we locked past segment zero, our symbol 0 is the transmitter's
         * symbol skip*480 — align before comparing. */
        size_t skip = (size_t)(ms110_sync_segments(dec.il) - 1 - dec.pre.countdown)
                      * MS110_SEG_SYMS;
        size_t avail = (ntrib > skip) ? ntrib - skip : 0;
        cmp = (dec.n_onair < avail) ? dec.n_onair : avail;
        for (k = 0; k < cmp; k++) if (dec.onair[k] != ref[skip + k]) mism++;
        printf("   tribits: %zu recovered (from transmitted symbol %zu of %zu), "
               "compared %zu, mismatches %zu  %s\n",
               dec.n_onair, skip, ntrib, cmp, mism, mism == 0 ? "EXACT" : "DIFFER");
        if (mism) {
            size_t first = 0;
            for (k = 0; k < cmp; k++) if (dec.onair[k] != ref[skip + k]) { first = k; break; }
            printf("   first mismatch at symbol %zu (preamble is %zu): "
                   "got %d want %d\n", first, dec.preamble_syms,
                   dec.onair[first], ref[skip + first]);
        }
    }

    printf("   payload: %zu bytes%s", dec.n_bytes, dec.saw_eom ? " (EOM)" : " (no EOM)");
    if (dec.saw_eom)
        printf("  flush %d/%d zeros", dec.flush_zeros, dec.flush_len);
    if (dec.ber_estimate >= 0) printf("  re-encode BER %.4f", dec.ber_estimate);
    if (dec.n_bytes) {
        char pr[49];
        size_t m = dec.n_bytes < 48 ? dec.n_bytes : 48;
        for (k = 0; k < m; k++)
            pr[k] = (dec.bytes[k] >= 32 && dec.bytes[k] < 127) ? (char)dec.bytes[k] : '.';
        pr[m] = 0;
        printf("  \"%s\"", pr);
    }
    printf("\n");

    rc = 0;
    if (ref && mism) rc = 1;
    if (expect) {
        size_t el = strlen(expect);
        int ok = dec.n_bytes >= el && !memcmp(dec.bytes, expect, el);
        printf("   payload prefix %s\n", ok ? "MATCHES" : "DIFFERS");
        if (!ok) rc = 1;
    }
    ms110_decode_free(&dec);

done:
    free(x); free(ref);
    return rc;
}
