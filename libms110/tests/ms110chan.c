/*
 * ms110chan — put a clean reference burst through an HF channel and measure.
 * Copyright (c) 2026 Pieter Ibelings. SPDX-License-Identifier: MIT
 *
 * The bench for lab-note item 1. A clean burst from the generator's
 * reference set has a known transmitted symbol stream, so after a channel and
 * some noise the SYMBOL ERROR RATE is directly measurable — which is the only
 * way to tell an equalizer change from an equalizer opinion.
 *
 *   Watterson channel   ITU-R F.1487 / MIL-STD-188-110D Appendix E, ported
 *                       from the Swift reference's Watterson channel
 *                       block so numbers are comparable to
 *                       the baseline recorded in the lab notes.
 *
 * SNR is defined the way Table XVI defines it: signal and noise power both
 * measured in 3 kHz. Levels are analytic — nothing is renormalised per block
 * and nothing is calibrated from a measured SNR.
 *
 * WHAT THIS IS NOT: proof. It is a co-developed pair (rung 1). The arbiters
 * are recordings/ (rung 4) and Table XVI (rung 5).
 *
 * Usage:
 *   ms110chan <ref.iq.wav> <ref.tribits.txt>
 *             [--multipath MS] [--doppler HZ] [--snr DB]
 *             [--seed N] [--trials N] [--equalize] [--quiet]
 */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "dsp.h"
#include "chansim.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* --------------------------------------------------------------- I/O */

static ms110_cpx *read_iq_wav(const char *path, size_t *n_out, double *fs_out)
{
    FILE *fp = fopen(path, "rb");
    unsigned char hdr[12], ch[8];
    unsigned rate = 0, sz;
    int chans = 1, bits = 0;
    long data_len = 0;
    short *pcm; ms110_cpx *out; size_t frames, i;

    if (!fp) { perror(path); return NULL; }
    if (fread(hdr, 1, 12, fp) != 12 || memcmp(hdr, "RIFF", 4)) { fclose(fp); return NULL; }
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
    if (bits != 16 || !rate || data_len <= 0) { fclose(fp); return NULL; }
    frames = (size_t)data_len / (size_t)(2 * chans);
    pcm = malloc((size_t)data_len);
    out = malloc(frames * sizeof *out);
    if (!pcm || !out) { free(pcm); free(out); fclose(fp); return NULL; }
    if (fread(pcm, 1, (size_t)data_len, fp) != (size_t)data_len) frames = 0;
    fclose(fp);
    for (i = 0; i < frames; i++)
        out[i] = pcm[i * (size_t)chans] / 32768.0
               + ((chans >= 2) ? pcm[i * (size_t)chans + 1] / 32768.0 : 0.0) * I;
    free(pcm);
    *n_out = frames; *fs_out = (double)rate;
    return out;
}

static uint8_t *read_tribits(const char *path, size_t *n_out)
{
    FILE *fp = fopen(path, "rb");
    uint8_t *out; size_t n = 0, cap = 1 << 16; int c;
    if (!fp) { perror(path); return NULL; }
    out = malloc(cap);
    if (!out) { fclose(fp); return NULL; }
    while ((c = fgetc(fp)) != EOF) {
        if (c < '0' || c > '7') continue;
        if (n == cap) { uint8_t *p = realloc(out, cap * 2); if (!p) break; out = p; cap *= 2; }
        out[n++] = (uint8_t)(c - '0');
    }
    fclose(fp);
    *n_out = n;
    return out;
}

/* --------------------------------------------------------------- main */

int main(int argc, char **argv)
{
    const char *wav = NULL, *trib = NULL;
    double multipath_ms = 0.0, doppler_hz = 0.0, snr_db = 1e9;
    int seed = 1, trials = 1, equalize = 1, quiet = 0, i, tr, oracle = 0;
    unsigned long long chanseed = 0;   /* exact apply_channel seed (xvi repro) */
    const char *wavout = NULL;         /* write the impaired signal out */
    size_t n = 0, ntrib = 0;
    double fs = 0.0, psig = 0.0;
    int sps;
    ms110_cpx *x = NULL, *y = NULL;
    uint8_t *ref = NULL;
    tap_t taps[2];
    int ntaps;
    double ser_sum = 0.0, ser_data_sum = 0.0;
    int ok_payload = 0, ok_sync = 0;
    ms110_eq_cfg_t eq;

    for (i = 1; i < argc; i++) {
        if      (!strcmp(argv[i], "--multipath") && i + 1 < argc) multipath_ms = atof(argv[++i]);
        else if (!strcmp(argv[i], "--doppler")   && i + 1 < argc) doppler_hz   = atof(argv[++i]);
        else if (!strcmp(argv[i], "--snr")       && i + 1 < argc) snr_db       = atof(argv[++i]);
        else if (!strcmp(argv[i], "--seed")      && i + 1 < argc) seed         = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--chanseed")  && i + 1 < argc) chanseed     = strtoull(argv[++i], NULL, 10);
        else if (!strcmp(argv[i], "--wavout")    && i + 1 < argc) wavout       = argv[++i];
        else if (!strcmp(argv[i], "--trials")    && i + 1 < argc) trials       = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--equalize")) equalize = 1;
        else if (!strcmp(argv[i], "--noeq"))     equalize = 0;
        else if (!strcmp(argv[i], "--quiet"))    quiet = 1;
        else if (!strcmp(argv[i], "--nlms"))     { ms110_eq_get_default(&eq); eq.algo = MS110_EQ_NLMS; ms110_eq_set_default(&eq); }
        else if (!strcmp(argv[i], "--rls"))      { ms110_eq_get_default(&eq); eq.algo = MS110_EQ_RLS;  ms110_eq_set_default(&eq); }
        else if (!strcmp(argv[i], "--ls"))       { ms110_eq_get_default(&eq); eq.algo = MS110_EQ_LSDFE; ms110_eq_set_default(&eq); }
        else if (!strcmp(argv[i], "--pre")    && i + 1 < argc) { ms110_eq_get_default(&eq); eq.lag_pre  = atoi(argv[++i]); ms110_eq_set_default(&eq); }
        else if (!strcmp(argv[i], "--post")   && i + 1 < argc) { ms110_eq_get_default(&eq); eq.lag_post = atoi(argv[++i]); eq.ff_taps_fixed = 1; ms110_eq_set_default(&eq); }
        else if (!strcmp(argv[i], "--iters")  && i + 1 < argc) { ms110_eq_get_default(&eq); eq.iters    = atoi(argv[++i]); ms110_eq_set_default(&eq); }
        else if (!strcmp(argv[i], "--estwin")  && i + 1 < argc) { ms110_eq_get_default(&eq); eq.est_win  = atoi(argv[++i]); ms110_eq_set_default(&eq); }
        else if (!strcmp(argv[i], "--eststep") && i + 1 < argc) { ms110_eq_get_default(&eq); eq.est_step = atoi(argv[++i]); ms110_eq_set_default(&eq); }
        else if (!strcmp(argv[i], "--delay")  && i + 1 < argc) { ms110_eq_get_default(&eq); eq.dfe_delay = atoi(argv[++i]); ms110_eq_set_default(&eq); }
        else if (!strcmp(argv[i], "--oracle"))   oracle = 1;
        else if (!strcmp(argv[i], "--aided"))    { ms110_eq_get_default(&eq); eq.probe_only = 0; ms110_eq_set_default(&eq); }
        else if (!strcmp(argv[i], "--frac"))     { ms110_eq_get_default(&eq); eq.frac = 1; eq.ff_taps_fixed = 1; ms110_eq_set_default(&eq); }
        else if (!strcmp(argv[i], "--nodd"))     { ms110_eq_get_default(&eq); eq.dd_adapt = 0; ms110_eq_set_default(&eq); }
        else if (!strcmp(argv[i], "--track"))    { ms110_eq_get_default(&eq); eq.gain_track = 1; ms110_eq_set_default(&eq); }
        else if (!strcmp(argv[i], "--ff")     && i + 1 < argc) { ms110_eq_get_default(&eq); eq.ff_taps = atoi(argv[++i]); eq.ff_taps_fixed = 1; ms110_eq_set_default(&eq); }
        else if (!strcmp(argv[i], "--fb")     && i + 1 < argc) { ms110_eq_get_default(&eq); eq.fb_taps = atoi(argv[++i]); ms110_eq_set_default(&eq); }
        else if (!strcmp(argv[i], "--lambda") && i + 1 < argc) { ms110_eq_get_default(&eq); eq.lambda  = atof(argv[++i]); ms110_eq_set_default(&eq); }
        else if (!strcmp(argv[i], "--delta")  && i + 1 < argc) { ms110_eq_get_default(&eq); eq.delta   = atof(argv[++i]); ms110_eq_set_default(&eq); }
        else if (!wav) wav = argv[i];
        else if (!trib) trib = argv[i];
    }
    if (!wav || !trib) {
        fprintf(stderr,
            "usage: %s <ref.iq.wav> <ref.tribits.txt>\n"
            "       [--multipath MS] [--doppler HZ] [--snr DB]\n"
            "       [--seed N] [--trials N] [--equalize|--noeq] [--quiet]\n", argv[0]);
        return 2;
    }

    x = read_iq_wav(wav, &n, &fs);
    ref = read_tribits(trib, &ntrib);
    if (!x || !ref) { free(x); free(ref); return 1; }
    sps = (int)(fs / MS110_SYMBOL_RATE);
    y = malloc(n * sizeof *y);
    if (!y) { free(x); free(ref); return 1; }

    for (i = 0; (size_t)i < n; i++) {
        double re = creal(x[i]), im = cimag(x[i]);
        psig += re * re + im * im;
    }
    psig /= (double)n;

    /* Table XVI's channels: two independent Rayleigh paths of EQUAL average
     * power, or one fixed path. */
    if (multipath_ms > 0.0) {
        taps[0].delay_sec = 0.0;
        taps[0].power_db  = -3.0103;
        taps[0].doppler_hz = doppler_hz;
        taps[1].delay_sec = multipath_ms / 1000.0;
        taps[1].power_db  = -3.0103;
        taps[1].doppler_hz = doppler_hz;
        ntaps = 2;
    } else {
        taps[0].delay_sec = 0.0;
        taps[0].power_db  = 0.0;
        taps[0].doppler_hz = doppler_hz;
        ntaps = 1;
    }

    for (tr = 0; tr < trials; tr++) {
        sm64_t nrng;
        ms110_sync_result_t found[4];
        ms110_decode_t dec;
        long burst_start = 0, from;
        int nf;
        size_t k, skip, avail, cmp, mism = 0, mism_data = 0, cmp_data = 0;

        if (apply_channel(x, n, fs, taps, ntaps, chanseed ? (uint64_t)chanseed : (uint64_t)(seed + tr), y) != 0) break;

        if (snr_db < 500.0) {
            /* Noise power in 3 kHz equals signal power / SNR; spread over the
             * full sampled bandwidth that is sigma^2 = P/SNR * fs/3000 per
             * complex sample. */
            double npow = psig / pow(10.0, snr_db / 10.0) * (fs / 3000.0);
            double sigma = sqrt(npow / 2.0);
            nrng.s = (uint64_t)(0x5EEDu + seed + tr);
            for (i = 0; (size_t)i < n; i++)
                y[i] += sigma * sm64_gauss(&nrng) + sigma * sm64_gauss(&nrng) * I;
        }

        /*
         * --wavout: write the impaired signal, so a human can LISTEN to the
         * channel the numbers describe. Stereo = IQ; its left channel alone
         * is the SSB audio, so one file serves both.
         */
        if (wavout) {
            FILE *w = fopen(wavout, "wb");
            if (w) {
                uint32_t u32; uint16_t u16; size_t q;
                double pk = 0.0;
                for (q = 0; q < n; q++) {
                    if (fabs(creal(y[q])) > pk) pk = fabs(creal(y[q]));
                    if (fabs(cimag(y[q])) > pk) pk = fabs(cimag(y[q]));
                }
                if (pk <= 0.0) pk = 1.0;
                fwrite("RIFF", 1, 4, w);
                u32 = (uint32_t)(36 + n * 4); fwrite(&u32, 4, 1, w);
                fwrite("WAVEfmt ", 1, 8, w);
                u32 = 16;               fwrite(&u32, 4, 1, w);
                u16 = 1;                fwrite(&u16, 2, 1, w);
                u16 = 2;                fwrite(&u16, 2, 1, w);
                u32 = (uint32_t)fs;     fwrite(&u32, 4, 1, w);
                u32 = (uint32_t)fs * 4; fwrite(&u32, 4, 1, w);
                u16 = 4;                fwrite(&u16, 2, 1, w);
                u16 = 16;               fwrite(&u16, 2, 1, w);
                fwrite("data", 1, 4, w);
                u32 = (uint32_t)(n * 4); fwrite(&u32, 4, 1, w);
                for (q = 0; q < n; q++) {
                    int16_t a = (int16_t)(creal(y[q]) / pk * 26000.0);
                    int16_t b = (int16_t)(cimag(y[q]) / pk * 26000.0);
                    fwrite(&a, 2, 1, w); fwrite(&b, 2, 1, w);
                }
                fclose(w);
                printf("  wrote %s (%zu samples, %.0f Hz, stereo IQ)\n",
                       wavout, n, fs);
            }
        }

        /* The clean reference bursts start at segment zero, so the recovered
         * symbol stream aligns with the truth file from symbol 0. */
        if (oracle) ms110_ls_set_oracle(ref, ntrib);
        ms110_ls_set_truth(ref, ntrib);
        nf = ms110_find_sync(y, n, MS110_CARRIER_HZ, fs, sps, 250.0, 25.0, found, 4);
        if (nf <= 0) { if (!quiet) printf("  trial %d: NO SYNC\n", tr); continue; }
        from = found[0].start_sample - (long)(ms110_rrc_taps(sps) - 1);
        if (from < 0) from = 0;
        if (ms110_decode_from(y, n, from, found[0].freq_hz, MS110_CARRIER_HZ,
                              fs, sps, equalize, &dec, &burst_start) != 0) {
            if (!quiet) printf("  trial %d: NO PREAMBLE\n", tr);
            continue;
        }
        ok_sync++;

        skip  = (size_t)(ms110_sync_segments(dec.il) - 1 - dec.pre.countdown) * MS110_SEG_SYMS;
        avail = (ntrib > skip) ? ntrib - skip : 0;
        cmp   = (dec.n_onair < avail) ? dec.n_onair : avail;
        for (k = 0; k < cmp; k++) {
            if (dec.onair[k] != ref[skip + k]) mism++;
            if (k >= dec.preamble_syms) {
                cmp_data++;
                if (dec.onair[k] != ref[skip + k]) mism_data++;
            }
        }
        ser_sum      += cmp      ? (double)mism      / (double)cmp      : 1.0;
        ser_data_sum += cmp_data ? (double)mism_data / (double)cmp_data : 1.0;
        /*
         * MS110_SERDUMP: truth SER per 480-symbol segment (0.2 s), one line
         * per burst. Localises WHERE a burst breaks -- a uniform profile is a
         * geometry failure, a few hot stretches are fade tracking. Built for
         * note 2z's seeds 2/3.
         */
        if (getenv("MS110_SERDUMP")) {
            size_t g0;
            fprintf(stderr, "      serdump t%d (countdown %d, preamble %zu syms, skip %zu):",
                    tr, dec.pre.countdown, dec.preamble_syms, skip);
            for (g0 = 0; g0 < cmp; g0 += 480) {
                size_t g1 = g0 + 480 < cmp ? g0 + 480 : cmp, kk, bad = 0;
                for (kk = g0; kk < g1; kk++)
                    if (dec.onair[kk] != ref[skip + kk]) bad++;
                fprintf(stderr, " %02.0f", 99.0 * (double)bad / (double)(g1 - g0));
            }
            fprintf(stderr, "\n");
        }
        if (dec.n_bytes >= 27 && !memcmp(dec.bytes, "MS110 REFERENCE 0123456789 ", 27))
            ok_payload++;

        if (!quiet)
            printf("  trial %2d: SER %.4f (data %.4f)  fine %+.2f Hz  reBER %.3f  flush %d/%d  %zu bytes%s  %s\n",
                   tr, cmp ? (double)mism / (double)cmp : 1.0,
                   cmp_data ? (double)mism_data / (double)cmp_data : 1.0,
                   found[0].freq_hz, dec.ber_estimate,
                   dec.flush_zeros, dec.flush_len,
                   dec.n_bytes, dec.saw_eom ? " EOM" : "",
                   (dec.n_bytes >= 27 && !memcmp(dec.bytes, "MS110 REFERENCE 0123456789 ", 27))
                       ? "payload OK" : "payload BAD");
        ms110_decode_free(&dec);
    }

    ms110_eq_get_default(&eq);
    printf("%-22s %-4s ff%02d fb%02d L%.4f%s  mp %4.1f ms  dop %4.1f Hz  snr %5.1f dB  ->  "
           "SER %.4f (data %.4f)  sync %d/%d  payload %d/%d\n",
           strrchr(wav, '/') ? strrchr(wav, '/') + 1 : wav,
           !equalize ? "none" : (eq.algo == MS110_EQ_RLS ? "rls" :
                                 eq.algo == MS110_EQ_LSDFE ? "ls" : "nlms"),
           eq.ff_taps, eq.fb_taps, eq.lambda, eq.gain_track ? (eq.dd_adapt?"+trk":"+tkF") : (eq.dd_adapt?"    ":"  -F"),
           multipath_ms, doppler_hz, snr_db > 500.0 ? 99.9 : snr_db,
           ser_sum / trials, ser_data_sum / trials,
           ok_sync, trials, ok_payload, trials);
    printf("    self-score (probe error rate the receiver sees) = %.4f\n",
           ms110_ls_last_score());
    {
        long anch, fail; double resid;
        ms110_ls_stats(&anch, &fail, &resid);
        if (anch || fail)
            printf("    anchors %ld ok / %ld failed, mean LS residual %.5f%s\n",
                   anch, fail, resid, oracle ? "  [ORACLE estimate]" : "");
    }

    free(x); free(y); free(ref);
    return 0;
}
