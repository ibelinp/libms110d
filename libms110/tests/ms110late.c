/*
 * ms110late — Sync-on-Data: acquire and decode without a preamble.
 * Copyright (c) 2026 Pieter Ibelings. SPDX-License-Identifier: MIT
 *
 * A real 110 link sends its preamble once, at the start. Tune in late — or
 * record a link already running, which is the normal case — and the preamble
 * is gone, and an acquisition built on it stays silent forever. Everything
 * needed is still on the air, in the periodic known probe blocks:
 *
 *   1. FRAME PHASE. Probes repeat every 160 symbols because the data
 *      scrambler resets there, and data does not repeat. Correlating symbol
 *      k against k+160 and folding modulo the frame length shows the probe
 *      half as a contiguous run of high correlation.
 *   2. SCRAMBLER PHASE. Descramble the probe positions at each of the 160
 *      possible offsets; the right one makes the ordinary all-zero probe
 *      blocks collapse to a single constant phase.
 *   3. RATE AND INTERLEAVE. The last two probe blocks of every interleaver
 *      block carry the D1 and D2 Walsh patterns instead of zeros, so they are
 *      the only blocks that do NOT collapse. Reading them gives Table XI, and
 *      their spacing gives frames-per-block, hence the interleave setting.
 *      (Blind autobaud is therefore possible on 110A/B serial, contrary to
 *      the common claim that the rate lives only in the preamble.)
 *   4. Then the ordinary equalizer and back end run from a block boundary.
 *
 * Usage: ms110late <iq.wav> [--centre HZ] [--carrier HZ]
 *                   [--from S] [--to S] [--scan] [--noeq]
 *
 *   --centre  where the wanted signal sits in the capture, in Hz relative to
 *             the capture centre. The record is shifted so it lands on the
 *             nominal 1800 Hz carrier. Needed whenever the SDR was not tuned
 *             to put the signal at +1800.
 *   --scan    print a coarse power spectrum and stop, to find that number.
 */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "dsp.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static ms110_cpx *read_iq_wav(const char *path, size_t *n_out, double *fs_out,
                              int *chans_out)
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
    *n_out = frames; *fs_out = (double)rate; *chans_out = chans;
    return out;
}

/* The data scrambler's own 160-symbol cycle, as unit phasors. */
static void scrambler_cycle(ms110_cpx *w)
{
    ms110_scrambler_t ds;
    int i;
    ms110_scrambler_reset(&ds);
    for (i = 0; i < MS110_SCRAMBLER_RESET; i++) {
        double ph = (double)ms110_scrambler_next(&ds) * M_PI / 4.0;
        w[i] = cos(ph) + sin(ph) * I;
    }
}

/*
 * Best probe coherence over (frame phase, scrambler offset) for one frame
 * shape. `max_frames` and `al_step` throttle it: the carrier sweep runs it
 * cheaply over a prefix with a coarse offset grid, and the final pass runs it
 * in full. Coherence is the right objective for a carrier search because it
 * collapses only when the demodulation is right — a wrong carrier smears the
 * probe phase within a block and the peak disappears.
 */
static double shape_coherence(const ms110_cpx *u, size_t nsym, const ms110_cpx *W,
                              int flen, int fu, size_t max_frames, int al_step,
                              int *out_ps, int *out_al)
{
    int np = flen - fu, ps, al;
    double best = -1.0;
    for (ps = 0; ps < flen; ps++) {
        for (al = 0; al < MS110_SCRAMBLER_RESET; al += al_step) {
            double sum = 0.0; long nf = 0; size_t f;
            for (f = 0; (f + 1) * (size_t)flen <= nsym && (!max_frames || f < max_frames); f++) {
                ms110_cpx acc = 0.0 + 0.0 * I;
                int j, ok = 1;
                for (j = 0; j < np; j++) {
                    size_t idx = f * (size_t)flen + (size_t)ps + (size_t)j;
                    if (idx >= nsym) { ok = 0; break; }
                    acc += u[idx] * conj(W[(idx + (size_t)al) % MS110_SCRAMBLER_RESET]);
                }
                if (!ok) break;
                sum += cabs(acc) / (double)np;
                nf++;
            }
            if (nf > 0 && sum / (double)nf > best) {
                best = sum / (double)nf; *out_ps = ps; *out_al = al;
            }
        }
    }
    return best;
}

static void phase_only(const ms110_cpx *in, ms110_cpx *out, size_t n)
{
    size_t k;
    for (k = 0; k < n; k++) {
        double m = cabs(in[k]);
        out[k] = (m > 1e-12) ? in[k] / m : 1.0;
    }
}

int main(int argc, char **argv)
{
    const char *path = NULL;
    double carrier = 0.0, t_from = 0.0, t_to = 0.0, fs = 0.0, centre = 0.0;
    int equalize = 1, i, chans = 0, sps, scan = 0, timing = 0, timing_search = 0;
    int force_rate = 0;
    const char *force_il = NULL;
    size_t n = 0, nsym, k;
    ms110_cpx *iq = NULL, *even = NULL, *odd = NULL, *u = NULL;
    ms110_cpx W[MS110_SCRAMBLER_RESET];
    /* Table XV frame shapes: 20 unknown + 20 known at 150-1200, and
     * 32 + 16 at 2400/4800. Which one is in use is itself unknown on late
     * entry, so try both and keep whichever shows probe structure. */
    static const struct { int len, unk; } shapes[] = { { 40, 20 }, { 48, 32 } };
    unsigned sh;
    int frame_len = 40, unk = 20;
    int best_ps = 0, best_al = 0, ps, al;
    double best_coh = -1.0;
    int d1 = -1, d2 = -1;
    size_t d1d2_frame = 0;

    for (i = 1; i < argc; i++) {
        if      (!strcmp(argv[i], "--carrier") && i + 1 < argc) carrier = atof(argv[++i]);
        else if (!strcmp(argv[i], "--from")    && i + 1 < argc) t_from  = atof(argv[++i]);
        else if (!strcmp(argv[i], "--to")      && i + 1 < argc) t_to    = atof(argv[++i]);
        else if (!strcmp(argv[i], "--centre") && i + 1 < argc) centre = atof(argv[++i]);
        else if (!strcmp(argv[i], "--center") && i + 1 < argc) centre = atof(argv[++i]);
        else if (!strcmp(argv[i], "--scan"))                    scan = 1;
        else if (!strcmp(argv[i], "--rate") && i + 1 < argc)    force_rate = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--il")   && i + 1 < argc)    force_il = argv[++i];
        else if (!strcmp(argv[i], "--timing-search"))           timing_search = 1;
        else if (!strcmp(argv[i], "--noeq"))                    equalize = 0;
        else if (!path) path = argv[i];
    }
    if (!path) {
        fprintf(stderr, "usage: %s <iq.wav> [--carrier HZ] [--from S] [--to S] [--noeq]\n",
                argv[0]);
        return 2;
    }

    iq = read_iq_wav(path, &n, &fs, &chans);
    if (!iq) return 1;
    {   /* optional time window — drift makes a whole long capture unusable */
        size_t a = (size_t)(t_from * fs);
        size_t b = t_to > 0.0 ? (size_t)(t_to * fs) : n;
        if (a >= n) a = 0;
        if (b > n) b = n;
        if (b > a) { memmove(iq, iq + a, (b - a) * sizeof *iq); n = b - a; }
    }
    printf("%s: %.0f Hz, %d ch, %.2f s\n",
           strrchr(path, '/') ? strrchr(path, '/') + 1 : path, fs, chans, (double)n / fs);

    if (scan) {
        /*
         * Coarse power spectrum by direct DFT on a decimated grid. Crude and
         * slow, but this runs once and only to answer "where are the signals".
         */
        enum { NB = 128 };
        double pw[NB], mx = 0.0;
        int b;
        /*
         * CONTIGUOUS samples, averaged over several blocks. Striding the time
         * series to save work aliases everything — it decimates without a
         * filter, so every frequency above the decimated Nyquist folds and the
         * display is fiction. It showed a 1800 Hz signal at -29 kHz.
         */
        size_t blk = n < 16384 ? n : 16384, nblk = n / blk, bi;
        if (nblk > 8) nblk = 8;
        for (b = 0; b < NB; b++) pw[b] = 0.0;
        for (b = 0; b < NB; b++) {
            double f = -fs / 2.0 + fs * (double)b / (double)NB;
            double acc = 0.0;
            for (bi = 0; bi < nblk; bi++) {
                double ar = 0.0, ai = 0.0;
                size_t t, base = bi * blk;
                for (t = 0; t < blk; t++) {
                    double ph = -2.0 * M_PI * f * (double)t / fs;
                    double c = cos(ph), sn = sin(ph);
                    ar += creal(iq[base + t]) * c - cimag(iq[base + t]) * sn;
                    ai += creal(iq[base + t]) * sn + cimag(iq[base + t]) * c;
                }
                acc += (ar * ar + ai * ai) / (double)blk / (double)blk;
            }
            pw[b] = acc / (double)(nblk ? nblk : 1);
            if (pw[b] > mx) mx = pw[b];
        }
        printf("  coarse spectrum (%.0f Hz bins), dB below peak:\n", fs / NB);
        for (b = 0; b < NB; b++) {
            double f = -fs / 2.0 + fs * (double)b / (double)NB;
            double db = 10.0 * log10(pw[b] / (mx > 0 ? mx : 1) + 1e-30);
            int barlen = (int)(40 + db);
            int q;
            if (db < -40.0) continue;
            printf("   %+9.0f Hz %6.1f ", f, db);
            for (q = 0; q < barlen; q++) putchar('#');
            putchar('\n');
        }
        free(iq); free(even); free(odd);
        return 0;
    }

    if (centre != 0.0) {
        /* Shift the wanted signal onto the nominal carrier. */
        ms110_derotate(iq, n, centre - MS110_CARRIER_HZ, fs);
        printf("  tuned %+.0f Hz: signal at %+.0f moved to the nominal %.0f\n",
               -(centre - MS110_CARRIER_HZ), centre, MS110_CARRIER_HZ);
    }

    if (fs / MS110_SYMBOL_RATE != (double)(int)(fs / MS110_SYMBOL_RATE)) {
        /* Not an integer samples-per-symbol — resample. 62500 Hz, a common
         * SDR rate, is exactly 96/125 of 48000. */
        size_t rn = 0;
        ms110_cpx *r = ms110_resample(iq, n, (long)fs, 48000L, &rn);
        if (!r) { fprintf(stderr, "cannot resample %.0f Hz to 48000\n", fs); free(iq); return 1; }
        printf("  resampled %.0f -> 48000 Hz (%zu -> %zu samples)\n", fs, n, rn);
        free(iq); iq = r; n = rn; fs = 48000.0;
    }

    sps = (int)(fs / MS110_SYMBOL_RATE);
    even = malloc((n / (size_t)sps + 2) * sizeof *even);
    odd  = malloc((n / (size_t)sps + 2) * sizeof *odd);
    if (!even || !odd) { free(iq); free(even); free(odd); return 1; }

    /*
     * Symbol TIMING phase must be searched too. ms110_to_symbols2 samples at a
     * fixed offset into each symbol, which is right only when the
     * transmitter's symbol clock happens to align with sample 0 — true of the
     * generated reference bursts, and false of every real capture. Sampling
     * mid-transition destroys the probe coherence completely, which reads
     * exactly like "this is not 110" and is why the first look at a real
     * off-air signal here found nothing. Offsetting the input pointer by
     * `phase` samples moves the sampling instants.
     */
    if (carrier <= 0.0) {
        /*
         * Search for the carrier. A real capture is tuned by hand and the
         * signal sits wherever it sits; the reference offset of 1800 Hz is
         * only nominal. Probe coherence is the objective because it is exactly
         * what a wrong carrier destroys.
         */
        double cbest = MS110_CARRIER_HZ, sbest = -1.0, c;
        size_t cap = n / (size_t)sps + 2;
        ms110_cpx *tu = malloc(cap * sizeof *tu);
        size_t probe_n = n < (size_t)(6.0 * fs) ? n : (size_t)(6.0 * fs);
        int ph, pbest = 0;

        if (!tu) { free(iq); free(even); free(odd); return 1; }
        scrambler_cycle(W);

        /* Evaluate one (carrier, timing) pair with an EXHAUSTIVE scrambler
         * offset search (al_step 1) over a bounded number of frames. */
        #define TRY_FULL(cc, pp) do {                                              \
            int _p = (((pp) % sps) + sps) % sps;                              \
            size_t _ns = ms110_to_symbols2(iq + _p, probe_n - (size_t)_p,     \
                                           (cc), fs, sps, even, odd, cap);    \
            if (_ns >= 400) {                                                 \
                unsigned _sh; double _sc = -1.0;                              \
                phase_only(even, tu, _ns);                                    \
                for (_sh = 0; _sh < sizeof shapes / sizeof *shapes; _sh++) {  \
                    int _tp, _ta;                                             \
                    double _v = shape_coherence(tu, _ns, W, shapes[_sh].len,  \
                                                shapes[_sh].unk, 90, 1,       \
                                                &_tp, &_ta);                  \
                    if (_v > _sc) _sc = _v;                                   \
                }                                                             \
                if (_sc > sbest) { sbest = _sc; cbest = (cc); pbest = _p; }   \
            }                                                                 \
        } while (0)

        /*
         * Search the frame phase and scrambler offset FULLY at a handful of
         * coarse carriers, rather than coarsely across a fine carrier grid.
         *
         * The previous arrangement stepped the scrambler offset by 8, so 155
         * of the 160 alignments were never tested. On a real capture whose
         * alignment is +5 it settled on 1574 Hz at coherence 0.309 while the
         * true carrier, 1800 Hz, scores 0.563 — the peak was invisible to the
         * search. Reference bursts hide the fault because their alignments
         * happen to be found anyway. Coherence is sharp in the offset, so the
         * offset grid must be exhaustive; the carrier grid can be coarse
         * because coherence degrades gently with a small carrier error.
         */
        for (c = MS110_CARRIER_HZ - 200.0; c <= MS110_CARRIER_HZ + 200.5; c += 50.0)
            TRY_FULL(c, 0);
        for (c = cbest - 40.0; c <= cbest + 40.5; c += 10.0) TRY_FULL(c, pbest);
        if (timing_search) { for (ph = 0; ph < sps; ph++) TRY_FULL(cbest, ph); }
        for (c = cbest - 8.0; c <= cbest + 8.5; c += 2.0) TRY_FULL(c, pbest);
        #undef TRY

        free(tu);
        carrier = cbest;
        timing  = pbest;
        printf("  carrier %.1f Hz (%+.1f), symbol timing %d/%d, coherence %.3f\n",
               carrier, carrier - MS110_CARRIER_HZ, timing, sps, sbest);
    }

    nsym = ms110_to_symbols2(iq + timing, n - (size_t)timing, carrier, fs, sps,
                             even, odd, n / (size_t)sps + 2);
    printf("  %zu symbols\n", nsym);
    /* One interleaver block is the real minimum: the D1/D2 probe blocks that
     * carry the rate appear once per block — 1440 symbols short, 11520 long. */
    if (nsym < 1400) {
        fprintf(stderr, "  too short: need at least one interleaver block "
                        "(1440 symbols short / 11520 long)\n");
        free(iq); free(even); free(odd); return 1;
    }

    /* Phase-only copy: the searches below care about angle, not amplitude. */
    u = malloc(nsym * sizeof *u);
    if (!u) { free(iq); free(even); free(odd); return 1; }
    phase_only(even, u, nsym);
    scrambler_cycle(W);

    /* --- steps 1 and 2, searched jointly over both frame shapes -------- */
    for (sh = 0; sh < sizeof shapes / sizeof *shapes; sh++) {
        int tp = 0, ta = 0;
        double v = shape_coherence(u, nsym, W, shapes[sh].len, shapes[sh].unk,
                                   0, 1, &tp, &ta);
        if (v > best_coh) {
            best_coh = v; best_ps = tp; best_al = ta;
            frame_len = shapes[sh].len; unk = shapes[sh].unk;
        }
    }
    (void)ps; (void)al;
    printf("  frame %d unknown + %d known, phase %d, scrambler +%d, coherence %.3f\n",
           unk, frame_len - unk, best_ps, best_al, best_coh);
    /* 0.45 admitted a 0.56 non-lock on a real signal whose frame phase and
     * scrambler offset differed in every window. A genuine lock measures
     * 0.97-0.99. */
    if (best_coh < 0.80) {
        printf("  NO PROBE STRUCTURE FOUND (coherence too low)\n");
        free(iq); free(even); free(odd); free(u); return 1;
    }

    /* --- step 3: the two frames per block that carry D1/D2 -------------- */
    {
        size_t nframes = nsym / (size_t)frame_len, f, first_pair = 0;
        double *coh = malloc(nframes * sizeof *coh);
        int found = 0, spacing = 0;
        size_t prev_pair = 0;
        if (!coh) { free(iq); free(even); free(odd); free(u); return 1; }
        for (f = 0; f < nframes; f++) {
            ms110_cpx acc = 0.0 + 0.0 * I;
            int j;
            for (j = 0; j < frame_len - unk; j++) {
                size_t idx = f * (size_t)frame_len + (size_t)best_ps + (size_t)j;
                if (idx >= nsym) break;
                acc += u[idx] * conj(W[(idx + (size_t)best_al) % MS110_SCRAMBLER_RESET]);
            }
            coh[f] = cabs(acc) / (double)(frame_len - unk);
        }
        for (f = 0; f + 1 < nframes; f++) {
            if (coh[f] >= 0.5 || coh[f + 1] >= 0.5) continue;
            {   /* correlate each against the eight Table XIII patterns */
                int cand, bestc[2] = { 0, 0 }, w;
                for (w = 0; w < 2; w++) {
                    double bs = -1e300;
                    for (cand = 0; cand < 8; cand++) {
                        ms110_cpx acc = 0.0 + 0.0 * I;
                        int j;
                        for (j = 0; j < 16; j++) {
                            size_t idx = (f + (size_t)w) * (size_t)frame_len
                                       + (size_t)best_ps + (size_t)j;
                            double ph;
                            if (idx >= nsym) break;
                            ph = (double)ms110_sync_pattern[cand][j] * M_PI / 4.0;
                            acc += u[idx] * conj(W[(idx + (size_t)best_al) % MS110_SCRAMBLER_RESET])
                                 * conj(cos(ph) + sin(ph) * I);
                        }
                        if (cabs(acc) > bs) { bs = cabs(acc); bestc[w] = cand; }
                    }
                }
                if (!found) { d1 = bestc[0]; d2 = bestc[1]; first_pair = f;
                              d1d2_frame = f; found = 1; }
                else if (spacing == 0) spacing = (int)(f - prev_pair);
                prev_pair = f;
            }
            f++;
        }
        free(coh);
        if (!found) {
            printf("  no D1/D2 probe blocks seen — need a longer capture "
                   "(one per interleaver block: 0.6 s short, 4.8 s long)\n");
            free(iq); free(even); free(odd); free(u); return 1;
        }
        printf("  D1/D2 = %d/%d from frame %zu", d1, d2, first_pair);
        if (spacing) printf(", pairs every %d frames", spacing);
        printf("\n");
        /*
         * D1/D2 probe blocks occur ONCE PER INTERLEAVER BLOCK — 36 frames at
         * short interleave, 288 at long. Anything else means the
         * low-coherence detector is firing on noise rather than on the two
         * blocks that carry Walsh patterns. Seen on a real signal: "pairs
         * every 2 frames", with a different frame phase in every window.
         */
        if (spacing && spacing != 36 && spacing != 288) {
            printf("  REJECTED: D1/D2 pairs every %d frames, expected 36 (short) "
                   "or 288 (long) — this is noise, not probe structure\n", spacing);
            free(iq); free(even); free(odd); free(u); return 1;
        }
    }

    {
        ms110_rate_t rate; ms110_interleave_t il; int dv = 0;
        int fpb, ok = 0;
        long start;
        if (ms110_rate_for(d1, d2, &rate, &il, &dv) != 0) {
            printf("  D1/D2 %d/%d is not an assigned Table XI code\n", d1, d2);
            free(iq); free(even); free(odd); free(u); return 1;
        }
        if (force_rate) {
            /* Probes are BPSK at EVERY rate (Table XIII uses tribits 0 and 4
             * only), so they decode perfectly even when the assumed rate is
             * wrong — and a wrong rate then ruins the data alone. Overriding
             * the rate tests exactly that. */
            rate = (ms110_rate_t)force_rate;
            printf("  [rate forced to %d bps]\n", force_rate);
        }
        if (force_il) {
            il = !strcmp(force_il, "long")  ? MS110_INTERLEAVE_LONG :
                 !strcmp(force_il, "zero")  ? MS110_INTERLEAVE_ZERO :
                                              MS110_INTERLEAVE_SHORT;
            printf("  [interleave forced to %s]\n", force_il);
        }
        /*
         * Table XV ties the rate to the frame shape: 32+16 at 2400/4800,
         * 20+20 at 150-1200. A D1/D2 that disagrees with the frame shape the
         * probe search measured cannot both be right.
         */
        {
            ms110_frame_shape_t want = ms110_frame_shape(rate);
            if (want.unknown != unk || want.unknown + want.known != frame_len) {
                printf("  REJECTED: D1/D2 %d/%d says %d bps (frame %d+%d) but the "
                       "probe search measured %d+%d — inconsistent\n",
                       d1, d2, (int)rate, want.unknown, want.known,
                       unk, frame_len - unk);
                free(iq); free(even); free(odd); free(u); return 1;
            }
        }
        printf("  -> %d bps %s%s\n", (int)rate,
               il == MS110_INTERLEAVE_LONG ? "long" : "short",
               dv ? " (digital voice)" : "");
        if (!equalize) { free(iq); free(even); free(odd); free(u); return 0; }

        /*
         * Decode from the next INTERLEAVER BLOCK boundary. The D1/D2 probes sit
         * in the last two frames of a block, so the block after them starts at
         * the frame following the D2 frame. The back end resets the data
         * scrambler at its own index 0, so that start must also be a scrambler
         * reset — advance whole frames until it is. Both conditions are
         * satisfiable together because the transmitter satisfies them.
         */
        fpb = ms110_block_symbols(il) / frame_len;
        start = (long)(d1d2_frame + 2) * frame_len + best_ps - unk;
        while (start < 0) start += frame_len;
        {
            int guard = 0;
            while (((start + best_al) % MS110_SCRAMBLER_RESET) != 0 && guard++ < 400)
                start += frame_len;
            ok = (((start + best_al) % MS110_SCRAMBLER_RESET) == 0);
        }
        if (!ok || (size_t)start >= nsym) {
            printf("  could not align a block boundary to a scrambler reset\n");
            free(iq); free(even); free(odd); free(u); return 1;
        }
        printf("  block boundary at symbol %ld (%.2f s in), %zu symbols to decode\n",
               start, (double)start / MS110_SYMBOL_RATE, nsym - (size_t)start);

        {
            size_t len = nsym - (size_t)start, i2;
            int8_t  *map = malloc(len);
            uint8_t *scr = malloc(len), *tri = malloc(len), *bytes = malloc(len + 8);
            ms110_eq_cfg_t cfg;
            int eom = 0, fz = 0, fl = 0;
            double ber = -1.0;
            long nb;
            if (!map || !scr || !tri || !bytes) {
                free(map); free(scr); free(tri); free(bytes);
                free(iq); free(even); free(odd); free(u); return 1;
            }
            ms110_data_scrambler_seq(0, scr, len);
            memset(map, -1, len);
            for (i2 = 0; i2 + (size_t)frame_len <= len; i2 += (size_t)frame_len) {
                int fno = (int)(i2 / (size_t)frame_len), pib = fno % fpb, j2;
                for (j2 = unk; j2 < frame_len; j2++) {
                    size_t pos = i2 + (size_t)j2;
                    int pi2 = j2 - unk, probe = 0;
                    if (pib == fpb - 2 && pi2 < 16) probe = ms110_sync_pattern[d1][pi2];
                    else if (pib == fpb - 1 && pi2 < 16) probe = ms110_sync_pattern[d2][pi2];
                    map[pos] = (int8_t)((probe + scr[pos]) % 8);
                }
            }
            ms110_eq_get_default(&cfg);
            cfg.constel_order = 1 << ms110_bits_per_symbol(rate);
            ms110_equalize_cfg(even + start, odd + start, len, map, scr, &cfg, tri, NULL, NULL);
            nb = ms110_backend(tri, len, 0, rate, il, bytes, len + 8,
                               &eom, &fz, &fl, &ber);
            printf("  DECODE: %ld bytes%s", nb, eom ? " (EOM)" : " (no EOM)");
            if (eom) printf("  flush %d/%d zeros", fz, fl);
            if (ber >= 0) printf("  re-encode BER %.4f", ber);
            printf("\n");
            if (ber >= 0)
                printf("          (0.00 = clean decode, ~0.126 = indistinguishable "
                       "from noise)\n");
            if (nb > 0) {
                long m2 = nb < 48 ? nb : 48, q;
                printf("          first bytes: ");
                for (q = 0; q < m2; q++) putchar((bytes[q] >= 32 && bytes[q] < 127)
                                                 ? bytes[q] : '.');
                printf("\n");
            }
            free(map); free(scr); free(tri); free(bytes);
        }
    }

    free(iq); free(even); free(odd); free(u);
    return 0;
}
