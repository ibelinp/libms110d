/*
 * libms110 self-test — the constants, gated.
 * Copyright (c) 2026 Pieter Ibelings. SPDX-License-Identifier: MIT
 *
 * These are the tables a port gets wrong silently. Every check here is
 * either a PUBLISHED value from the standard or a structural invariant that
 * a transcription slip would break. None of them requires the DSP to exist,
 * which is the point: the bench comes before the demodulator.
 *
 * What this file deliberately does NOT do is check the library against
 * itself. See the lab notes for the conformance ladder; self-consistency
 * is rung 1 and proves nothing.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "internal.h"

static int fails = 0;

static void check(int ok, const char *what)
{
    printf(ok ? "  ok   %s\n" : "  FAIL %s\n", what);
    if (!ok) fails++;
}

int main(void)
{
    printf("libms110 %s — constant conformance\n\n", ms110_version());

    /* -------- Table XII: the standard's own worked example --------------
     * The table's rows contradict its prose; the worked example decides.
     */
    printf("Table XII countdown symbols (published example)\n");
    {
        int c1, c2, c3;
        ms110_count_symbols(23, &c1, &c2, &c3);
        check(c1 == 5 && c2 == 5 && c3 == 7,
              "count 23 (010111) -> C1,C2,C3 = 5,5,7");
    }

    /* -------- Table XI: all 14 assigned codes, both directions ---------- */
    printf("\nTable XI signalling space\n");
    {
        static const ms110_rate_t rates[7] = {
            MS110_RATE_75, MS110_RATE_150, MS110_RATE_300, MS110_RATE_600,
            MS110_RATE_1200, MS110_RATE_2400, MS110_RATE_4800
        };
        int i, s, n = 0, all = 1;
        for (i = 0; i < 7; i++) {
            for (s = 0; s < 2; s++) {
                ms110_interleave_t il = s ? MS110_INTERLEAVE_LONG : MS110_INTERLEAVE_SHORT;
                ms110_rate_t back; ms110_interleave_t bil; int dv, d1, d2;
                if (rates[i] == MS110_RATE_4800 && il == MS110_INTERLEAVE_LONG)
                    continue;                       /* reserved */
                ms110_d1d2(rates[i], il, &d1, &d2);
                if (ms110_rate_for(d1, d2, &back, &bil, &dv) != 0 ||
                    back != rates[i] || bil != il) all = 0;
                n++;
            }
        }
        check(all && n == 13, "13 rate/interleave codes round-trip");

        ms110_rate_t r; ms110_interleave_t il; int dv;
        check(ms110_rate_for(7, 7, &r, &il, &dv) == 0 &&
              r == MS110_RATE_2400 && dv == 1,
              "(7,7) = 2400 bps digital voice — same waveform, 14th code");
        check(ms110_rate_for(0, 0, &r, &il, &dv) != 0,
              "unassigned code rejected (do not synchronise)");
    }

    /* -------- Data scrambler: Figure 6 ---------------------------------- */
    printf("\nData scrambler (Figure 6, confirmed against 110A)\n");
    {
        ms110_scrambler_t s; unsigned period = 0, i; uint16_t start;
        int hit_zero = 0;
        ms110_scrambler_reset(&s); start = s.reg;
        for (i = 1; i <= 5000; i++) {
            ms110_scrambler_step(&s);
            if (s.reg == 0) hit_zero = 1;
            if (s.reg == start) { period = i; break; }
        }
        check(period == 4095, "LFSR is maximal length (period 4095)");
        check(!hit_zero, "register never enters the all-zero lock state");

        /* The "160 symbols" in the spec is the mandated RESET, not the
         * LFSR cycle — asserting a natural 160 would fail correct code. */
        uint8_t a[160], b[160];
        ms110_scrambler_reset(&s);
        for (i = 0; i < 160; i++) a[i] = ms110_scrambler_next(&s);
        ms110_scrambler_reset(&s);
        for (i = 0; i < 160; i++) b[i] = ms110_scrambler_next(&s);
        check(memcmp(a, b, 160) == 0, "output repeats over the 160-symbol reset");
        int in_range = 1;
        for (i = 0; i < 160; i++) if (a[i] > 7) in_range = 0;
        check(in_range, "all scrambler outputs are tribits 0..7");
    }

    /* -------- Sync scrambler + Walsh tables ----------------------------- */
    printf("\nTables XIII / X and the sync scrambler\n");
    {
        int i, j, ok = 1;
        for (i = 0; i < 8; i++)
            for (j = 0; j < 32; j++)
                if (ms110_sync_pattern[i][j] != 0 && ms110_sync_pattern[i][j] != 4) ok = 0;
        check(ok, "Table XIII patterns are BPSK (tribits 0 and 4 only)");

        ok = 1;
        for (i = 0; i < 8; i++)
            for (j = i + 1; j < 8; j++)
                if (memcmp(ms110_sync_pattern[i], ms110_sync_pattern[j], 32) == 0) ok = 0;
        check(ok, "the 8 Table XIII patterns are distinct");

        check(ms110_sync_scramble[0] == 7 && ms110_sync_scramble[31] == 6,
              "sync scrambler starts 7 and ends 6 (period 32)");

        int seen[8]; memset(seen, 0, sizeof seen);
        for (i = 0; i < 8; i++) seen[ms110_mgd3[i]] = 1;
        ok = 1; for (i = 0; i < 8; i++) if (!seen[i]) ok = 0;
        check(ok, "Table VIII modified-Gray is a permutation of 0..7");
        memset(seen, 0, sizeof seen);
        for (i = 0; i < 4; i++) seen[ms110_mgd2[i]] = 1;
        ok = 1; for (i = 0; i < 4; i++) if (!seen[i]) ok = 0;
        check(ok, "Table IX modified-Gray is a permutation of 0..3");
    }

    /* -------- Interleaver: bijection, and the PUBLISHED block length ----
     * The strongest structural check available without the DSP: matrix
     * dimensions, bits-per-symbol and frame shape must ALL be right at once
     * for the transmitted block to come out at the published 1440/11520.
     */
    printf("\nTable VI interleaver and published block lengths\n");
    {
        static const ms110_rate_t rates[6] = {
            MS110_RATE_75, MS110_RATE_150, MS110_RATE_300,
            MS110_RATE_600, MS110_RATE_1200, MS110_RATE_2400
        };
        int i, s;
        for (i = 0; i < 6; i++) {
            for (s = 0; s < 2; s++) {
                ms110_interleave_t il = s ? MS110_INTERLEAVE_LONG : MS110_INTERLEAVE_SHORT;
                ms110_interleaver_t iv;
                ms110_interleaver_init(&iv, rates[i], il);
                int size = iv.rows * iv.cols, k, ok = 1;
                int *ord = malloc((size_t)size * sizeof(int));
                char *hit = calloc((size_t)size, 1);
                char label[96];

                ms110_interleaver_load_order(&iv, ord);
                for (k = 0; k < size; k++) { if (hit[ord[k]]) ok = 0; hit[ord[k]] = 1; }
                for (k = 0; k < size; k++) if (!hit[k]) ok = 0;
                memset(hit, 0, (size_t)size);
                ms110_interleaver_fetch_order(&iv, ord);
                for (k = 0; k < size; k++) { if (hit[ord[k]]) ok = 0; hit[ord[k]] = 1; }
                for (k = 0; k < size; k++) if (!hit[k]) ok = 0;

                sprintf(label, "%4d bps %-5s %2dx%-3d load+fetch are bijections",
                        (int)rates[i], s ? "long" : "short", iv.rows, iv.cols);
                check(ok, label);

                /* Block length: coded bits -> channel symbols -> frames. */
                int chan = size / ms110_bits_per_symbol(rates[i]);
                ms110_frame_shape_t f = ms110_frame_shape(rates[i]);
                int tx = (rates[i] == MS110_RATE_75)
                       ? chan * 32
                       : chan / f.unknown * (f.unknown + f.known);
                sprintf(label, "%4d bps %-5s -> %5d transmitted symbols (published %d)",
                        (int)rates[i], s ? "long" : "short", tx, ms110_block_symbols(il));
                check(tx == ms110_block_symbols(il), label);

                free(ord); free(hit);
            }
        }
    }

    /* -------- Sync preamble length -------------------------------------- */
    printf("\nSync preamble length (15 channel symbols x 32 tribits per segment)\n");
    check(ms110_sync_segments(MS110_INTERLEAVE_SHORT) * 15 * 32 == 1440,
          "short/zero: 3 segments = 1440 symbols = 0.60 s");
    check(ms110_sync_segments(MS110_INTERLEAVE_LONG) * 15 * 32 == 11520,
          "long: 24 segments = 11520 symbols = 4.80 s");

    printf("\n%s\n", fails ? "FAILURES" : "ALL PASS");
    return fails ? 1 : 0;
}
