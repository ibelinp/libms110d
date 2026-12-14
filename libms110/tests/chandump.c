/*
 * chandump — emit a raw fading-tap gain sequence for Appendix E.7 validation.
 * Copyright (c) 2026 Pieter Ibelings. SPDX-License-Identifier: MIT
 *
 * MIL-STD-188-110D E.7.4: "The Doppler spectrum can be evaluated by inputting
 * a tone into the channel simulator" and comparing the measured fading
 * spectrum against the ideal Gaussian, with the deviation reported at the
 * -20 dB and -30 dB points from the centre gain. Injecting a tone through one
 * fading tap IS the tap-gain sequence, so this dumps that sequence directly
 * and the analysis happens offline.
 *
 * This exists because every Table XVI PASS stands on chansim.c, which is
 * self-built (ported from the generator's WattersonChannel.swift — shared
 * ancestry, so cross-checking the two would catch transcription but not
 * concept). E.7 is the standard's own, implementation-independent yardstick.
 *
 * Usage: chandump <2sigma-BW-Hz> <seconds> <fs> [seed] > gains.txt
 * Output: one "re im" pair per line at fs.
 */

#include <stdio.h>
#include <stdlib.h>

#include "chansim.h"

int main(int argc, char **argv)
{
    double bw, secs, fs;
    uint64_t seed = 12345;
    size_t n, i;
    ms110_cpx *g;

    if (argc < 4) {
        fprintf(stderr, "usage: %s bw_hz seconds fs [seed]\n", argv[0]);
        return 2;
    }
    bw = atof(argv[1]);
    secs = atof(argv[2]);
    fs = atof(argv[3]);
    if (argc > 4) seed = (uint64_t)atoll(argv[4]);

    n = (size_t)(secs * fs);
    g = fading_sequence(n, fs, bw, seed);
    if (!g) return 1;
    for (i = 0; i < n; i++)
        printf("%.10e %.10e\n", creal(g[i]), cimag(g[i]));
    free(g);
    return 0;
}
