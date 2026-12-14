/*
 * ms110tx — differential test of the C transmitter against the Swift
 * reference, via testfiles tribits files.
 * Copyright (c) 2026 Pieter Ibelings. SPDX-License-Identifier: MIT
 *
 * Each of those files is the exact transmitted tribit stream the verified
 * Swift reference produced for a known payload. Reproducing one symbol for
 * symbol exercises FEC, pair-repeat, the interleaver's load and fetch orders,
 * modified-Gray, symbol formation, Table XV framing, probe insertion, the
 * preamble and its countdown, and both scramblers -- all at once, and it
 * localises a failure to the first disagreeing symbol.
 *
 * That makes it a strong test of THE PORT and no test at all of the waveform:
 * the reference and this code are a matched pair. Rung 1 of the ladder in
 * ../../README.md. The waveform is proved elsewhere.
 *
 * The payload is the one the generator used.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "internal.h"

/* testfiles/reference.txt: "MS110 REFERENCE 0123456789 " repeated to 96
 * bytes, identical in every burst so the mode is the only variable. */
static const char *PAYLOAD_TEXT = "MS110 REFERENCE 0123456789 ";
#define PAYLOAD_BYTES 96

static size_t build_payload(uint8_t **out, size_t want)
{
    size_t len = strlen(PAYLOAD_TEXT), i;
    uint8_t *p = malloc(want);
    if (!p) return 0;
    for (i = 0; i < want; i++) p[i] = (uint8_t)PAYLOAD_TEXT[i % len];
    *out = p;
    return want;
}

static char *slurp(const char *path, size_t *n)
{
    FILE *f = fopen(path, "rb");
    char *b;
    long sz;
    if (!f) return NULL;
    fseek(f, 0, SEEK_END); sz = ftell(f); fseek(f, 0, SEEK_SET);
    if (sz < 0) { fclose(f); return NULL; }
    b = malloc((size_t)sz + 1);
    if (!b) { fclose(f); return NULL; }
    *n = fread(b, 1, (size_t)sz, f);
    b[*n] = 0;
    fclose(f);
    return b;
}

struct mode { const char *tag; ms110_rate_t rate; ms110_interleave_t il; int dv; };

static const struct mode MODES[] = {
    { "75S",   MS110_RATE_75,   MS110_INTERLEAVE_SHORT , 0 },
    { "75L",   MS110_RATE_75,   MS110_INTERLEAVE_LONG  , 0 },
    { "150S",  MS110_RATE_150,  MS110_INTERLEAVE_SHORT , 0 },
    { "150L",  MS110_RATE_150,  MS110_INTERLEAVE_LONG  , 0 },
    { "300S",  MS110_RATE_300,  MS110_INTERLEAVE_SHORT , 0 },
    { "300L",  MS110_RATE_300,  MS110_INTERLEAVE_LONG  , 0 },
    { "600S",  MS110_RATE_600,  MS110_INTERLEAVE_SHORT , 0 },
    { "600L",  MS110_RATE_600,  MS110_INTERLEAVE_LONG  , 0 },
    { "1200S", MS110_RATE_1200, MS110_INTERLEAVE_SHORT , 0 },
    { "1200L", MS110_RATE_1200, MS110_INTERLEAVE_LONG  , 0 },
    { "2400S", MS110_RATE_2400, MS110_INTERLEAVE_SHORT , 0 },
    { "2400L", MS110_RATE_2400, MS110_INTERLEAVE_LONG  , 0 },
    { "4800S", MS110_RATE_4800, MS110_INTERLEAVE_SHORT , 0 },
    { "4800Z", MS110_RATE_4800, MS110_INTERLEAVE_ZERO  , 0 },
    /* Same on-air waveform as 2400S; only Table XI's announcement differs
     * (7,7 instead of 6,4). A receiver must accept both, and a real off-air
     * recording uses it -- so the transmitter has to be able to send it. */
    { "2400S_DIGIVX", MS110_RATE_2400, MS110_INTERLEAVE_SHORT, 1 }
};

int main(int argc, char **argv)
{
    const char *dir = (argc > 1) ? argv[1] : "../../testfiles";
    size_t nbytes = (argc > 2) ? (size_t)atoi(argv[2]) : PAYLOAD_BYTES;
    size_t nmodes = sizeof MODES / sizeof MODES[0], m;
    int pass = 0, fail = 0, missing = 0;

    for (m = 0; m < nmodes; m++) {
        char path[512];
        char *ref;
        size_t nref = 0, nsym, i, lim;
        uint8_t *payload = NULL, *sym = NULL;
        ms110_tx_cfg_t cfg;
        long first_bad = -1;

        snprintf(path, sizeof path, "%s/ms110_ref_%s.tribits.txt",
                 dir, MODES[m].tag);
        ref = slurp(path, &nref);
        if (!ref) { printf("  %-12s SKIP (no %s)\n", MODES[m].tag, path); missing++; continue; }
        while (nref && (ref[nref-1] == '\n' || ref[nref-1] == '\r')) ref[--nref] = 0;

        if (!build_payload(&payload, nbytes)) { free(ref); return 2; }

        ms110_tx_cfg_init(&cfg);
        cfg.rate = MODES[m].rate;
        cfg.interleave = MODES[m].il;
        cfg.digital_voice = MODES[m].dv;
        nsym = ms110_tx_symbols(payload, nbytes, &cfg, &sym);

        if (!nsym) {
            printf("  %-12s FAIL: transmitter returned nothing\n", MODES[m].tag);
            fail++;
            free(ref); free(payload);
            continue;
        }

        /*
         * Compare over the reference length. The generator's burst length is
         * set by its own payload; ours must AGREE symbol for symbol as far as
         * the reference goes, and the first disagreement is what localises a
         * bug -- a wrong interleaver step shows up at the first block, a wrong
         * scrambler at symbol 0, a wrong probe at the first block boundary.
         */
        lim = (nsym < nref) ? nsym : nref;
        for (i = 0; i < lim; i++) {
            if (sym[i] != (uint8_t)(ref[i] - '0')) { first_bad = (long)i; break; }
        }

        if (first_bad < 0 && nsym == nref) {
            printf("  %-12s ok   %zu symbols, exact\n", MODES[m].tag, nsym);
            pass++;
        } else if (first_bad < 0) {
            printf("  %-12s LEN  agree over %zu, but ours %zu vs ref %zu\n",
                   MODES[m].tag, lim, nsym, nref);
            fail++;
        } else {
            int preamble = ms110_sync_segments(MODES[m].il) * 480;
            printf("  %-12s FAIL at symbol %ld (%s, offset %ld): ours %d ref %d\n",
                   MODES[m].tag, first_bad,
                   first_bad < preamble ? "preamble" : "data",
                   first_bad < preamble ? first_bad : first_bad - preamble,
                   sym[first_bad], ref[first_bad] - '0');
            fail++;
        }

        free(ref); free(payload); free(sym);
    }

    printf("\n  %d passed, %d failed, %d skipped\n", pass, fail, missing);
    if (missing && !pass && !fail) {
        printf("  (testfiles/ absent — nothing to compare against)\n");
        return 0;
    }
    return fail ? 1 : 0;
}
