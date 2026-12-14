/*
 * ms110gen — emit a reference burst (iq.wav + tribits.txt) from the C
 * transmitter, so ms110chan can truth-score modes the generator's File 1 set
 * does not cover. Built for lab note 2x, where the missing input was a LONG
 * interleave burst: every clean reference burst is short/zero except the
 * 23040-symbol ones, and none is long enough to expose per-burst equalizer
 * choices over 14 s of fading.
 *
 * Rung note: this makes ms110chan a fully self-generated loop (our TX, our
 * channel, our RX). That is rung 1 and fine for DIAGNOSIS — the symbol streams
 * it emits are still differential-checked against testfiles when the mode
 * overlaps.
 *
 * Usage: ms110gen <rate> <S|L|Z> <seconds-of-payload> <out-prefix>
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "dsp.h"

static int wav16(const char *path, const float *iq, size_t n, int hz)
{
    FILE *f = fopen(path, "wb");
    uint32_t u32; uint16_t u16;
    size_t i;
    if (!f) return -1;
#define W32(v) do { u32 = (uint32_t)(v); fwrite(&u32, 4, 1, f); } while (0)
#define W16(v) do { u16 = (uint16_t)(v); fwrite(&u16, 2, 1, f); } while (0)
    fwrite("RIFF", 1, 4, f); W32(36 + n * 4); fwrite("WAVE", 1, 4, f);
    fwrite("fmt ", 1, 4, f); W32(16); W16(1); W16(2);
    W32(hz); W32((uint32_t)hz * 4); W16(4); W16(16);
    fwrite("data", 1, 4, f); W32(n * 4);
    for (i = 0; i < 2 * n; i++) {
        double v = iq[i] * 32767.0;
        int16_t s = (int16_t)(v > 32767 ? 32767 : v < -32768 ? -32768 : v);
        fwrite(&s, 2, 1, f);
    }
    fclose(f);
    return 0;
}

int main(int argc, char **argv)
{
    ms110_tx_cfg_t cfg;
    uint8_t *payload, *sym = NULL;
    float *iq = NULL;
    size_t nbytes, nsym, nsamp, i;
    char path[512];
    FILE *f;
    int rate;

    if (argc < 5) { fprintf(stderr, "usage: %s rate S|L|Z seconds prefix\n", argv[0]); return 2; }
    rate = atoi(argv[1]);

    ms110_tx_cfg_init(&cfg);
    if (getenv("MS110_TX_NARROW")) ms110_tx_cfg_narrow(&cfg);   /* A/B the narrow TX filter */
    switch (rate) {
    case 4800: cfg.rate = MS110_RATE_4800; break;
    case 2400: cfg.rate = MS110_RATE_2400; break;
    case 1200: cfg.rate = MS110_RATE_1200; break;
    case 600:  cfg.rate = MS110_RATE_600;  break;
    case 300:  cfg.rate = MS110_RATE_300;  break;
    case 150:  cfg.rate = MS110_RATE_150;  break;
    case 75:   cfg.rate = MS110_RATE_75;   break;
    default: fprintf(stderr, "bad rate\n"); return 2;
    }
    cfg.interleave = (argv[2][0] == 'L') ? MS110_INTERLEAVE_LONG
                   : (argv[2][0] == 'Z') ? MS110_INTERLEAVE_ZERO
                                         : MS110_INTERLEAVE_SHORT;
    cfg.ramp_ms = 0.0;

    nbytes = (size_t)(atof(argv[3]) * rate / 8.0);
    if (nbytes < 32) nbytes = 32;
    payload = malloc(nbytes);
    if (!payload) return 1;
    /* The generator's reference text, repeated — ms110chan's payload check is
     * hard-coded to it, and a counter payload made every decode read
     * "payload BAD" regardless of correctness. An afternoon nearly went to a
     * backend hunt over that. */
    {
        const char *t = "MS110 REFERENCE 0123456789 ";
        size_t tl = strlen(t);
        for (i = 0; i < nbytes; i++) payload[i] = (uint8_t)t[i % tl];
    }

    nsym = ms110_tx_symbols(payload, nbytes, &cfg, &sym);
    if (!nsym) { fprintf(stderr, "tx failed\n"); return 1; }
    nsamp = ms110_tx_modulate(sym, nsym, &cfg, &iq, NULL);
    if (!nsamp) { fprintf(stderr, "modulate failed\n"); return 1; }

    snprintf(path, sizeof path, "%s.iq.wav", argv[4]);
    if (wav16(path, iq, nsamp, (int)cfg.sample_rate_hz)) { perror(path); return 1; }
    snprintf(path, sizeof path, "%s.tribits.txt", argv[4]);
    f = fopen(path, "w");
    if (!f) { perror(path); return 1; }
    for (i = 0; i < nsym; i++) fputc('0' + sym[i], f);
    fclose(f);

    printf("%s: %d bps %c, %zu bytes, %zu symbols (%.1f s), %zu samples\n",
           argv[4], rate, argv[2][0], nbytes, nsym,
           (double)nsym / 2400.0, nsamp);
    free(payload); free(sym); free(iq);
    return 0;
}
