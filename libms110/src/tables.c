/*
 * libms110 — the verified constant tables.
 * Copyright (c) 2026 Pieter Ibelings. SPDX-License-Identifier: MIT
 *
 * See internal.h for the provenance of each constant. This file is
 * deliberately data-heavy and logic-light: it is the part a port gets wrong.
 */

#include "internal.h"

/* ---------------------------------------------------------------- shapes */

ms110_frame_shape_t ms110_frame_shape(ms110_rate_t r)
{
    ms110_frame_shape_t f;
    switch (r) {
    case MS110_RATE_4800:
    case MS110_RATE_2400: f.unknown = 32; f.known = 16; break;
    case MS110_RATE_75:   f.unknown = 32; f.known = 0;  break;  /* Walsh, no probes */
    default:              f.unknown = 20; f.known = 20; break;
    }
    return f;
}

int ms110_bits_per_symbol(ms110_rate_t r)
{
    switch (r) {
    case MS110_RATE_4800:
    case MS110_RATE_2400: return 3;
    case MS110_RATE_1200: return 2;
    case MS110_RATE_75:   return 2;
    default:              return 1;
    }
}

int ms110_block_symbols(ms110_interleave_t il)
{
    return (il == MS110_INTERLEAVE_LONG) ? 11520 : 1440;
}

int ms110_sync_segments(ms110_interleave_t il)
{
    return (il == MS110_INTERLEAVE_LONG) ? 24 : 3;
}

/* ------------------------------------------------------------- Table XI */

void ms110_d1d2(ms110_rate_t r, ms110_interleave_t il, int *d1, int *d2)
{
    int lng = (il == MS110_INTERLEAVE_LONG);
    int a = 0, b = 0;
    switch (r) {
    case MS110_RATE_4800: a = 7; b = 6; break;              /* long reserved */
    case MS110_RATE_2400: a = lng ? 4 : 6; b = 4; break;
    case MS110_RATE_1200: a = lng ? 4 : 6; b = 5; break;
    case MS110_RATE_600:  a = lng ? 4 : 6; b = 6; break;
    case MS110_RATE_300:  a = lng ? 4 : 6; b = 7; break;
    case MS110_RATE_150:  a = lng ? 5 : 7; b = 4; break;
    case MS110_RATE_75:   a = lng ? 5 : 7; b = 5; break;
    }
    if (d1) *d1 = a;
    if (d2) *d2 = b;
}

/*
 * Table XI with the 2400 bps DIGITAL VOICE announcement (7,7) instead of the
 * data code (6,4). IDENTICAL on-air waveform -- only the announcement differs
 * -- but a receiver must accept both, and a real off-air recording in
 * recordings/ uses it. Ignored at every other rate and on long interleave.
 */
void ms110_d1d2_dv(ms110_rate_t r, ms110_interleave_t il, int digital_voice,
                   int *d1, int *d2)
{
    if (digital_voice && r == MS110_RATE_2400 &&
        il != MS110_INTERLEAVE_LONG) {
        if (d1) *d1 = 7;
        if (d2) *d2 = 7;
        return;
    }
    ms110_d1d2(r, il, d1, d2);
}

int ms110_rate_for(int d1, int d2, ms110_rate_t *r, ms110_interleave_t *il,
                   int *digital_voice)
{
    ms110_rate_t rr; ms110_interleave_t ii; int dv = 0;
    if      (d1 == 7 && d2 == 6) { rr = MS110_RATE_4800; ii = MS110_INTERLEAVE_SHORT; }
    else if (d1 == 7 && d2 == 7) { rr = MS110_RATE_2400; ii = MS110_INTERLEAVE_SHORT; dv = 1; }
    else if (d1 == 6 && d2 == 4) { rr = MS110_RATE_2400; ii = MS110_INTERLEAVE_SHORT; }
    else if (d1 == 6 && d2 == 5) { rr = MS110_RATE_1200; ii = MS110_INTERLEAVE_SHORT; }
    else if (d1 == 6 && d2 == 6) { rr = MS110_RATE_600;  ii = MS110_INTERLEAVE_SHORT; }
    else if (d1 == 6 && d2 == 7) { rr = MS110_RATE_300;  ii = MS110_INTERLEAVE_SHORT; }
    else if (d1 == 7 && d2 == 4) { rr = MS110_RATE_150;  ii = MS110_INTERLEAVE_SHORT; }
    else if (d1 == 7 && d2 == 5) { rr = MS110_RATE_75;   ii = MS110_INTERLEAVE_SHORT; }
    else if (d1 == 4 && d2 == 4) { rr = MS110_RATE_2400; ii = MS110_INTERLEAVE_LONG; }
    else if (d1 == 4 && d2 == 5) { rr = MS110_RATE_1200; ii = MS110_INTERLEAVE_LONG; }
    else if (d1 == 4 && d2 == 6) { rr = MS110_RATE_600;  ii = MS110_INTERLEAVE_LONG; }
    else if (d1 == 4 && d2 == 7) { rr = MS110_RATE_300;  ii = MS110_INTERLEAVE_LONG; }
    else if (d1 == 5 && d2 == 4) { rr = MS110_RATE_150;  ii = MS110_INTERLEAVE_LONG; }
    else if (d1 == 5 && d2 == 5) { rr = MS110_RATE_75;   ii = MS110_INTERLEAVE_LONG; }
    else return -1;                       /* unassigned: do not synchronise */
    if (r) *r = rr;
    if (il) *il = ii;
    if (digital_voice) *digital_voice = dv;
    return 0;
}

/* ------------------------------------------------------------ Table XII */

int ms110_count_symbol(int two_bits) { return 4 + (two_bits & 3); }

void ms110_count_symbols(int count, int *c1, int *c2, int *c3)
{
    int c = count & 0x3F;
    if (c1) *c1 = ms110_count_symbol((c >> 4) & 3);
    if (c2) *c2 = ms110_count_symbol((c >> 2) & 3);
    if (c3) *c3 = ms110_count_symbol(c & 3);
}

/* --------------------------------------------- Tables XIII and X (Walsh) */

#define R4(a,b,c,d,e,f,g,h) a,b,c,d,e,f,g,h, a,b,c,d,e,f,g,h, \
                            a,b,c,d,e,f,g,h, a,b,c,d,e,f,g,h
#define R8(a,b,c,d)         a,b,c,d, a,b,c,d, a,b,c,d, a,b,c,d, \
                            a,b,c,d, a,b,c,d, a,b,c,d, a,b,c,d

const uint8_t ms110_sync_pattern[8][32] = {
    { R4(0,0,0,0,0,0,0,0) },   /* 000 */
    { R4(0,4,0,4,0,4,0,4) },   /* 001 */
    { R4(0,0,4,4,0,0,4,4) },   /* 010 */
    { R4(0,4,4,0,0,4,4,0) },   /* 011 */
    { R4(0,0,0,0,4,4,4,4) },   /* 100 */
    { R4(0,4,0,4,4,0,4,0) },   /* 101 */
    { R4(0,0,4,4,4,4,0,0) },   /* 110 */
    { R4(0,4,4,0,4,0,0,4) }    /* 111 */
};

const uint8_t ms110_w75_normal[4][32] = {
    { R8(0,0,0,0) }, { R8(0,4,0,4) }, { R8(0,0,4,4) }, { R8(0,4,4,0) }
};

const uint8_t ms110_w75_except[4][32] = {
    { R4(0,0,0,0,4,4,4,4) }, { R4(0,4,0,4,4,0,4,0) },
    { R4(0,0,4,4,4,4,0,0) }, { R4(0,4,4,0,4,0,0,4) }
};

const uint8_t ms110_sync_scramble[32] = {
    7,4,3,0,5,1,5,0,2,2,1,1,5,7,4,3,5,0,2,6,2,1,6,2,0,0,5,0,5,2,6,6
};

const uint8_t ms110_mgd3[8] = { 0,1,3,2,7,6,4,5 };
const uint8_t ms110_mgd2[4] = { 0,1,3,2 };

/* -------------------------------------------------------- data scrambler */

void ms110_scrambler_reset(ms110_scrambler_t *s) { s->reg = MS110_SCRAMBLER_INIT; }

void ms110_scrambler_step(ms110_scrambler_t *s)
{
    uint16_t fb = (uint16_t)((s->reg >> 11) & 1u);
    s->reg = (uint16_t)((s->reg << 1) & 0x0FFFu);
    if (fb) s->reg ^= MS110_SCRAMBLER_POLY;
}

uint8_t ms110_scrambler_next(ms110_scrambler_t *s)
{
    int i;
    for (i = 0; i < 8; i++) ms110_scrambler_step(s);
    return (uint8_t)(s->reg & 7u);
}

/* ---------------------------------------------------------- interleaver */

void ms110_interleaver_init(ms110_interleaver_t *il, ms110_rate_t r,
                            ms110_interleave_t setting)
{
    int lng = (setting == MS110_INTERLEAVE_LONG);
    switch (r) {
    case MS110_RATE_2400: il->rows = 40; il->cols = lng ? 576 : 72; break;
    case MS110_RATE_1200: il->rows = 40; il->cols = lng ? 288 : 36; break;
    case MS110_RATE_600:
    case MS110_RATE_300:
    case MS110_RATE_150:  il->rows = 40; il->cols = lng ? 144 : 18; break;
    case MS110_RATE_75:   il->rows = lng ? 20 : 10; il->cols = lng ? 36 : 9; break;
    case MS110_RATE_4800: il->rows = 1;  il->cols = 1; break;   /* bypassed */
    }
    il->load_step = (r == MS110_RATE_75) ? 7 : 9;
    il->fetch_dec = (r == MS110_RATE_75) ? 7 : 17;
}

void ms110_interleaver_load_order(const ms110_interleaver_t *il, int *order)
{
    int c, k, row = 0, n = 0;
    for (c = 0; c < il->cols; c++)
        for (k = 0; k < il->rows; k++) {
            order[n++] = row * il->cols + c;
            row = (row + il->load_step) % il->rows;
        }
}

void ms110_interleaver_fetch_order(const ms110_interleaver_t *il, int *order)
{
    int n, size = il->rows * il->cols, row = 0, col = 0, col_at_row0 = 0;
    for (n = 0; n < size; n++) {
        order[n] = row * il->cols + col;
        if (row == il->rows - 1) {
            row = 0; col_at_row0 += 1; col = col_at_row0 % il->cols;
        } else {
            row += 1;
            col = ((col - il->fetch_dec) % il->cols + il->cols) % il->cols;
        }
    }
}

/* ------------------------------------------------------------------ FEC */

void ms110_coding(ms110_rate_t r, int *coded, int *repeat_pairs)
{
    int c = 1, rep = 1;
    switch (r) {
    case MS110_RATE_4800: c = 0; rep = 1; break;
    case MS110_RATE_300:  c = 1; rep = 2; break;
    case MS110_RATE_150:  c = 1; rep = 4; break;
    default:              c = 1; rep = 1; break;
    }
    if (coded) *coded = c;
    if (repeat_pairs) *repeat_pairs = rep;
}

void ms110_fec_step(int *reg, int bit, int *t1, int *t2)
{
    int r = ((*reg << 1) | (bit & 1)) & 0x7F;
    int p1 = r & MS110_FEC_G1, p2 = r & MS110_FEC_G2, a = 0, b = 0;
    while (p1) { a ^= p1 & 1; p1 >>= 1; }
    while (p2) { b ^= p2 & 1; p2 >>= 1; }
    *reg = r; *t1 = a; *t2 = b;
}
