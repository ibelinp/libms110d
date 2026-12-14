/*
 * chansim — Watterson HF channel simulator, shared by the benches.
 * Copyright (c) 2026 Pieter Ibelings. SPDX-License-Identifier: MIT
 *
 * ITU-R F.1487 / MIL-STD-188-110D Appendix E, ported from the generator's
 * WattersonChannel.swift so numbers stay comparable to the baseline recorded
 * in the lab notes.
 *
 * Extracted from ms110chan.c when ms110xvi.c needed the same model. ONE copy
 * on purpose: two hand-maintained channel simulators that must agree is how a
 * Table XVI result quietly stops meaning anything.
 */

#ifndef MS110_CHANSIM_H
#define MS110_CHANSIM_H

#include "dsp.h"

typedef struct { uint64_t s; } sm64_t;
uint64_t sm64_next(sm64_t *r);
double   sm64_uniform(sm64_t *r);
double   sm64_gauss(sm64_t *r);

/* One propagation path. Table XVI's channels are two taps of EQUAL average
 * power ("two independent but equal average power Rayleigh paths"). */
typedef struct { double delay_sec, power_db, doppler_hz; } tap_t;

/* Unit-mean-power complex Rayleigh gain, Gaussian Doppler spectrum, given as
 * a 2-SIGMA bandwidth the way the standards state it. */
ms110_cpx *fading_sequence(size_t count, double fs, double spread_hz,
                           uint64_t seed);

int apply_channel(const ms110_cpx *x, size_t n, double fs,
                  const tap_t *taps, int ntaps, uint64_t seed,
                  ms110_cpx *out);

#endif
