/*
 * libms110 — MIL-STD-188-110 serial (single-tone) HF modem receiver:
 * real SSB audio or complex baseband in, decoded frames out.
 *
 * Copyright (c) 2026 Pieter Ibelings
 * SPDX-License-Identifier: MIT
 *
 * WHAT THIS IS
 *
 *   The demodulator half of a MIL-STD-188-110 serial-tone receiver: 8-PSK on
 *   an 1800 Hz carrier at a constant 2400 baud, all seven user rates from
 *   75 to 4800 bps, both interleave settings. The half that does not
 *   otherwise exist under a permissive licence.
 *
 *   Clean-room from MIL-STD-188-110A and -110D themselves. No GPL
 *   implementation was consulted; see README.md.
 *
 * WHAT IT IS NOT
 *
 *   No SDR drivers, no networking, no crypto. Real operational traffic is
 *   encrypted above the modem layer, so this recovers FRAMES, not readable
 *   content. It does one thing so it stays small enough to audit.
 *
 * USAGE
 *
 *     static void on_frame(const ms110_frame_t *f, void *user) {
 *         fwrite(f->data, 1, f->len, stdout);
 *     }
 *
 *     ms110_rx_t *rx = ms110_rx_create(48000.0);
 *     ms110_rx_set_frame_callback(rx, on_frame, NULL);
 *     while (read_audio(buf, N))
 *         ms110_rx_process_f32(rx, buf, N);
 *     ms110_rx_destroy(rx);
 *
 *   Feed real SSB audio (ms110_rx_process_f32) or complex baseband
 *   (ms110_rx_process_cf32). The receiver finds the burst, reads the mode out
 *   of the sync preamble, and reports it before any payload arrives.
 *
 * THREADING
 *
 *   An ms110_rx_t is not thread-safe and creates no threads. Feed it from one
 *   thread; callbacks run on that thread inside the process call.
 */

#ifndef MS110_H
#define MS110_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

#define MS110DEMOD_VERSION_MAJOR 0
#define MS110DEMOD_VERSION_MINOR 1
#define MS110DEMOD_VERSION_PATCH 0

/* ------------------------------------------------------------------------ */
/* Modes                                                                    */
/* ------------------------------------------------------------------------ */

typedef enum {
    MS110_RATE_75   = 75,
    MS110_RATE_150  = 150,
    MS110_RATE_300  = 300,
    MS110_RATE_600  = 600,
    MS110_RATE_1200 = 1200,
    MS110_RATE_2400 = 2400,
    MS110_RATE_4800 = 4800
} ms110_rate_t;

typedef enum {
    MS110_INTERLEAVE_ZERO  = 0,   /* 0.0 s; signalled with the SHORT code */
    MS110_INTERLEAVE_SHORT = 1,   /* 0.6 s */
    MS110_INTERLEAVE_LONG  = 2    /* 4.8 s */
} ms110_interleave_t;

/*
 * Sync report — emitted once per burst, as soon as the preamble is read and
 * before any payload. This is the most reliable output of the receiver and,
 * for a signal-survey use case, may be the only one that matters.
 */
typedef struct {
    ms110_rate_t        rate;
    ms110_interleave_t  interleave;
    int                 digital_voice;   /* D1/D2 = (7,7): 2400 bps, same waveform */
    int                 d1, d2;          /* raw Table XI code as received */
    int                 countdown;       /* C1-C3 segment countdown at detection */
    double              time_s;          /* burst start, seconds into the stream */
    double              carrier_offset_hz;
    int                 sideband_inverted; /* nonzero when the capture is LSB */
    double              sync_quality;    /* preamble correlation, higher is better */
    int                 pattern_errors;  /* of the 10 fixed preamble positions */
} ms110_sync_t;

/*
 * A decoded frame: the user bits between the sync preamble and the EOM
 * (0x4B65A5B2), packed MSB-first. `data` is owned by the library and valid
 * only for the duration of the callback.
 */
typedef struct {
    const uint8_t      *data;
    size_t              len;
    ms110_rate_t        rate;
    ms110_interleave_t  interleave;
    double              time_s;
    int                 saw_eom;         /* nonzero if terminated by a real EOM */
    double              ber_estimate;    /* from re-encoding, -1 if unavailable */
} ms110_frame_t;

/* ------------------------------------------------------------------------ */
/* Receiver                                                                 */
/* ------------------------------------------------------------------------ */

typedef struct ms110_rx ms110_rx_t;

typedef void (*ms110_sync_cb)(const ms110_sync_t *s, void *user);
typedef void (*ms110_frame_cb)(const ms110_frame_t *f, void *user);

/*
 * sample_rate_hz must be an integer multiple of 2400 (the symbol rate);
 * 48000 is the reference rate. Returns NULL on bad input or allocation
 * failure.
 */
ms110_rx_t *ms110_rx_create(double sample_rate_hz);
void        ms110_rx_destroy(ms110_rx_t *rx);

void ms110_rx_set_sync_callback (ms110_rx_t *rx, ms110_sync_cb  cb, void *user);
void ms110_rx_set_frame_callback(ms110_rx_t *rx, ms110_frame_cb cb, void *user);

/* Real SSB audio, normalised to roughly +/-1.0. */
void ms110_rx_process_f32 (ms110_rx_t *rx, const float *audio, size_t n);
/* Complex baseband, interleaved I,Q. */
void ms110_rx_process_cf32(ms110_rx_t *rx, const float *iq, size_t n_complex);
/* Flush any buffered burst at end of stream. */
void ms110_rx_flush(ms110_rx_t *rx);

/* ------------------------------------------------------------------------ */
/* Tuning                                                                   */
/* ------------------------------------------------------------------------ */

/* Carrier search half-range, Hz. Default 250. */
void ms110_rx_set_freq_search(ms110_rx_t *rx, double half_range_hz);

/*
 * Sideband handling. AUTO tries both and keeps the better correlation, which
 * is what a survey receiver wants; pin it when the capture is known.
 */
typedef enum { MS110_SIDEBAND_AUTO = 0, MS110_SIDEBAND_USB, MS110_SIDEBAND_LSB } ms110_sideband_t;
void ms110_rx_set_sideband(ms110_rx_t *rx, ms110_sideband_t sb);

/*
 * Minimum sync quality to accept a burst. A strong tonal burst — such as the
 * 4/6-tone head of the "188-110 MOD" hybrid variant — can correlate nearly as
 * well as a genuine preamble, so the receiver also requires an ASSIGNED
 * Table XI code before it commits. Do not lower this to chase weak signals
 * without checking the false-accept count.
 */
void ms110_rx_set_min_sync_quality(ms110_rx_t *rx, double q);

/* Human-readable library version, e.g. "0.1.0". */
/* ------------------------------------------------------------------------ */
/*  Transmitter                                                               */
/* ------------------------------------------------------------------------ */

typedef struct {
    ms110_rate_t       rate;
    ms110_interleave_t interleave;
    double sample_rate_hz;   /* must be an integer multiple of 2400 */
    double carrier_hz;       /* 1800 */
    double rrc_alpha;        /* 0.25 puts 2400 baud inside 300..3300 Hz */
    /*
     * Pulse length in symbols each side of centre (0 means 8), and an optional
     * Kaiser window over it (beta; 0 means none). The standard requires
     * filtering but does not specify the filter, so these are free choices.
     * A longer, windowed pulse with a smaller alpha narrows the skirts: see
     * ms110_tx_cfg_narrow().
     */
    int    rrc_span;
    double rrc_kaiser_beta;
    int    digital_voice;    /* announce 2400 bps as (7,7) instead of (6,4) */
    /*
     * USB or LSB. This is decided on the complex baseband and CANNOT be fixed
     * afterwards: audio out is Re{x}, and Re{conj(x)} == Re{x}, so a real
     * signal carries no sideband -- the radio picks one. The same audio file
     * into a USB rig and an LSB rig puts mirror-image spectra on the air.
     */
    ms110_sideband_t sideband;
    double ramp_ms;          /* raised-cosine burst edges; 0 disables */
    double amplitude;        /* peak, 0..1 */
} ms110_tx_cfg_t;

/* Fill with defaults: 2400 bps short, 48 kHz, USB, 5 ms ramp, 0.5 peak. */
void ms110_tx_cfg_init(ms110_tx_cfg_t *cfg);

/*
 * Switch an initialised config to the NARROW transmit filter: alpha 0.15,
 * 24 symbols each side, Kaiser beta 5. Measured -26 dB width 2.77 kHz
 * (the default is 2.99 kHz) and 99% of power in 2.51 kHz, so the signal is
 * inside 2.8 kHz by the -26 dB definition without relying on the radio's
 * filter. Fully interoperable: only the pulse shape changes, and a receiver
 * matched to the default pulse sees it at better than 39 dB signal-to-ISI.
 * The cost is 2 ms more latency and a slightly higher peak-to-average ratio.
 */
void ms110_tx_cfg_narrow(ms110_tx_cfg_t *cfg);

/*
 * Payload -> the complete transmitted tribit stream (preamble + data + EOM +
 * flush), scrambled, exactly as it goes to the modulator. Values are 0..7.
 *
 * Returns the symbol count and sets *out to a malloc'd buffer the caller
 * frees; returns 0 and leaves *out NULL on failure.
 */
size_t ms110_tx_symbols(const uint8_t *payload, size_t nbytes,
                        const ms110_tx_cfg_t *cfg, uint8_t **out);

/*
 * Tribits -> 8-PSK on the carrier. Returns the sample count; *iq_out receives
 * 2*n interleaved floats and *audio_out receives n real samples (the SSB
 * audio). Either may be NULL. Both are malloc'd for the caller to free.
 */
size_t ms110_tx_modulate(const uint8_t *syms, size_t nsyms,
                         const ms110_tx_cfg_t *cfg,
                         float **iq_out, float **audio_out);

const char *ms110_version(void);

#ifdef __cplusplus
}
#endif

#endif /* MS110_H */
