# ADR 0927: FM pre-emphasis and de-emphasis

Status: accepted, 2026-12-16.

## Context

Broadcast FM boosts the message's high frequencies before modulation and cuts them after
demodulation, with a first-order network of time constant 75 µs (the Americas) or 50 µs
(elsewhere), because the discriminator's noise rises with frequency. The status listed
pre-emphasis as not built.

## Decision

- `fm_preemphasis(message, time_constant, sample_rate)` and
  `fm_deemphasis(message, time_constant, sample_rate)`, C# `Modulation.FmPreemphasis` and
  `Modulation.FmDeemphasis`, beside the analog functions, real messages in and out, the time
  constant in seconds and given, not defaulted (the two standards differ).
- De-emphasis is the one-pole low-pass `y[n] = c·x[n] + a·y[n−1]` with `a = e^{−1/(τ·fs)}`, the
  impulse-invariant form of `1/(1 + sτ)` scaled to unit DC gain, as SDR receivers commonly use.
  Pre-emphasis is its exact inverse, so a chain of the two returns the message to rounding,
  which a bilinear pair with a high-frequency shelf would not.
- `c = 1 − a` is computed as `−expm1(−T)`, so long time constants keep their precision; C#
  uses the library's Kahan `expm1`, which can differ from Python's in the last bits.
- Both start from rest (`y[−1] = 0`, `x[−1] = 0`), as the other filters do.
- Vectors from a stdlib generator: steps and impulses by hand, de-emphasis of a pre-emphasized
  message against the message, a time constant too short to matter by hand, and the recurrences
  for broadcast settings.

## Consequences

- The digital response departs from the analog one as the corner approaches the sample rate:
  at 48 kHz the 75 µs corner of 2122 Hz is 3 dB down within about 0.1 dB. Callers wanting a
  closer match run at a higher rate.
- Pre-emphasis has no high-frequency shelf, so its gain at half the sample rate is
  `(1 + a)/c`; broadcast transmitters limit it with a low-pass, which is the caller's.
