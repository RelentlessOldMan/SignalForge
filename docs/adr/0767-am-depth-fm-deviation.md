# ADR 0767: AM depth and FM deviation

Status: accepted, 2026-12-08.

## Context

ADRs 0764 and 0765 added the analog modulators and their detectors, but no way to measure a
received signal's modulation: how deep an AM envelope swings, how far an FM signal's frequency
moves. Both are standard transmitter measurements, and both can be taken from the samples
alone, without knowing the message.

## Decision

- Two functions in `modulation` (C# `Modulation`): `am_depth(samples)` and
  `fm_deviation(samples, sample_rate)`.
- `am_depth` is `(E_max − E_min)/(E_max + E_min)` of the envelope `E = |y|`, computed as
  `(1 − ρ)/(1 + ρ)` with `ρ = E_min/E_max`. The samples are first scaled by the power of 2
  that puts their largest real or imaginary part in [1/2, 1), so an envelope near `√2·BIG`
  does not overflow and subnormal samples keep their digits; the scaling is exact, so the
  result does not depend on it. A constant envelope gives 0, one that reaches 0 gives 1. Real or
  complex samples, finite, at least one, not all zero. For `am_modulate(x, μ)` with a message
  that reaches ±1 this is μ.
- `fm_deviation` is `fs·(c_max − c_min)/2`, where `c[n]` is the angle from `y[n−1]` to `y[n]`
  in cycles, taken exactly as `fm_demodulate` takes it (each sample scaled by a power of 2,
  `atan2(im + 0, re)/(2π)`, so −0 counts as +0 and a half turn is +1/2). Half the spread
  rather than the peak, so a carrier offset leaves it unchanged; for `fm_modulate(x, f_d, fs)`
  with a message spanning ±1 this is `f_d`. At least 2 samples, every one finite and nonzero;
  finite `sample_rate > 0`.
- Both measure the samples they are given. Filtering out noise, and choosing a record that
  holds the message's peaks, are the caller's.

## Consequences

- 25 new vectors in `analog_modulation.json`, 9 of them errors. The depths come from exact
  squares and 60-digit decimal square roots; the deviations from exact products and the
  60-digit decimal `atan2` the FM vectors use. Hand checks: a 1/2 depth, 1/3 from real samples,
  0 and 1, 1/2 from subnormals, a steady fs/4 tone, a half turn, signed zeros, `BIG/4`.
- Unit tests in both languages: the depth of `am_modulate` is its index at two carrier phases,
  the deviation of `fm_modulate` its `f_d` with and without a carrier offset, both exactly
  unchanged by powers of 2, and the argument rules. 40 Python tests fail on the old code.
- Mutants 14 of 15; the signed-zero and subnormal-first-sample vectors were added for three
  that first survived. The 15th, Python's length check relaxed to one sample, is equivalent:
  one sample has no angles, and NumPy's maximum of none raises `ValueError` too.
