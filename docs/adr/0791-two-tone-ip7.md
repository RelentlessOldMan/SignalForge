# ADR 0791: Seventh-order intermodulation and IP7

Status: accepted, 2026-12-09. It extends [ADR 0117](0117-two-tone-ip5.md) to seventh order.

## Context

Two tones through an odd-order nonlinearity give products at `4f₁ − 3f₂` and `4f₂ − 3f₁`, one
tone spacing past the fifth-order ones. A power amplifier's spectral regrowth further out is set
by them, and linearizers and mixers are specified by them when the fifth-order products are
already pushed down. IP7 is quoted for that.

## Decision

- Python `two_tone_ip7(samples, sample_rate, f1, f2, *, window="blackman_harris", beta=None,
  width=None)`, and C# `Measurements.TwoToneIp7(...)`, for real or complex samples, built as
  ADR 0117 built `two_tone_ip5` and sharing its code.
- **The groups** are claimed in order on the same spectrum: DC, `f1`, `f2`, then the lower
  product `4f₁ − 3f₂`, then the upper product `4f₂ − 3f₁`, aliased as the harmonics are. The rules
  for `f1 < f2`, for `f2`, and for a group landing on one already claimed are those of ADR 0107.
  The third- and fifth-order products are not claimed; for distinct tones they never coincide
  with a seventh-order product (they differ by a multiple of `f₂ − f₁`), but they can fold onto
  one, and a product that lands on one is measured with it.
- The result is `TwoToneIp7`, with the fields of `TwoToneImd` and `ip7_db` in place of `ip3_db`:
  `imd_dbc = 10·log10(P_IM7 / P_t)` with `P_t` the mean tone power, `worst_imd_dbc` the larger,
  and `ip7_db = 10·log10 P_t − worst_imd_dbc/6`, where the slope-1 and slope-7 lines meet,
  `(7P_t − P_IM7)/6` in dB. It is `+∞` when neither product has power.

## Consequences

- **Vectors**, worked by hand as for IP5: the generator expands `y = x + a₇x⁷` on two coherent
  cosines and `y = x + a₇|x|⁶x` on two complex exponentials exactly, in rational arithmetic on the
  integer bin indices, folds each line into the spectrum and asserts every other line is at least
  eight bins from every claimed group.
  - Real: each product has amplitude `(35/64)a₇A₁⁴A₂³` (lower) or `(35/64)a₇A₁³A₂⁴` (upper),
    `35 = 7!/(4!·3!)` ways to pick the factors, times `2/2⁷`.
  - Complex: `|x|⁶x = A⁷(2 + u + u*)³(e^{jω₁n} + e^{jω₂n})` with `u = e^{j(ω₁ − ω₂)n}`, so each
    product has amplitude `a₇A⁷` and the tones `A(1 + 35a₇A⁶)`.
- **Tests.** For `y = x + a₇x⁷` on equal tones the tones are `A(1 + (1225/64)a₇A⁶)` (the
  multinomial counts of the terms at `ω₁` are 140 + 630 + 420 + 35 = 1225, over 2⁷, times 2 for a
  cosine). The tests check the intercept against that at two drives, and that a small drive tends
  to the textbook `A_IP7⁶ = 64/(35|a₇|)`.
  - Products below about −150 dBc lose accuracy to rounding in the spectrum, so the tests drive
    at amplitudes 0.3 and 0.6, harder than IP5's.
- 13 Python tests fail on the old code and the C# tests do not build on it; mutants 9 of 9.
