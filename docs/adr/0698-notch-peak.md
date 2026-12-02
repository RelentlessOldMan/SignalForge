# ADR 0698: notch and peak filters

Status: accepted, 2026-12-02. Extends [ADR 0282](0282-eq-sections.md).

## Context

Removing a hum line, or picking out one tone, takes a second-order notch or band-pass. Neither
language had one. `peaking_eq` at a large cut only comes close to a notch, and the band-pass
outputs of `svf` work on samples, not as sections for `IirFilter` and `sos_response`.

## Decision

- `notch_filter(frequency, q, sample_rate)` and `peak_filter(frequency, q, sample_rate)` in
  Python `dsp`. In C#, `Dsp.NotchFilter` and `Dsp.PeakFilter`. Each returns one second-order
  section.
- They are the bilinear transforms of `(s² + 1)/(s² + s/q + 1)` and `(s/q)/(s² + s/q + 1)`,
  prewarped to the centre. That is Robert Bristow-Johnson's notch and constant-0-dB-peak
  band-pass, derived here from the prototypes, not copied.
- They take the centre's `c = cos w0` and `α = sin(w0)/(2q)` from the same helper as the EQ
  sections. So the rules match: only `frequency/fs` matters, and the poles must stay inside the
  unit circle.
- The name `peak_filter` follows the gain at the centre, which is 1. It is not `peaking_eq`,
  which boosts or cuts a band and leaves the ends at 1. The docs of both say so.

## Consequences

- Tests in both languages:
  - hand coefficients at fs/4 and `q = 1/2`;
  - the gains at the centre and at both ends;
  - `1/√2` at the closed-form edges `acos(c/√(1 + α²)) ± atan α`;
  - notch plus peak equal to 1;
  - only the ratio of frequency to rate mattering, at subnormal and huge rates;
  - the argument rules, including a `q` so large that a pole rounds onto the unit circle.
- With the code left out, the behaviour tests failed in both languages.
- Mutants of every coefficient were caught in both languages.
- 22 vectors from a stdlib generator, 10 of them error cases. The generator does the bilinear
  transform in rationals, not the closed form the code uses.
