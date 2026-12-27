# ADR 1009: Image rejection at a subnormal phase

Status: accepted, 2026-12-27. It closes the item ADR 0991 left open.

## Context

`iq_image_rejection_db(gain_db, phase)` writes the image's power as `(1 − h)² + 4h·sin²(φ/2)`,
and takes the norm of `(1 − h, 2√h·sin(φ/2))` (ADR 0991). At 0 dB (`h = 1`), the first part
is 0, and the result depends on `sin(φ/2)` alone.

For a subnormal `φ` with an odd last bit, `φ/2` rounds. At `φ = 2^−1074` (5e-324), it rounds
to 0, and both languages returned `+inf`. The true value is `20·log10(cot(φ/2)) ≈ 6472.14` dB.
At `3·2^−1074`, the half rounds to `2^−1073`, and the result was 2.50 dB too low. Four of six
subnormal phases in the new tests failed in each language.

## Decision

Where `|φ| < 1e-300`, the image's second part is taken as `√h·φ` instead of `2√h·sin(φ/2)`.
The two are equal there to the last bit, because `sin(x) = x` for any `|x|` that small, and
`√h·φ` takes no half. The numerator keeps `cos(φ/2)`, which is 1 at such a phase whether or
not the half rounds. This is the same in both languages.

Above 1e-300 nothing changes, so every earlier value is the same to the bit.

## Consequences

- A test in each language covers six subnormal phases, the smallest one, its negative, three
  and five times it, 1e-310 and 3e-308, against `20·log10(2/|φ|)`. Four of the six failed
  before in each language.
- New vectors: `iq_image_rejection_db.smallest_phase` (`21500·log10 2`) and `three_smallest`.
- Mutants: 4 of 4. In each language, one drops the branch and one doubles the part.
