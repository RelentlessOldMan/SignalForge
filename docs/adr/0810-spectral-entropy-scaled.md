# ADR 0810: Spectral entropy on a scaled axis and PSD

Status: accepted, 2026-12-11. It amends [ADR 0128](0128-spectral-entropy.md), from the review of
ADRs 0119 to 0140.

## Context

`entropy = −Σ q_k ln p_k` with `p_k = d_k / power` per Hz was formed on the axis and densities as
given, and `entropy_bandwidth = e^entropy`, `normalized = e^entropy / (high − low)`:

- On `2^−1060` Hz bins the unit-power densities, about `2^1058`, are past the doubles: entropy
  −inf, bandwidth and normalized 0.
- A band wider than the largest double (edges at `±2^1023`) made `high − low` infinite:
  normalized 0 and a bandwidth rounded to the largest double, or in Python an `OverflowError`
  from `exp` once the entropy passed ln of the largest double.
- On 0.1 Hz bins a flat PSD gave `normalized = 1 + 2^−52`, outside the documented (0, 1].

## Decision

- **The axis over `2^s`**, `s` the exponent of the farther band edge, and **the densities over
  `2^e`** of their largest, both exact. The entropy `h'` on that axis is the true one less
  `s ln 2`.
- `entropy = h' + s ln 2`; `entropy_bandwidth = e^h' · 2^s`, infinite only when the true
  bandwidth is past the doubles; `normalized = e^h' / (high' − low')` on the scaled band.
- **`normalized` is capped at 1.** By Jensen's inequality the exact value is at most 1, so the
  cap only removes rounding.

Unlike the step-density fixes before it, this does not keep the old result to the bit: `s ln 2`
is rounded, so the entropy can differ from the old one in its last place.

## Consequences

- Three vectors by hand: flat PSDs on bins past the doubles, on subnormal bins, and at `2^1023`
  on `2^−10` Hz bins (which needs the density scaling too). The generator takes the log of a
  Fraction past the doubles from its integer parts.
- Tests in both: the axis times `2^k` (k from −1060 to 1020) adds `k ln 2`, scales the
  bandwidth by `2^k` and leaves `normalized` alone; a flat PSD on 0.1 Hz bins has normalized 1.
