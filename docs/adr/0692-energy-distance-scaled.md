# ADR 0692: Energy distance at a power-of-2 scale

Status: accepted, 2026-12-02. Amends [ADR 0404](0404-energy-distance.md).

## Context

The two-record probe of [ADR 0690](0690-spectral-variation-scaled.md) found that
`energy_distance` returned NaN for samples near `2^1023`, in both languages. A gap `|xᵢ − yⱼ|`
or a sum of gaps overflowed to `+∞`, and `2A − B − C` was then `∞ − ∞`. Equal samples past the
doubles gave NaN instead of 0. The distance is homogeneous of degree 1, so a scaled sample's
distance is the unscaled one times the scale.

## Decision

The gaps are taken on both samples times `2^−s`, and the distance is multiplied by `2^s`. Here
`e` is the exponent of the largest `|value|`, `b` the bit length of `n²`, `n` the larger sample
size, and `s = max(0, e + b + 2 − 1023)`. Each gap is below `2^(e+2)` and each sum has at most
`n²` of them, so every sum stays finite.

A distance past the doubles is `+∞`, without NumPy's overflow warning
([ADR 0685](0685-scale-back-overflow.md)). Samples with `e + b + 2 ≤ 1023` are not
scaled, so their results are unchanged to the bit. Near the subnormals the gaps are exact, so no
shift up is needed.

## Consequences

- Tests in both languages:
  - samples times `2^1020` give the unscaled distance times `2^1020`, to the bit;
  - equal samples `±1.5·2^1023` give 0;
  - `−1.5·2^1023` against `1.5·2^1023` gives `+∞`, without a warning in Python. This passed
    before the fix too, and stays as a guard.
  - 40 of `a` and 5 of `−a` against 17 of `a` and 28 of `−a`, with `a = 1.75·2^1023`, give
    `2(23/45)²·2a`. Its 1205 cross gaps of `2a` overflow at a shift 2 short of the rule.
- Fail first: the first two failed on the old code in both languages.
- The first C# version of the last test computed its expected value as
  `2p²·ScaleB(3.5, 1023)`, which is `+∞`, so the test passed for any result. It now multiplies
  in the same order as the Python test.
- Mutants caught in both languages: no shift, the shift 2 short, the shift without the size
  term, and the distance not scaled back. C# also: one sample left unscaled in the gaps.
- Vectors: equal samples past the doubles and the near-bound case, from exact rationals checked
  against the integral form `2∫(F_x − F_y)²`.
