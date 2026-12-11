# ADR 0804: The harmonic series fundamental from scaled tones, and a search that ends

Status: accepted, 2026-12-11. It amends [ADR 0139](0139-harmonic-series.md), from the review of
ADRs 0119 to 0140.

## Context

The review of ADRs 0119 to 0140 found three faults in `harmonic_series`:

- **The fundamental overflowed.** `Σ m·t` was formed from the tones as given. For `[8.5·10³⁰⁷,
  1.7·10³⁰⁸]` the orders are 1 and 2 and the fundamental is `8.5·10³⁰⁷`, but `Σ m·t =
  4.25·10³⁰⁸` is past the doubles, so the answer was `inf`, in both languages.
- **Python raised where C# did not.** Next to a tone `t` near the smallest subnormal, `v/t`
  is past the doubles for an ordinary tone `v`; Python's `math.floor(inf)` raised
  `OverflowError` for `[5·10⁻³²⁴, 1]`, where C# left the tone unmatched.
- **C# looped forever at `max_order = int.MaxValue`**: the order was counted in an `int`, which
  wraps past `int.MaxValue`, so `m <= maxOrder` never became false.

## Decision

- **The fundamental from the tones over `2^e`**, with `e` the exponent of the largest matched
  tone. A power of two is exact, so every product and the quotient are the old ones over `2^e`
  wherever nothing overflowed, and the result times `2^e` is bit for bit the old result there.
  The fundamental is a weighted mean of `t_i/m_i`, each within the tolerance of a multiple of
  it, so it stays near the largest matched tone and inside the doubles. Small tones may lose
  bits to subnormals when divided by `2^e`, but only where they are below `2^e·2⁻¹⁰⁷⁴`, which
  is far below the tolerance-limited accuracy of the estimate.
- **A quotient past the orders is no match**, checked before the floor. A tone whose ratio to a
  candidate rounds to `max_order + 1` or more cannot match it, so the floor is never taken of
  `inf` and both languages leave the tone unmatched.
- **The search stops at a candidate that rounds to 0.** `t/m = 0` matches no tone, and every
  later `m` gives 0 again, so nothing after it can win; the tone itself, at order 1, already
  matches at least itself. In C# the order is counted in a `long` so the loop ends at
  `int.MaxValue`.

## Consequences

- Two vectors, worked by hand: `near_largest` and `tiny_tone`.
- Tests in both that scaling the tones and tolerance by `2^−1000` or `2^1013` scales the
  fundamental exactly, and a C# test that `max_order = int.MaxValue` with a tone of
  `5·10⁻³²⁴` ends.
- The `long` counter in C# is not covered by a fast test: the wrap needs all `2³¹ − 1`
  candidates of a tone that never rounds to 0, about a minute even with one tone. Python's
  `range` has no wrap; there the same `max_order` is merely slow.
