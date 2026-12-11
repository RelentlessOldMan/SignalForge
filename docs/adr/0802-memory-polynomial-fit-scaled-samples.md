# ADR 0802: The memory polynomial fit on samples scaled by a power of two

Status: accepted, 2026-12-11. It amends [ADR 0797](0797-memory-polynomial-fit.md), from the
review of ADRs 0771 to 0797.

## Context

`memory_polynomial_fit` built its basis `x·|x|^k` from the samples as given, then scaled each
column by a power of two. Three things went wrong before that scaling could help:

- **Large envelopes were rejected.** Samples near `10²⁰⁰` with order 2 put `x·|x|` past the
  doubles, and the call failed with "the samples' powers are past the doubles", though the
  table was an ordinary set of numbers.
- **Small envelopes were rejected.** Samples near `10⁻¹¹⁰` with order 3 put `x·|x|²` below the
  doubles. The column became 0 or subnormal, and the fit said the samples did not determine the
  table.
- **Infinite coefficients in Python became NaN.** Python rebuilt each coefficient as
  `re + 1j·im`. A coefficient with an infinite imaginary part and a zero real part came out as
  `nan + ∞j` with a warning, since `1j·∞` is `nan + ∞j`. C# gave `0 + ∞j`.

## Decision

- **Scale the samples first.** The samples are written exactly as `x = u·2^s`, with `s` two
  more than the exponent of their largest real or imaginary part. Then `|u| < 1/√2`, so no
  power `u·|u|^k` overflows, at any order. Without the two bits of headroom, orders past
  1024 on moduli near the largest would overflow.
  - The basis is built from `u` and scaled column by column as before.
  - Column `q·orders + k` of the true basis is `2^(s·(k+1))` times that of `u`. Each
    coefficient is therefore multiplied back by `2^(e_output − e_column − s·(k+1))`. The
    exponent needs no clamp: it leaves the int range only past two million orders, whose
    basis could not be allocated.
  - Where nothing over- or underflowed before, the scaled columns are the same numbers, so the
    table is the old one bit for bit.
- **No more "powers past the doubles" rejection.** It cannot happen now. A record whose
  envelope spans so much that a column's small entries fall below `2⁻¹⁰⁷⁴` of its largest
  still loses them. The rank test then rejects it as not determined (`[10²⁰⁰, 1]` with order
  2, for one).
- **Parts scaled separately.** Python scales the real and imaginary parts on their own, as C#
  does, so a zero part of an infinite coefficient stays 0.
- **Memory.** A basis too large to allocate (`N` by `orders·delays` complex numbers) fails with
  the platform's out-of-memory error, `MemoryError` or `OutOfMemoryException`. That is a limit
  of the machine, not a bad argument, so it is not `invalid_argument`.

## Consequences

- **Vectors.** Two new vectors by hand: `c·[1, 2, 3]` fitted to `x·(1 + t + t²)` with
  `t = |x|/c`, at `c = 2³⁵⁰` and `c = 2⁻³⁷⁰`, whose table is `[1, 1/c, 1/c²]`. The
  `powers_overflow` vector stays an error, now as not determined.
- **Tests.** Tests in both languages cover these, an infinite coefficient with a zero part, and
  1100 orders on moduli just under a power of two, rejected as not determined rather than
  overflowing.
