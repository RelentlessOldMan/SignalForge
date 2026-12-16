# ADR 0883: Group delay takes its sums again of scaled taps when they overflow

Status: accepted, 2026-12-15.

## Context

The group delay (ADR 0028) of taps `c` is `Re(R/P)` with `P = Σ c_n·e^(−jωn)` and
`R = Σ n·c_n·e^(−jωn)`, NaN where `|P| ≤ 1e-10·Σ|c_n|`. It does not depend on the taps' scale,
but the sums do: taps near the largest double made `Σ|c_n|`, `P` or `R` infinite, and every
frequency came back NaN. `sos_group_delay` uses the same rule per section polynomial. Found by a
scale fuzz that puts each function's input just under the largest double.

## Decision

- `P`, `R` and `Σ|c_n|` are taken as before. At a frequency where any of them is not finite,
  all three are taken again of `c_n·2^(−m)`, with `2^m` the power of 2 just above the largest
  `|c_n|`. That scaling is exact, and the delay and the NaN test do not change with it.
- Frequencies whose sums were finite keep their old bits.

## Consequences

- Both group delays no longer depend on the level of the taps, up to the largest double.
- Taps whose sums underflow (near the least subnormal) are not rescaled; their delays were
  already right to rounding in the fuzz, and subnormal taps have lost bits before any sum.
