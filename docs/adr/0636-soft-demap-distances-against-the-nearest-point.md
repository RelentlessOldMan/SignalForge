# ADR 0636: Soft-demap distances against the nearest point, at a power-of-2 scale

Status: accepted, 2026-11-30. Amends ADR 0039.

## Context

The four soft demappers computed each squared distance `|y − s|²` directly and subtracted the
two minimums. At a large symbol the two distances are both near `|y|²` and their difference is
near `|y|`, so the difference lost about `ε·|y|` of relative accuracy: 3e−9 at `|y| = 1e8`,
59% at 1e16, all of it from about 1e154, and NaN (inf − inf) from about 1e155. Near 2^−1000 the
squares underflowed. Both languages had these faults. A scale probe of the modules outside the
measurement module found them.

## Decision

For each symbol `y = y′·2^e`, with `y′`'s larger part in [1, 2) and `e ≥ −1000`, and
`c` the nearest point (the first one minimizing `(p·2^(−e−1) − y′)·p` by parts),

    |y − p|² − |y − c|² = 2^(e+1)·f_p,   f_p = ((p + c)·2^(−e−1) − y′)·(p − c)

taken by parts: `Re` with `Re` plus `Im` with `Im`. Each bit's LLR is
`(min_{bᵢ=1} f − min_{bᵢ=0} f)/m · 2^(e+1−j)`, where `N0 = m·2^j` with `m` in [1, 2). Both
languages use this order of operations.

The difference against the nearest point, rather than the plain expansion
`|p|²·2^(−e−1) − Re(y′·p̄)`, keeps the terms that only depend on the points exact.
Points on the same level as `c` give a zero factor, and for points symmetric about the origin
`p + c` cancels exactly, so a large on-axis symbol's 16-QAM bits come out right. The floor on
`e` keeps `(p + c)·2^(−e−1)` from overflowing.

## Consequences

- Results for ordinary symbols can differ from before in the last bits.
- An LLR past the largest double is ±inf, as in IEEE.
- Limitation: the LLR still has an absolute error of a few `ε·(point energy)/N0`, as before.
  When `y` is so close to a decision boundary or to the origin that the true LLR is below that,
  its relative error is large; this shows for 8-PSK with `|y|` below about 1e−5, whose points
  are not exact in binary. Near `e = 1023`, `2^(−e−1)` is subnormal and the point-only terms
  lose a few bits, which is far below the `y` terms there.
- Against the exact max-log of the stored points (rational arithmetic, symbols from 1e−200 to
  1e300), QPSK, 16-QAM and 64-QAM agreed to about 6e−15 relative.
- New vectors: `qpsk_demap_llr.large_by_hand`, `.huge_by_hand`, `.tiny_by_hand` and
  `.near_max_by_hand` (`2√2·Re(y)/N0`, `2√2·Im(y)/N0`), `psk8_demap_llr.huge_on_axis_by_hand`,
  `qam16_demap_llr.huge_on_axis_by_hand` and `.huge_negative_axis_by_hand`. The first five
  failed in Python before the change. Mutation checks, in each language: taking the first point
  as `c` failed `huge_negative_axis_by_hand`, and not scaling `y` (`e = 0`) failed
  `near_max_by_hand`.
