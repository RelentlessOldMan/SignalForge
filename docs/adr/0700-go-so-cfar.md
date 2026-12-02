# ADR 0700: greatest-of and smallest-of CFAR

Status: accepted, 2026-12-02. Extends [ADR 0697](0697-ca-cfar.md) and
[ADR 0699](0699-os-cfar.md).

## Context

Cell-averaging CFAR averages both sides of its training window. At the edge of clutter one side
is high and the other low, and the average sits between them: a false alarm on the clutter side
of the edge. Greatest-of CFAR takes the higher side's mean, so the edge does not fire it.
Smallest-of CFAR takes the lower side's mean, so a second target on one side does not hide the
first. They are the two standard variants between CA and OS.

## Decision

- `go_cfar(power, guard, train, pfa)` and `so_cfar(...)` in Python `dsp`, `Dsp.GoCfar` and
  `Dsp.SoCfar` in C#. They return the `CfarDetection` of [ADR 0697](0697-ca-cfar.md), with the
  same training cells, the same argument rules and the same power-of-2 scale.
- With `p` cells on one side and `q` on the other, both at least 1, the threshold is `α` times
  the greater (or smaller) of the two side means. `α` makes the false-alarm probability in
  exponential noise exactly `pfa` for those `p` and `q`, so cells near the ends, with a shorter
  side, keep the rate too.
- A cell with training cells on one side only uses cell-averaging CFAR's threshold,
  `expm1(−ln(pfa)/q)` times their sum: greatest and smallest of one mean are that mean.
- The probability has a closed form as a finite sum (conventions: Greatest-of and smallest-of
  CFAR). It is evaluated in logs, so it does not underflow at small `pfa` or many cells, and
  `α` is bisected on it exactly as OS-CFAR's multiplier is. The bisection moves into one
  helper that OS-CFAR shares; OS-CFAR's results are unchanged.
- A `pfa` so small that `α` passes the doubles raises `invalid_argument`.

## Consequences

- Tests in both languages:
  - hand values at `α = 2`, `5` and `1`, and `α = 4` with two cells a side;
  - the closed form equal to `pfa` at every cell of a record whose sides shrink at the ends;
  - the false-alarm rate in 100 000 exponential samples, within 0.0015 of 0.01;
  - greatest-of silent at a clutter step where smallest-of fires, and smallest-of finding two
    close targets that greatest-of misses;
  - exact scaling at `2^1016`, `2^−1000` and `2^−1060`;
  - a subnormal case that would lose a detection unscaled;
  - the argument rules, with `pfa`'s error naming `pfa` in C#.
- All 31 tests failed on a stub in both languages.
- Mutants caught in both languages:
  - greatest-of's tail starting one term early;
  - the tail stopped after one term;
  - greatest and smallest swapped;
  - sums in place of means;
  - the one-sided branch using a mean;
  - the bisection's test inverted;
  - a smallest-of term dropped;
  - one side's probability dropped;
  - the overflow checks loosened (C#, here and in OS-CFAR after the refactor).
- 32 vectors, 10 of them error cases. The generator bisects the exact rational finite form to
  2^−80, not the log series, and bisects the one-sided root in rationals.
- Train 256 takes about 3.5 s in Python, nearly all of it bisecting the greatest-of tail.
- 2-D CFAR is not built.
