# ADR 0699: ordered-statistic CFAR

Status: accepted, 2026-12-02. Extends [ADR 0697](0697-ca-cfar.md).

## Context

Cell-averaging CFAR raises its threshold when a second target, or the edge of clutter, falls
among its training cells, and then misses the target it is testing. Ordered-statistic CFAR
takes one rank of the sorted training cells instead, so a few large cells do not move it.

## Decision

- `os_cfar(power, guard, train, rank, pfa)` in Python `dsp`, `Dsp.OsCfar` in C#. It returns
  the `CfarDetection` of [ADR 0697](0697-ca-cfar.md), with the same training cells, the same
  argument rules and the same power-of-2 scale.
- `rank` counts among the full `2·train` training cells. Near the ends a cell has `N < 2·train`
  of them, and the rank used is `k = ⌈rank·N/(2·train)⌉`: the same place in the sorted cells,
  never 0, never past `N`.
- The multiplier `α` makes the false-alarm rate in exponential noise exactly `pfa` at every
  cell, ends included: `Π_{i<k} (N − i)/(N − i + α) = pfa`. That has no closed form. It is
  solved by bisection on `Σ log1p(α/(N − i)) = −ln pfa`, which is monotone in `α`, until the
  midpoint equals an end. `α` is the upper end, so the rate is at most `pfa`, within rounding.
  The bisection is written out in the conventions, so both languages take the same steps.
- A `pfa` so small that `α` passes the doubles raises, rather than giving infinite thresholds.
- Python and C# move the shared argument checks and the scaling into one helper. Cell-averaging
  CFAR is unchanged: its tests and vectors pass as before.

## Consequences

- Tests in both languages:
  - hand values at `α = 2`, `5` and `1`;
  - the product formula equal to `pfa` at every cell, where the rank shrinks near the ends;
  - the false-alarm rate in 100 000 exponential samples, within 0.0015 of 0.01;
  - exact scaling at `2^1020`, `2^−1000` and `2^−1060`;
  - a subnormal case that would lose a detection unscaled;
  - the argument rules (in C#, the rank's error names `rank`).
- All OS-CFAR tests failed on a stub in both languages.
- Mutants caught in both languages:
  - the rank rounded down;
  - the wrong order statistic;
  - no sort (C#);
  - a term missing from the sum;
  - the bisection's test inverted (Python);
  - `α` from `2·train` cells at the ends;
  - the rank bound and the overflow check loosened.
- Returning the lower end of the bisection survives. The two ends are adjacent doubles, one ulp
  apart, well inside every tolerance.
- 15 vectors, 7 of them error cases. The generator bisects the exact rational product to 2^−80,
  not the log sum, and compares the detections exactly.
- Greatest-of and smallest-of CFAR, and 2-D CFAR, are not built.
