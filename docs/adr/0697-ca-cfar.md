# ADR 0697: cell-averaging CFAR

Status: accepted, 2026-12-02.

## Context

Neither language had a detector. Cell-averaging CFAR is the standard constant-false-alarm-rate
detector: it sets each cell's threshold from the mean of its neighbours, so the false-alarm rate
does not depend on the noise level. Its threshold has a closed form in exponential noise, so it
can be tested against analytical values.

## Decision

- `ca_cfar(power, guard, train, pfa)` in Python `dsp`, `Dsp.CaCfar` in C#. It returns
  `CfarDetection(thresholds, detections)`: a threshold for every cell, and the detected cells'
  indices in order. The indices are integers, not a mask, because no result in either language
  returns a boolean array and the vector runners compare numbers.
- Each cell uses the training cells inside the record, so cells near the ends use fewer of them.
  The multiplier is worked out from each cell's own count `N`, `expm1(−ln(pfa)/N)`, so `pfa`
  holds at every cell, ends included. `expm1` keeps it exact for small `−ln(pfa)/N`.
- A cell is detected when it is strictly above its threshold. So all-zero power detects nothing.
- Past `2^±200` the power is taken at a power-of-2 scale, as in
  [ADR 0693](0693-cronbach-icc-scaled.md). The comparisons are made at that scale, so near
  `2^1023` the sums do not overflow. In the subnormals, a threshold can no longer round up onto
  its own cell. The thresholds are scaled back exactly.
- The rules and the formula are in `docs/conventions.md` → Detection.

## Consequences

- Tests in both languages:
  - hand values at `pfa = 1/16`, where `16^(1/N) − 1` is 1 at `N = 4` and 3 at `N = 2`;
  - the ends;
  - guard cells keeping a two-cell target out of its own training;
  - the false-alarm rate in 200 000 exponential samples, within 0.0015 of 0.01;
  - exact scaling at `2^1020`, `2^−1000` and `2^−1060`;
  - a subnormal case at `2^−1074` that would lose two detections unscaled;
  - the argument rules.
- The `2^1020` test failed with the scaling left out in both languages. The subnormal test failed
  with only the large side scaled.
- Mutants caught in both languages:
  - no scaling, and no scaling back;
  - `≥` for `>`;
  - a guard cell in the training on either side;
  - the multiplier from `2·train` instead of `N`;
  - each argument rule loosened.
- 15 vectors from a stdlib generator: sums in rationals, hand-checked detections. 7 of them are
  error cases.
- Not built: other CFAR variants (greatest-of, smallest-of, ordered-statistic) and 2-D CFAR.

## Amendment, 2026-12-02

Found while building greatest-of CFAR: with one training cell, `pfa` below about `1e-308` makes
`expm1(−ln(pfa)/N)` pass the doubles. Python's `math.expm1` raised `OverflowError` instead of
`ValueError`, and C#'s `Spectral.ExpM1` gave NaN, from `∞·x/ln(∞)`, so the thresholds were NaN
and nothing was detected. Such a `pfa` is now `invalid_argument` in both languages, and
`Spectral.ExpM1` gives `+∞` when `exp` overflows. Tests (the error, and `pfa = 1e−300` still
working), mutants in both languages, and one more error vector.
