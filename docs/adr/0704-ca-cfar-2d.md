# ADR 0704: two-dimensional cell-averaging CFAR

Status: accepted, 2026-12-02.

## Context

The CFAR detectors (ADRs 0697, 0699, 0700) work on one record. Range–Doppler maps and
spectrograms are two-dimensional, and their CFAR trains on a rectangle round the cell. Applying
the 1-D detector along each row would train on one row only, so its false-alarm rate would hold
but it would use far fewer cells and ignore the neighbouring rows.

## Decision

- `ca_cfar_2d(power, guard, train, pfa)` in Python `dsp`, `Dsp.CaCfar2D` in C#. `guard` and
  `train` are pairs `(rows, columns)`. It returns `CfarDetection2D(thresholds, detections)`:
  a threshold for every cell, and the detected cells as `(row, column)` pairs in row-major order,
  shape `(k, 2)` in Python and `(int Row, int Column)[]` in C#.
- The training cells of cell `(r, c)` are those of the map within `guard + train` of it each way,
  minus the `guard` rectangle round it, so a cell near an edge or corner uses fewer of them. The
  multiplier is from each cell's own count `N`, `expm1(−ln(pfa)/N)`, as in 1-D, so `pfa` holds
  at every cell.
- The training region is summed as four rectangles: the `train` rows above and below the guard
  rows, across the whole window, and the guard rows left and right of the guard, `train`
  columns each. Python sums them with sliding windows over a zero-padded map; C# loops, clipping
  each rectangle to the map. (Amended 2026-12-02: Python's sliding-window sums and its 1-D
  `np.sum` were taken in different orders, so one row differed from `ca_cfar` in the last bit.
  Both now sum each rectangle, and each side in 1-D, in order over a zero-padded map, as C# does.)
- `train` may be 0 along one axis, not both. So a single row with `guard = (0, g)` and
  `train = (0, t)` is `ca_cfar` with `g` and `t` exactly.
- A cell is detected when it is strictly above its threshold. The power-of-2 scaling past
  `2^±200`, and the error for a `pfa` whose multiplier passes the doubles, are as in 1-D
  (ADR 0697).
- An empty JSON array in an expected value now matches an empty result of any shape in both
  vector runners, since JSON cannot write an empty `(0, 2)` array.
- The rules and the formula are in `docs/conventions.md` → Detection.

## Consequences

- Tests in both languages:
  - hand values at `pfa = 2^−8`, where `256^(1/8) − 1` is 1;
  - guard cells keeping a 2 × 2 target out of its own training;
  - five window shapes against a cell-by-cell reference from the definition;
  - one row against `ca_cfar`;
  - the false-alarm rate in a 300 × 300 exponential map, within 0.0015 of 0.01;
  - exact scaling at `2^1021`, where unscaled sums pass the doubles, `2^−1000` and `2^−1060`;
  - the argument rules, ragged rows in C# included.
- Mutants caught in both languages: no scaling, and no scaling back; `≥` for `>`; each of the
  four rectangles off by one; the count from the whole window; each argument rule loosened. One
  survived in C#, equivalent: without the `train = (0, 0)` check, `N = 0` makes the multiplier
  infinite and the same `ArgumentException` type is raised, with another message.
- 19 vectors from a stdlib generator: training cells found cell by cell, sums in rationals,
  hand-checked detections. 10 of them are error cases.
- Not built: 2-D versions of the ordered-statistic, greatest-of and smallest-of detectors.
