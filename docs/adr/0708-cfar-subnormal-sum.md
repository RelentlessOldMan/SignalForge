# ADR 0708: CFAR thresholds from a subnormal training sum

Status: accepted, 2026-12-03.

## Context

ADR 0706 reports each CFAR threshold as `m·S` times `2^(j+e)`, with the multiplier split as
`k = m·2^j`. It says this is `k·S` exactly wherever `k·S` is a normal double. That is false
when the training sum `S` is itself subnormal at the scale: `m·S` is then subnormal too and
rounds to a few bits, though `k·S` is normal. `ca_cfar([0, 3·2^−1074, 0, 0, 1], 0, 1, 1e−30)`
gave cell 0 a threshold of `1.253e−293` in Python and `1.566e−293` in C#, against
`(1/pfa − 1)·3·2^−1074 = 1.482e−293`. The two languages also differed, since Python's `m` is
in `[1/2, 1)` and C#'s in `[1, 2)`. All six CFAR detectors share the helper. Detections were
right, since the comparisons use `k·S` at the scale. A review of 2026-12-03 found it.

## Decision

- `S` is split the same way, `S = m_S·2^(j_S)`, and the threshold is `m·m_S` times
  `2^(j+j_S+e)`. `m·m_S` is a normal double in a fixed binade, so it rounds as `k·S` does
  wherever `k·S` is normal; the only other rounding is the last scaling, where the threshold
  itself is subnormal. Python takes both mantissas in `[1/2, 1)`, C# both in `[1, 2)`; the
  products differ by exactly 4, so the results are the same.
- A zero `S` gives 0; C# returns it directly, as `ILogB(0)` is not an exponent.

## Consequences

- A probe of 200,000 random `k`, `S` (down to `2^−1074`) and `e` across `±1100`, against exact
  rationals: the old form was wrong in 6,873, by up to about 25 %; the new form in 22, each a
  subnormal threshold off by one unit, and equal to `k·S` times `2^e` wherever `k·S` is normal.
- Tests in both languages, one per detector, failing before the fix; 6 vectors, one per op,
  with expected values in rationals.
