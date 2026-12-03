# ADR 0706: CFAR thresholds scaled back from the multiplier's mantissa

Status: accepted, 2026-12-02.

## Context

`ca_cfar` and `ca_cfar_2d` take a power whose largest value is past `2^±200` at the scale
`2^−e` that brings it into `[1, 2)` (ADRs 0697, 0704). They formed each threshold `k·S` there and
multiplied it by `2^e`. With a record scaled up (`e < 0`) and a multiplier near the top of the
doubles, `k·S` passed `2^1024` at that scale although `k·S·2^e` is small:
`ca_cfar([1.9·2^−1000] × 3, 0, 1, 1e−308)` gave `+∞` at the ends, whose threshold is about
`1.8e7`, in both languages. Detections were right, since no cell is above either value.

## Decision

- Each threshold is reported as `m·S` times `2^(j+e)`, with `k = m·2^j` split exactly
  (`frexp` in Python, `ILogB` in C#, whose `m` is in `[1, 2)`; the result is the same). `m·S` is
  below `2N`, so it never overflows, and the one scaling gives `+∞` only past the doubles.
- Where `k·S` is a normal double, `m·S·2^j` is `k·S` exactly, so the thresholds are bit for bit
  as before. A probe of 99,709 random products with `e` across `±1100` found no difference.
  (Wrong where `S` is subnormal at the scale: `m·S` is then subnormal and rounds there, though
  `k·S` is normal; the probe drew no such `S`. ADR 0708 splits `S` the same way.)
- The comparisons are still made with `k·S` at the scale, where an infinite product is above
  every cell, as the threshold it stands for is.
- Greatest-of and smallest-of CFAR multiply the same way, but cannot reach this yet: a one-cell
  side needs `pfa < 2^−1023`, where the two-sided middle cells' multiplier passes `2^1023` and is
  rejected first. Ordered-statistic CFAR's `α` is at most `2^1023` and its cell below 2.
  (Wrong for greatest-of, whose middle `α` there is only about `1.4e154`: its ends reached this
  and gave `+∞`. ADR 0707 applies the same scaling back to all of them.)

## Consequences

- Tests in both languages, 1-D and 2-D: the record above is finite at the ends and in the
  middle, within `1e−13` of `(1/pfa − 1)·1.9·2^−1000` and `2(1/√pfa − 1)·3.8·2^−1000`, and the
  same values unscaled stay `+∞`.
- Mutants caught in both languages: the helper scaling `k·S` back, and each caller bypassing it.
- 2 vectors, one per op, with expected values in rationals from the multiplier.
