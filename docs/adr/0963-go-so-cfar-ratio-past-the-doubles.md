# ADR 0963: smallest-of CFAR with a ratio's divisor past the doubles

Status: accepted, 2026-12-21.

## Context

`_go_so_log_pfa` sums the series of the greatest-of and smallest-of false-alarm probability in
logs, each step the log of `(u + j − 1)·v / (j·(u + v + a))`. ADR 0707 let the multiplier `a` pass
`2^1023`. Then `j·(u + v + a)` is +∞ from `j = 2` on, the ratio is 0, and Python's `math.log(0)`
raises `ValueError: math domain error`, while C#'s `Math.Log(0)` is −∞ and the term drops out. A
review found `so_cfar([1.0]*7, 0, 3, 1e-308)` raising in Python and returning thresholds in C#
(within 353 ulps of an 80-digit reference).

## Decision

The log of a ratio that is 0 is −∞ in Python too, as in C#. Such a term is under `e^−700` of the
first one, so dropping it changes nothing a double can hold.

## Consequences

- Vector `so_cfar.huge_multiplier_uneven` (one cell on one side and three on the other, pfa
  `1e-308`) raised in Python before.
- No other vector changes.
