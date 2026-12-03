# ADR 0707: CFAR multipliers up to the largest double

Status: accepted, 2026-12-02.

## Context

Ordered-statistic, greatest-of and smallest-of CFAR find their multiplier `α` by bisection, with
`hi` doubling from 1 until it is above the root (ADRs 0699, 0700). From `2^1023` the next
doubling is `+∞`, and that was taken as "`α` passes the doubles", so every root between `2^1023`
and the largest double, about `1.8e308`, was rejected: `os_cfar([v] × 3, 0, 1, 2, 1e−308)` raised,
though its end cells' `α = 1/pfa − 1 = 1e308` fits. And where an `α` of that size was accepted,
or a one-sided greatest-of or smallest-of cell took cell-averaging CFAR's `expm1(−ln pfa)`, the
threshold `α` times a scaled cell near 2 passed `2^1024` at the record's scale and came out `+∞`:
`go_cfar([1.9·2^−1000] × 3, 0, 1, 1e−308)` gave `+∞` at both ends, whose threshold is about
`1.8e7`. ADR 0706 said greatest-of could not reach that; it could.

## Decision

- The doubling's last step past `2^1023` is to the largest double. Only if `α` is still below the
  root there does it pass the doubles, `invalid_argument` as before. The bisection then runs
  between `2^1023` and the largest double unchanged, since `lo + (hi − lo)/2` cannot overflow.
- `os_cfar`, `os_cfar_2d`, `go_cfar` and `so_cfar` report their thresholds scaled back as
  `ca_cfar` does (ADR 0706): `α = m·2^j`, threshold `m·x` times `2^(j+e)`. Bit for bit as
  before wherever `α·x` is a normal double; detections are still compared with `α·x` at the scale.

## Consequences

- Tests in both languages: `os_cfar` (and `os_cfar_2d` on the same row) at rank 2 and
  `pfa = 1e−308`, with `α = 1e308` at the ends and `(α + 1)(α + 2) = 2/pfa` in the middle;
  `go_cfar` at `1e−308`, where `2/((1 + α)(2 + α)) = pfa` in the middle; `so_cfar` at `2e−308`,
  where `2/(2 + α) = pfa` gives `α = 1e308 − 2`. Each threshold within `1e−13` of the root times
  `1.9·2^−1000`; the existing too-small-`pfa` cases still raise.
- Mutants caught in both languages: the doubling to `+∞` (in Python a loop that never ends, caught
  by its timeout), the old `2^1023` limit, and each of the four callers bypassing the scaling back.
- 3 vectors, one each for `os_cfar`, `go_cfar` and `so_cfar`, `α` bisected in exact rationals
  and checked against the closed forms; the generators keep a threshold past `2^1000` exact and
  scale it before rounding, since it does not fit unscaled.
