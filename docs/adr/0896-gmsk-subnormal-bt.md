# ADR 0896: GMSK and GFSK at a subnormal BT

Status: accepted, 2026-12-16.

## Context

`gmsk_modulate` and `gfsk_modulate` (ADRs 0861, 0864) tabulate the phase pulse only where it is
neither 0 nor 1: offsets from `−14/c·sps` to `(1 + 14/c)·sps`, clamped to the signal. For a
`bt` below about 1e-309, `c = 2π·bt/√(ln 2)` is so small that `14/c` overflows to infinity.
Python then raised `OverflowError` from `math.floor(-inf)`; that is not a `ValueError`, so the
Python conformance runner itself crashed on the new vector. C# compared the infinite bound in
floating point before converting, so the clamp won and the result was right. A cross-language
differential fuzz that set scalar arguments to extremes such as `5e-324` found it.

## Decision

- Python compares each bound with its clamp first, and takes `floor` or `ceil` only when the
  bound is inside the signal, as C# does in effect. Every finite bound gives the old result,
  bit for bit.
- The generator's 60-digit closed form `H(x) = x·Φ(cx) + ϕ(cx)/c` cancels two terms near `1/c`
  at such a `c`, and it gave phase 0, so the new vectors are by hand: `2q` is ½ to within
  `c·|τ|`, and the phase is `π·h·Σa/2` at every sample.

## Consequences

- Every positive finite `bt` works in both languages.
- New vectors `gmsk_modulate.bt_subnormal` and `gfsk_modulate.bt_subnormal` (by hand), and a
  test in each language.
