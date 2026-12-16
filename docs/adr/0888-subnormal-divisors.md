# ADR 0888: group delay and the amplifiers' unit phasor on subnormal input

Status: accepted, 2026-12-15.

## Context

NumPy divides by a complex or real divisor by taking its reciprocal first, which is past the
doubles for a subnormal divisor. Three Python functions divided that way:

- `fir_group_delay` and `sos_group_delay` take `τ = Re(R/P)` (ADR 0028). For taps near
  2^-1070, `P` is subnormal and the quotient came back infinite.
- `rapp_amplifier` above the knee and `ghorbani_amplifier` (ADR 0646) take the unit phasor
  `x/r`. For a subnormal `r` it came back NaN.

C# divides `Complex` by `double` part by part and was right for the amplifiers. For group delay
C# gave finite but wrong delays (1.11 for 1.0869): the products `c_n·e^(−jωn)` of subnormal taps
round to whole multiples of 2^-1074. A cross-language differential fuzz (every vector case with
its data scaled by 2^-1060, Python's result checked by the C# runner) found it.

## Decision

- Group delay, in both languages: the exact rescale of ADR 0883 also applies when `Σ|c_n|` is
  below 2^-968. `P`, `R` and `Σ|c_n|` are then taken again of `c_n·2^(−m)`, with `2^m` just
  above the largest `|c_n|`. The scaling is exact, so `τ` and the NaN test are unchanged and
  every other input gives the same result bit for bit.
- The amplifiers, in Python: `x/r` is taken part by part, as C# does. A normal sample can move
  by an ulp at most.

## Consequences

- Subnormal taps give the same delay as the same taps times any power of two.
- Subnormal samples give the right amplitude and phase.
- New vectors cover all four functions with whole numbers times 2^-1070, which are exact as
  subnormals: `fir_group_delay.subnormal_symmetric`, `sos_group_delay.subnormal_numerator`,
  `ghorbani_amplifier.subnormal` and `rapp_amplifier.subnormal_drive`.
