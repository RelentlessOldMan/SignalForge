# ADR 0897: The equalizer's phase loop past the doubles

Status: accepted, 2026-12-16.

## Context

`dfe_equalizer`'s phase loop (ADR 0073) adds `kp·φ + ν` to `θ` every output. With gains near
1e308 one step overflows `θ` to infinity. C# then took `cos θ` and `sin θ` as NaN and carried NaN
on through every later output, error and tap, as its carrier loops do. Python raised a math
domain error from `math.cos`, a `ValueError`, so a caller saw a refusal for arguments the
conventions accept. With pilots (ADR 0075) the slip correction also rounded `atan2(Im s, Re s)/σ`,
NaN by then, and Python's `round` raised there too. The extreme-scalar fuzz found it.

## Decision

As for the carrier loops (ADR 0895): Python takes the rotation as NaN when `θ` is past the
doubles, and a slip correction of NaN when `k` is NaN, as C# does. Finite phases are unchanged.
In decision mode a NaN output still refuses (ADR 0857) in both languages.

## Consequences

- Both languages give the same NaN outputs for any finite gains.
- New vectors `dfe_equalizer.phase_past_the_doubles` and `.pilot_slip_past_the_doubles` (by
  hand), and a test in each language.
