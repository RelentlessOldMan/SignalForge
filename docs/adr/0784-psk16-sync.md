# ADR 0784: 16-PSK carrier phase and carrier loop

Status: accepted, 2026-12-09.

## Context

16-PSK has a mapper and demappers (ADR 0782) and error rates (ADR 0783). It has no carrier
synchronization. 8-PSK has a phase estimator from the eighth power, block phases (ADR 0051) and
a decision-directed carrier loop (ADR 0048). 16-PSK can use the same three with one more doubling.

## Decision

- Three functions in `sync` (C# `Sync`):
  - `psk16_phase_offset(symbols)`;
  - `psk16_block_phases(symbols, block_symbols)`;
  - `psk16_carrier_tracking(symbols, kp, ki, *, phase=0)`.
- The phase is `φ = arg(Σ z¹⁶)/16`, in `(−π/16, π/16]`. `z¹⁶` is computed as `(((z²)²)²)²`
  after the exact power-of-two scaling the QPSK and 8-PSK estimators use. The true phase is
  `φ + m·π/8`.
- The block phases unwrap in steps of π/8:
  `φ_b = θ_b + (π/8)·round((φ_{b−1} − θ_b)/(π/8))`, rounding half to even.
- The carrier loop is the shared recurrence (ADR 0047) with the 16-PSK decision.
  - The decision is `p = ⌊atan2(r.im, r.re)/(π/8) + 1/2⌋ mod 16`, as in the hard demapper.
  - `d` is the table entry at `p`. The table's first quadrant is `(1, 0), (c, s), (h, h),
    (s, c)`, with `c = √(2 + √2)/2`, `s = √(2 − √2)/2` and `h = 1/√2`. The other quadrants are
    that quadrant turned by π/2, π and 3π/2. The square roots are correctly rounded, so both
    languages use the same numbers; `cos` and `sin` might not be.
  - The slope is `Kd = |z|`, exactly `|z|·sin(θ − φ)` without noise. The proportional lag is
    `asin(ω/(A·kp))`, below π/16, and the loop locks to a multiple of π/8.

## Consequences

- 22 vectors in a new `psk16_sync.json` from `generators/psk16_sync.py`, 8 of them errors.
  - The phase offsets and block phases are by hand. A rotated constellation's sixteenth power is
    `e^{j16φ}`, so the expected value is `φ` moved into the range.
  - The loop cases run the recurrence step by step in the generator, with the table built
    independently there. The one-symbol cases are checked against `sin` of the phase error.
- Tested in both languages:
  - the range, the modulus π/8 and the edges at ±π/16;
  - the scale, from 1e-200 to 1e150;
  - 8-PSK points read as 16-PSK;
  - the block ramp past π/16 and the short last block;
  - the detector, zero on the constellation and `A·sin(θ)` off it;
  - the exact proportional lag, and the integrator removing it;
  - tracking at 30 dB without errors;
  - the lock to a multiple of π/8;
  - bad arguments.
- Mutants 18 of 18.
- Not covered: 16-PSK in the `qpsk_link` (its modulation choice, the pilots and the ambiguity
  resolution).
