# ADR 0783: 16-PSK error rates

Status: accepted, 2026-12-09.

## Context

16-PSK has a mapper and demappers (ADR 0782) but no error-rate theory. 8-PSK's theory
(ADR 0037) uses the received phase's tail `T(ψ)` in Pawula's form. The same tail gives 16-PSK's
rates.

## Decision

- Two functions in `metrics` (C# `Metrics`): `psk16_ser_theory(eb_n0_db)` and
  `psk16_ber_theory(eb_n0_db)`. They cover Gray 16-PSK with coherent hard decisions in AWGN, with
  `Es = 4·Eb` and Eb/N0 taken from dB as for the other theories.
- The SER is `Ps = 2·T(π/16)`.
- The BER is exact for the Gray labeling of ADR 0782. The mean Hamming distance from a point to the
  point `d` sectors away is 1, 2, 2, 2, 2.5, 3, 2.5 and 2 for `d` = 1 to 8, in either direction.
  - Sector `d` has probability `T((2d − 1)π/16) − T((2d + 1)π/16)` on each side, and sector 8
    has `2·T(15π/16)`.
  - Weighing the sectors and telescoping gives
    `Pb = T₁/2 + T₃/2 + (T₉ + T₁₁ − T₁₃ − T₁₅)/4`, with `Tⱼ = T(jπ/16)`.
  - The terms for `T₅` and `T₇` cancel, because the weights 2, 2, 2 are flat from `d = 2` to 4.
- The integral is the shared `T`: Simpson's rule on 4096 panels. Both languages run the same code
  path as 8-PSK.

## Consequences

- 24 vectors in a new `psk16_theory.json` from `generators/psk16_theory.py`, 2 of them errors.
  - The generator integrates the received phase's density over each of the 16 sectors (Simpson
    with a Richardson step, erfc from Python's math module).
  - It counts the Hamming distances by brute force over all 16 points.
  - It does not use Pawula's form or the telescoped sum. The two agree to 4e-13.
  - It also checks the nearest-neighbour approximation at 16 to 24 dB.
- Tested in both languages:
  - the limits, monotonicity and NaN;
  - `Ps/4 ≤ Pb ≤ Ps`, and both rates above 8-PSK's;
  - `erfc(√(Es/N0)·sin(π/16))` and a quarter of it at 16 and 20 dB;
  - Monte-Carlo runs through the modem at 2 dB (where the second sector carries a tenth of the bit
    errors) and at 12 dB.
- Mutants 16 of 16.
- Not covered: Differential 16-PSK, and 16-PSK in fading.
