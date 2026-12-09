# ADR 0770: Differential PSK

Status: accepted, 2026-12-08.

## Context

Every PSK detector in the library is coherent: it needs the carrier phase, which the phase
estimators and loops supply up to an ambiguity of a quarter or eighth turn. Differential PSK puts
the bits in the phase change between symbols, so a receiver with no phase reference, or one left
with that ambiguity, still recovers them. It was missing.

## Decision

- Four functions in `modulation` (C# `Modulation`): `dbpsk_modulate(bits)`,
  `dqpsk_modulate(bits)`, `dbpsk_demodulate(symbols)` and `dqpsk_demodulate(symbols)`.
- The modulators lead with a reference symbol 1, so `N` bits give `N + 1` symbols (DQPSK: `2N`
  bits). DBPSK multiplies by `1 − 2·b`. DQPSK turns by a Gray step of quarter turns per bit pair,
  MSB first, `00 → 0`, `01 → 1`, `11 → 2`, `10 → 3`, so neighbouring steps differ in one bit.
  The symbols are taken from a table of `1, j, −1, −j` by the step count modulo 4, so every one
  is exact and every zero part is +0, with no rounding from `exp`.
- The detectors form `y[n]·conj(y[n−1])` from samples each first scaled by the power of 2 that
  puts its larger part in [1/2, 1), the FM discriminator's scaling (ADR 0764), so no product
  overflows or underflows on its way to the decision. DBPSK decides bit 1 where the real part is
  negative. DQPSK takes the nearest quarter turn by comparing `|re|` and `|im|`, a tie going to
  the lower step (`k = 0` over `1`, `2` over `3`); a zero sample makes both products 0, a tie at
  `k = 0`, bits `00`, whatever the zeros' signs. No `atan2`, so the two languages agree exactly.
- Hard decisions only. Soft differential detection and the π/4-DQPSK variant are left until
  something needs them; they would be new functions, so nothing here closes them off.
- At least 1 symbol and all finite; 1 symbol gives no bits.

## Consequences

- 25 vectors in a new `dpsk.json` from `generators/dpsk.py`, 8 of them errors. The symbols come
  from counting quarter turns in integers, the bits from the product in exact fractions; each
  case decides with a wide margin or ties exactly, and the extremes are where unscaled doubles
  would overflow or underflow.
- Tested in both: exact symbols and +0 zero parts, the round trip under any constant phase and
  under scales from 2^−1070 to 7e300, a slow phase drift with per-symbol amplitudes over 2^±500,
  the detector against the plain complex product on random samples, ties, zeros and the argument
  rules. 18 Python tests and the 25 vectors fail on the old code; the C# tests do not compile.
- Mutants 19 of 19.
