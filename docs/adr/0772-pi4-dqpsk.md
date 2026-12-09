# ADR 0772: π/4-DQPSK

Status: accepted, 2026-12-08.

## Context

ADR 0770 added DBPSK and DQPSK. π/4-DQPSK (the IS-54, TETRA and PDC modulation) is DQPSK with
the steps turned by an eighth turn, so the signal never passes through zero and the symbols
alternate between two QPSK constellations. Without it there was no way to make or detect it.

## Decision

- `pi4_dqpsk_modulate(bits)` in `modulation` (C# `Modulation.Pi4DqpskModulate`): `s[0] = 1`, then
  each bit pair (MSB first) turns the last symbol by `00 → +π/4`, `01 → +3π/4`, `11 → −3π/4`,
  `10 → −π/4`. The phase is counted in eighth turns modulo 8 and the symbols come from a table of
  the eight points with `±√½` correctly rounded and exact `0` (+0) and `±1` elsewhere, so both
  languages give the same bits for every sample.
- `pi4_dqpsk_demodulate(symbols)` (C# `Pi4DqpskDemodulate`): on the same power-of-2-scaled
  product `z = y[n]·conj(y[n−1])` as DQPSK, the first bit is 1 where `Im z < 0`, the second where
  `Re z < 0`. With the steps at odd eighth turns those are the sign tests, with no rotation and no
  `atan2`; a zero part decides 0.
- The table is the common IS-54 one; other standards' labels are a bit-pair permutation the
  caller can apply.

## Consequences

- 13 vectors added to `dpsk.json` by `generators/dpsk.py`, 4 of them errors; the symbols checked
  by hand and the detections decided on exact fractions of the input doubles.
- Tested in both: the symbols against the table and their alternation between axes and diagonals,
  no −0 parts, round trips under a constant phase at three scales from subnormal to 7e300, a phase
  drift with power-of-2 amplitude swings, and detection of random samples against the plain
  product. 8 Python tests and 13 vectors fail on the old code; the C# tests do not compile on it.
- Mutants 11 of 11.
