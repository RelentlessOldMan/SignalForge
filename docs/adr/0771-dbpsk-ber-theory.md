# ADR 0771: DBPSK BER theory

Status: accepted, 2026-12-08.

## Context

ADR 0770 added differential BPSK and QPSK detection. Every other detector in the library has a
theoretical error rate to measure it against; DBPSK had none.

## Decision

- `dbpsk_ber_theory(eb_n0_db)` in `metrics` (C# `Metrics.DbpskBerTheory`): `½·exp(−Eb/N0)`, the
  exact bit error rate of binary DPSK with the differential detector in AWGN (Proakis, *Digital
  Communications*). Eb/N0 comes from dB as for the other curves: NaN refused, `−∞` dB gives ½,
  an overflow is infinite and gives 0.
- No `dqpsk_ber_theory` yet: Gray DQPSK's exact rate needs Marcum's Q function, which the
  library does not have. It can come with it as a new function.

## Consequences

- 11 vectors added to `dpsk.json` by `generators/dpsk.py`, 1 of them an error, the values taken
  in 60-digit decimal and rounded once, with `1/(2e)` checked by hand.
- Tested in both: the limits, a falling curve, equality with binary noncoherent FSK at twice the
  Eb/N0 (to 1e-12), lying above coherent BPSK, and a 250 000-bit Monte-Carlo run through
  `dbpsk_modulate`, AWGN and `dbpsk_demodulate` at 5 dB. 2 Python tests and 11 vectors fail on
  the old code.
- Mutants 6 of 6.
