# ADR 0778: D8PSK error rate theory

Status: accepted, 2026-12-08.

## Context

ADR 0774 added the D8PSK modem. DBPSK and DQPSK have AWGN curves (ADRs 0771, 0773); D8PSK had
none.

## Decision

- `d8psk_ser_theory(eb_n0_db)` and `d8psk_ber_theory(eb_n0_db)` in `metrics` (C# `Metrics`), Eb/N0
  from dB as for the other curves, `Es = 3·Eb`.
- `F(ψ)`, the probability that the differential phase lies beyond `ψ` on one side, is taken in
  Pawula's form: `(sin ψ / 4π)·∫_{−π/2}^{π/2} exp(−(Es/N0)(1 − cos ψ cos t)) / (1 − cos ψ cos t) dt`.
  It is evaluated by Simpson's rule on the 4096 panels the 8-PSK tail uses. At `Es/N0 = 0` it is
  exactly `(π − ψ)/2π`, so `−∞` dB gives ⅞ and ½ exactly.
- `Ps = 2·F(π/8)` and `Pb = ⅔·(F(π/8) + F(3π/8))`: the steps carry the 8-PSK Gray labels, so the
  mean bit distance is 1 to the next step and 2 to each one further, as in the 8-PSK formula.
- Pawula's form was chosen over Marcum's Q (used for the DQPSK vectors) because there are two
  angles, neither of which reduces DQPSK's integral to a single closed form.

## Consequences

- 18 vectors in a new `d8psk_theory.json` from `generators/d8psk_theory.py`. That generator takes
  `F` from the Fourier series of the phase difference instead: `|c_k|²`, where `c_k` comes from
  the single-phase density by the trapezoid rule. Before writing, the same series must reproduce
  the DQPSK vectors from Marcum's Q to 1e-11. The points run from −5 to 15 dB, where the series'
  absolute error near 1e-16 stays negligible. The limits are by hand.
- Tests in both: a Monte-Carlo run through the modem at 10 dB (BER and SER within 8%), the
  limits, a monotone curve, and its place against coherent 8-PSK and DQPSK; `SER/3 ≤ BER < SER`,
  and `BER ≈ SER/3` at high Eb/N0. 18 vectors and 2 tests fail on the old code.
- Mutants 12 of 12.
