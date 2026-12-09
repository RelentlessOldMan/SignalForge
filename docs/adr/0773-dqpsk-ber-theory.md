# ADR 0773: DQPSK BER theory

Status: accepted, 2026-12-08.

## Context

ADRs 0770 and 0772 added DQPSK and π/4-DQPSK detection, and ADR 0771 the DBPSK error rate. Gray
DQPSK's exact rate, `Q1(a, b) − ½·I0(ab)·exp(−(a² + b²)/2)` with `a² = 2γ(1 − 1/√2)` and
`b² = 2γ(1 + 1/√2)`, was left for later because the library has no Marcum Q function.

## Decision

- `dqpsk_ber_theory(eb_n0_db)` in `metrics` (C# `Metrics.DqpskBerTheory`), for DQPSK and
  π/4-DQPSK alike (their decision regions are the same up to a turn of π/4).
- No Marcum Q. Simon and Divsalar's single-integral form of `Q1 − ½·I0·exp`, with `ζ = a/b =
  √2 − 1` here, simplifies to `(1/4π)∫_{−π}^{π} exp(−γ(2 + √2·sin θ))/(√2 + sin θ) dθ`. The
  integrand is smooth and periodic, so the trapezoid rule on 4096 equal steps converges
  exponentially: it agrees with the series below to rounding at every Eb/N0 where the result is a
  normal double. 64 steps would do at 0 dB; 4096 keeps it exact past 30 dB, where the result
  underflows anyway.
- Eb/N0 comes from dB as for the other curves. An infinite Eb/N0 needs no special case: the
  exponent's factor is at least 2 − √2, so every exponential is 0.

## Consequences

- 14 vectors added to `dpsk.json` by `generators/dpsk.py`, 1 of them an error. The values come
  from Marcum's Q and I0 written as series of positive terms in 90-digit decimal, independent of
  the libraries' integral. The tolerance is rel 1e-12, because `exp` rounds to about 2γ ulps of
  its result.
- Tested in both: the limits, a falling curve, and DQPSK lying between DBPSK at the same Eb/N0
  and DBPSK 3 dB lower from 3 dB up. A 250 000-bit Monte-Carlo run at 6 dB through both the DQPSK
  and the π/4-DQPSK modems lands within 1 % of the curve. 3 Python tests and 14 vectors fail on
  the old code.
- Mutants 9 of 10. The 10th, cosine for sine, is equivalent: with 4096 steps the cosine samples
  are the same set as the sine samples.
