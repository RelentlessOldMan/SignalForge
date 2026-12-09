# ADR 0777: 256-QAM error rate theory

Status: accepted, 2026-12-08.

## Context

ADR 0776 added the 256-QAM modem without its AWGN curves. 16-QAM and 64-QAM have exact BER and SER
functions (ADR 0037, ADR 0052), and a link test at 256 points needs the same.

## Decision

- `qam256_ber_theory(eb_n0_db)` and `qam256_ser_theory(eb_n0_db)` in `metrics` (C# `Metrics`),
  Eb/N0 in dB taken as for the other curves: NaN refused, `−∞` gives the fair-guess rates, `+∞`
  gives 0.
- `k = 8`, `r = √(4·Eb/N0/85)`: half the spacing `1/√170` over `√N0`, with `Es = 8·Eb = 1`.
- BER: `(15e(r) + 14e(3r) − e(5r) + 5e(9r) + 4e(11r) − 5e(13r) − 4e(15r) + 5e(17r) + 4e(19r)
  − 3e(21r) − 2e(23r) + e(25r) − e(29r))/64`, `e = erfc`. This is the square-QAM bit error sum
  for `√M = 16`, written out. The coefficients were counted from the Gray 16-PAM decision
  intervals; the same count gives the shipped 64-QAM coefficients (7, 6, −1, 1, −1)/24. They sum to
  32, so the BER is ½ at `Eb/N0 = 0`, and the leading term is the usual `(15/64)·erfc(r)`.
- SER: `p = (15/16)·erfc(r)` per axis, `Ps = p·(2 − p)`.

## Consequences

- 20 vectors added to `qam256.json` by `generators/qam256.py`. The closed form at seven levels from
  −20 to 24 dB is checked in the generator against the Gaussian integrated over the 16-PAM decision
  intervals (Simpson with a Richardson step, agreeing to 1e-10). The limits are by hand.
- Tests in both: a Monte-Carlo run through the modem at 16 dB (BER and SER within 5%), the
  limits, monotone in Eb/N0, above 64-QAM, and `Pb ≈ Ps/8` at high Eb/N0. The 20 vectors fail on
  the old code.
- The −20 and −10 dB points were added after the mutant on the last term survived the first
  vectors: at 0 dB and above, the far terms are below double precision.
- Mutants 10 of 10.
