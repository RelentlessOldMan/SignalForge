# ADR 0999: Mel and ERB at subnormal values

Status: accepted, 2026-12-26. It amends ADR 0831.

## Context

ADR 0831 says tiny values keep their digits on the HTK mel and ERB scales. A deep review of the
units module found that this fails among the subnormals, in both languages. The first quotient
(`f/700`, `m·ln 10/2595`, `4.37 f/1000`, `E·ln 10/21.4`) rounded on the subnormal grid before
it was multiplied up:

- `hz_to_mel(1e-321)` gave 0 for 1.606e-321; every input below about 1.7e-321 gave 0.
- `mel_to_hz(1e-320)` was 11% high.
- `erb_rate_to_hz(1e-320)` was 50 steps off, and `hz_to_erb_rate(1e-310)` lost digits.

## Decision

`hz_to_mel` (HTK), `mel_to_hz` (HTK), `hz_to_erb_rate` and `erb_rate_to_hz` take an argument
below `2^-1000`, multiply it by `2^600`, compute, and multiply the result by `2^-600`. Both
scalings are exact, except for the last one's single rounding of a subnormal result. Below
`2^-400` each function is linear to a part in `2^400`, so the scaled value is the true one. From
`2^-1000` the results are unchanged bit for bit. Python scales with a per-element exponent, so
large values in the same array are never scaled.

## Consequences

- Twelve vectors in `mel_scale.py` and `erb_scale.py`, from 700-digit decimals of the
  definitions, with one subnormal step of absolute tolerance. Seven failed before the change.
- Mutants 13 of 13.
