# ADR 0821: Levinson-Durbin on scaled lags

Status: accepted, 2026-12-14. It amends ADR 0149, from the review of ADRs 0141 to 0160.

## Context

`levinson` ran the recursion on the lags as given. The filter taps can exceed 1 (near 2 for poles
close to the unit circle), so `a[j]·r[m−j]` passed the largest double for lags near it: lags
`1.5·2^1023·(1, 15/16, 3135/4096, 536175/2^20)`, positive definite, raised "not positive
definite". On subnormal lags the products lost digits: `(5, 3, 1)·2^−1072` gave `k_2 = 3/13` for
`1/4`. Both languages did this.

## Decision

The lags are divided by `2^s`, `s` the exponent of their largest real or imaginary part, exactly.
The taps and reflection coefficients do not change with scale; the error is multiplied by `2^s`
once at the end, so it is 0 or subnormal only when the error itself is (ADR 0682 keeps that
underflow as genuine). Wherever no old product left the normal doubles, every output is the old
one to the bit.

## Consequences

- Two vectors by hand, checked by exact elimination: the huge lags above (`k = −15/16, 15/16,
  0`) and the subnormal ones (`k = −3/5, 1/4`, error `3·2^−1072`).
- Tests in both: lags scaled by `2^1003`, `2^−1054` and `2^−1072`, real and complex, give the
  unscaled taps and reflections exactly and the error times `2^j`.
