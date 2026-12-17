# ADR 0942: the normalized equalizer step at the ends of the doubles

Status: accepted, 2026-12-17.

## Context

The LMS, decision-feedback, constant-modulus and multimodulus equalizers all take the step
`w_i ← w_i + (μ/P)·e·conj(u_i)` with `P = Σ|u_i|²`. `P` leaves the doubles long before the
samples do: at samples near `1e-160` it underflows (or is subnormal), `μ/P` is infinite and every
tap went NaN; near `1e160` it overflows, `μ/P` is 0 and the LMS and DFE taps never moved. The
equalizer itself is scale-free (samples and references times `s` give the same taps and outputs
times `s`), so neither result was the recurrence's.

## Decision

- The step is computed on the regressor times `2^-k`, `k` the exponent of its largest real or
  imaginary magnitude (the decision-feedback equalizer takes one `k` over the forward and
  feedback regressors together). With `u' = u·2^-k`, `P' = Σ|u'_i|²` and
  `f = ((μ/P')·e)·2^-k`, the update is `w_i ← w_i + f·conj(u'_i)`. Powers of two scale exactly,
  so this is the old step bit for bit wherever nothing over- or underflows, and the gate `P' > 0`
  is `u ≠ 0`.
- A part of `f` past the doubles is the infinity of its sign, as `Math.ScaleB` gives; Python's
  `math.ldexp` raises there, so it is caught. The taps then diverge as the recurrence would.
- The constant-modulus and multimodulus errors still overflow for outputs near `1e154` and up
  (`|y|²` or `y²` past the doubles), and a huge `modulus` can drive the taps past the doubles.
  That is the recurrence itself diverging, so it gives NaN without raising, as ADR 0895 decided
  for loops; the conventions say so.
- The RLS update is unchanged: its matrix carries the scale. In the decision-feedback
  equalizer's RLS mode it shares the gate, which is now `u ≠ 0`, so a regressor whose `P`
  underflowed to 0 is no longer skipped.
- The vector generators run the same scaled step. New by-hand vectors: CMA and MMA on one tap and
  samples of `2^-540` (`w_n = 1.1^n` and `1.05^n`), and LMS and DFE on one tap at step 1 from 0
  for samples of `2^-540` and `2^540` (`w = 2^-k` exactly, then no error).

## Consequences

- Every existing vector and link report is unchanged.
- A regressor whose parts span more than about `2^1022` loses its smallest parts to the scaling;
  their share of the update was already below the doubles' resolution of the taps.
