# ADR 0993: Phase noise steps past the doubles

Status: accepted, 2026-12-26.

## Context

`phase_noise` draws Gaussian steps of variance `σ² = 2π·(linewidth_hz/sample_rate)`. Both
arguments can be in range while `σ²` is not: a linewidth of 1 Hz at a sample rate of 5e-324
gives `σ = inf`, and every sample after the first came out NaN, in both languages. A deep review
of the channel module found it.

## Decision

A `σ` that is not finite is an `invalid_argument`, raised after `linewidth_hz` is checked and
before the seed, where the step is computed (the order of ADR 0988 is kept). It is raised even
for one sample, which draws no step, so the error does not depend on the length.

## Consequences

- Both languages change. A vector and the check-order tests in both pin it. Mutants 2 of 2.
