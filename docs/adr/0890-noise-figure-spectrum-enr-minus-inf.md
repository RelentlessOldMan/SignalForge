# ADR 0890: the noise figure spectrum rejects an ENR of -inf dB

Status: accepted, 2026-12-15.

## Context

`noise_figure_y_factor_spectrum` (ADR 0794) follows the scalar call's rules in every bin, and
the scalar call rejects an `enr_db` that is not finite. Python computes every bin at once and
falls back to the scalar call per bin only where a check fails. That fast path left the ENR
unchecked, on the grounds that a non-finite ENR makes F non-finite. At -inf dB, though, the ENR
is 0, and with a cold source below 290 K, `F = −Y(T_c/T₀ − 1)/(Y − 1)` is finite and positive.
Python returned a result where C# raised. A cross-language differential fuzz that put NaN or an
infinity into one element of each case's data found it.

## Decision

- Python's fast path also requires every `enr_db` to be finite. A bin that is not finite goes
  to the per-bin loop, which raises `bin i: enr_db must be a finite number`, as C# does.

## Consequences

- Both languages reject the same arguments.
- A new error vector, `noise_figure_y_factor_spectrum.enr_minus_inf`, at a cold source of 77 K,
  and a test in each language.
