# ADR 0975: The analytic signal's real part is the input; runners compare huge complex values part by part

Status: accepted, 2026-12-25.

## Context

`analytic_signal` computed `z = ifft(fft(x)·W)` and returned both parts of `z`, so `Re z` was
`x` only up to the FFT's rounding. At the largest double `M`, that rounding can pass the doubles:
C# `Spectral.AnalyticSignal([M, M, M, −M])` gave `Re z[0] = +∞`, and so did
`Modulation.SsbModulate`, which is built on it. Python's FFT happened to round-trip that input
exactly. Found by a deep review of the modulation module.

A vector for that input passed in C# anyway. Both conformance runners compared a complex value
as `|actual − expected| ≤ abs + rel·|expected|`, and `|M − Mj| = M√2` overflows to +∞, so the
bound accepted any result. Python's runner did the same when the expected value was a NumPy
complex, and raised `OverflowError` when it was a Python complex.

## Decision

- The analytic signal's real part is the input itself, both languages; only the Hilbert part
  comes from the transform. `Re z = x` exactly, as Marple's definition gives, so it cannot pass
  the doubles; `ssb_modulate` inherits it.
- Both runners compare a complex expected value part by part, each part against the same
  tolerance, when a part is larger than `2^1022` (its magnitude may pass the doubles) or not
  finite; otherwise by magnitude as before.

## Consequences

- Results move by at most the FFT's rounding in the real part, which every existing vector's
  tolerance already covers.
- 2 vectors (`analytic_signal` and `ssb_modulate` of `[M, M, M, −M]`), a selftest case both
  runners must fail (an expected value `M − Mj` far from the result), and the Python test of the
  real part now exact, also for `ssb_modulate`; mutants 4 of 4.
