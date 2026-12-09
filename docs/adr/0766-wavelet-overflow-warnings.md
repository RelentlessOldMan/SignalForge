# ADR 0766: Wavelet results past the doubles without a warning

Status: accepted, 2026-12-08. Amends [ADR 0747](0747-wavelet-denoise-top-960.md) and, in Python
only, the wavelet transforms of ADRs 0736 to 0762.

## Context

[ADR 0685](0685-scale-back-overflow.md) decided that a result scaled back past the doubles is
`±inf` without NumPy's overflow warning: under warnings-as-errors the warning is an exception on
valid input. Its probe ran once, and nothing kept it running. The wavelet transforms added since
(`dwt`, `idwt`, `swt`, `iswt`, `dwt2`, `idwt2`, `swt2`, `iswt2` and every function built on
them) scale back with a bare `np.ldexp`, and `dwt` sums its taps without a guard. ADR 0747
recorded the warning as the behaviour ("Python warns"), and nine tests asserted it.

The same probe, every vector case with warnings as errors, found 23 cases that warned, all in
`dwt.json`. Eleven of them expect `invalid_argument`: there the warning is raised from inside the
transform, before the check that refuses an intermediate level past the doubles, so under
warnings-as-errors the caller gets a `RuntimeWarning` instead of the `ValueError` the vector
names.

## Decision

- The eight sites (`dwt`'s sums and scale-back, `idwt`, `dwt2`, `idwt2`, and the `swt`,
  `iswt`, `swt2` and `iswt2` steps) run under `np.errstate(over="ignore")`. The values are
  unchanged; only the warning is gone. C# has no warning: `Math.ScaleB` already gives `±∞`.
- So the rule cannot lapse again, Python's tests make every `RuntimeWarning` an error
  (`filterwarnings` in `pyproject.toml`), and the vector test makes every warning an error.

## Consequences

- The nine tests that asserted the warning now assert there is none, with the same values.
- The whole Python suite passes with `-W error::RuntimeWarning`; on the old code 33 tests fail:
  the 23 vectors, the 9 dwt tests and the conformance report test, which runs every vector.
- Each guard, set back to warn, fails the tests (mutants 8 of 8).
- ADR 0747's "Python warns (NumPy's overflow warning)" no longer holds; the `wavelet_denoise`
  docstring says so.
