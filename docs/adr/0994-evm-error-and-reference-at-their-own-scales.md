# ADR 0994: EVM error and reference at their own scales

Status: accepted, 2026-12-26.

## Context

ADR 0634 brought both records to one power of 2, set by their largest part, before squaring. That
keeps the ratio exact when the error and the reference are about the same size as that part, but
not when either is far smaller. A deep review of the metrics module found, in both languages:

- `evm([1 + 1e-160j], [1])` gave an rms of 9.99994e-161, not 1e-160: the error's square was
  subnormal.
- An error near 1e-176 against a unit reference gave rms 0 and `rms_db = −∞`, the result for a
  perfect match, while `peak` was right.
- `evm([1e10], [1e-150])` gave rms `inf` where it is 1e160, and `evm([1e10], [1e-160])` refused
  the reference as having no power, where the rms is 1e170.

## Decision

The error `e = measured − reference` and the reference are each brought by their own power of 2
to a largest part in [1, 2), each set of squares summed there, and

`rms = √(Σ|e|²/Σ|reference|²)·2^shift`, `peak = max|e|/√(mean|reference|²)·2^shift`,
`rms_db = 10·log10(Σ|e|²/Σ|reference|²) + shift·20·log10 2`,

the power of 2 put back exactly, so `rms` and `peak` underflow or overflow only where the true
values do, and `rms_db` is finite unless the match is perfect. Where a part reaches 2^1023,
`measured − reference` could overflow, so it is taken as `measured/2 − reference/2` and the 2
put back in `shift`; the halving is exact for every part that matters next to 2^1023.
The reference is refused only when it is all zeros. Past the doubles `rms` and `peak` are
infinite (Python's `ldexp` overflow becomes infinity, as C#'s `ScaleB` gives).

## Consequences

- Both languages change. ADR 0634's limitation (a reference more than about 2^500 smaller than
  the measured symbols) is gone.
- Seven vectors from exact rationals of the input doubles; five fail on the old code, and two
  (a difference past the doubles, a peak tie) pin behaviour the change must keep. Mutants 13 of 13.
