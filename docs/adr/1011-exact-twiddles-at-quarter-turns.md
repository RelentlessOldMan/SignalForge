# ADR 1011: Exact twiddles at quarter turns

Status: accepted, 2026-12-27.

## Context

C# computed each twiddle `e^{−jθ}` of its FFTs as `SinCos(θ)` of the angle as given. The double
nearest `π/2` is not `π/2`, so `cos` of it is about 6e-17, not 0. The deep review of the spectral
module found that the residuals this leaves change results:

- `fft([1, j, −1, −j])` had parts of 1.2e-16 at bins 1 and 3, where NumPy's bins are exact: 4 and 0.
- `welch_psd` of the same signal at 1e300 found `inf` at a bin that is exactly 0.
- `coherence` gave 1 where `Sxx = 0` makes it NaN.

## Decision

Each C# twiddle `e^{−jπp/q}` (the radix-2 factors and Bluestein's chirp) is computed from an
angle reduced by symmetry to `[0, π/4]`:

- Past `π`, it is the conjugate of the twiddle at `2π − θ`.
- Past `π/2`, its real part is negated from the twiddle at `π − θ`.
- At `π/4`, both parts are `√(1/2)`.
- Past `π/4`, its parts are swapped from `SinCos(π/2 − θ)`.

Every multiple of `π/2` is then exact, and the two parts at an odd multiple of `π/4` are equal
and correctly rounded, as in NumPy.

Python is unchanged: NumPy's transforms already gave these values.

## Consequences

- A test in each language covers `fft([1, j, −1, −j])` and the reviewer's `welch_psd` at 1e300.
  It also covers the eighth turns of an 8-point impulse, `±√(1/2)` in both parts. The C# test
  failed before. New vectors with no tolerance: `fft.quarter_turns` and `fft.eighth_turns`. Both
  failed in C# before.
- Bluestein (every length that is not a power of 2) still convolves through two FFTs that round.
  The reviewer's `coherence` input at `nperseg = 3` still gives 0.9999999999999998 where NumPy
  gives NaN. That stays open.
- Mutants: 2 of 5. The other three only change a rounding on this runtime:
  - The explicit `√(1/2)` at `π/4` survives because this runtime's `sin` and `cos` of the double
    `π/4` already round alike. The test still holds the branch on any runtime where they don't.
  - Dropping the reduction past `π/2` gives the same values to the bit.
  - Dropping the reduction past `π` is seen only by Bluestein's chirp, whose convolution rounds
    anyway.
