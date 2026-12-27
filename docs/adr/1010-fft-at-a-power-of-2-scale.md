# ADR 1010: The FFT at a power-of-2 scale

Status: accepted, 2026-12-27.

## Context

A deep review of the spectral module found that both languages' transforms overflow on the way
to a result that is a double:

- C#'s Bluestein FFT (every length that is not a power of 2) convolves through two power-of-2
  FFTs, and sums about `4n²` times the input before dividing. `fft([1.5e308, 0, 0])` was NaN
  in every bin, where it is 1.5e308. `wigner_ville`, which transforms its kernel rows, inherited
  the NaN.
- Both inverses summed before the `1/N`. `ifft([1e308] * 3)` was `[inf, −inf, −inf]` in Python
  and NaN in C#, where it is `[1e308, 0, 0]`.
- NumPy's forward FFT sums pairs of inputs first. A Wigner row whose two lag terms add up past
  the doubles became infinite in every bin, though only one bin is.

## Decision

`fft`, `ifft` and the Wigner rows go through one transform. It first multiplies each row by the
power of 2 that brings its largest real or imaginary part into [1, 2), as `evm` does (ADR 0634).
It then transforms the row and, for the inverse, applies `1/N`. Last, it multiplies by the
inverse power of 2. Multiplying by a power of 2 is exact unless it overflows or underflows, so
any result that fit before is the same to the bit. A row with a non-finite part is left as it
is. The C# transform is shared by every C# caller.

## Consequences

- Tests in each language cover:
  - an impulse of 1.5e308 and a constant of 1e308 at lengths 2, 3, 5, 6, 8 and 1009;
  - the smallest impulse;
  - two Wigner inputs near 1e308, one of them past the doubles at a single bin.

  All of them failed before in both languages, except the real Wigner input in Python. NumPy's
  forward transform held up on that input.
- New vectors: `fft.impulse_near_the_top_n3` and `_n5`, `ifft.constant_near_the_top_n3`,
  `ifft.smallest_in_every_bin`, `wigner_ville.near_the_top` and `past_the_top_at_one_bin`.
- Mutants: 5 of 5. The one that took the Wigner rows back to `np.fft.fft` survived at first, and
  the input past the top at one bin was added for it.
- The other Python transforms (`welch_psd`, `stft` and the rest) still call `np.fft` directly.
  They square or window first, and are left open.
