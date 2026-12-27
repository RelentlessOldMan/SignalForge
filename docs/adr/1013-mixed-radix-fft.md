# ADR 1013: A mixed-radix FFT in C#

Status: accepted, 2026-12-27.

## Context

C# transformed every length that is not a power of 2 with Bluestein's algorithm, a convolution
through two power-of-2 FFTs. Where NumPy's bins are exactly 0, Bluestein leaves rounding
residuals of about 1e-16. The deep review of the spectral module found that these residuals
change results:

- `coherence` of `[1, 1, 1, 1]` and `[1, 0, 0, 1]` at `nperseg = 3` gave 0.9999999999999998
  at bin 1, where `Sxx = 0` makes it NaN.
- `fft([1, 1, 1])` had parts of 5.6e-17 at bins 1 and 2.

NumPy (pocketfft) factors the length. It has butterflies for small primes, with correctly
rounded constants, and uses Bluestein only where that is cheaper.

## Decision

C# lengths that are not a power of 2 use a mixed-radix decimation in time:

- The smallest prime factor `p` is split off, and the `p` sub-transforms of length `m = n/p`
  are computed recursively (radix 2 once `m` is a power of 2).
- Each output group `j` multiplies sub-transform `r` by `e^{−j2πrj/n}`. A `p`-point DFT
  follows, in which the roots `r` and `p − r` are exact conjugates. Each such pair is summed as
  `Re(w)·(a + b) + j·Im(w)·(a − b)`.
- A length whose smallest prime factor is above 64 still goes to Bluestein, so the cost stays
  at most about `64·n` per level.

The twiddles (ADR 1011) are now correctly rounded at every angle in `[0, π/4]` that lengths
with prime factors 2, 3 and 5 reach: π/4, π/5, π/6 and π/10. Their values come from closed
forms: `√(1/2)`, `(1 + √5)/4` and `√3/2`, with the sines from those. `sin π/6` from the
rounded π is 0.49999999999999994, and `sin π/10` is one ulp off. Either would leave a residual
at length 3 or 5.

Python is unchanged: NumPy is the reference.

## Consequences

- At lengths 3, 5, 6, 9, 12, 15 and 30, a constant (1, j or −2) now gives exactly 0 in every
  bin but DC in C#, as in NumPy. At lengths such as 7, 125 or 1000, NumPy itself leaves residuals,
  and so does C#.
- Tests in each language cover those lengths and the coherence case above. Python checks NumPy,
  and the C# tests failed before.
- Rerunning the review's fuzzed inputs, the C# mismatches in `fft` went from 12 to 0. Those in
  `coherence`, `cross_spectral_density`, `analytic_signal`, `real_cepstrum` and
  `spectral_kurtosis` are gone. Most of those left in `ifft` and `welch_psd` are non-finite
  inputs, which give a different NaN or inf in each language. That stays open.
- Mutants: 6 of 8. Two survive: the entries for π/4 and π/5. This runtime's `sin` and `cos`
  already round both correctly, so the entries only matter on a runtime that doesn't.
