# ADR 0671: The C# ESPRIT eigensolver converges on degenerate and graded Φ

Status: accepted, 2026-12-01.

## Context

A re-review fuzzed `EspritFrequencies` with ordinary records: 3 to 29 samples, up to 30% of them
0, magnitudes `2^±20`. In C#, 9 of 20000 threw `InvalidOperationException` ("the QR iteration did
not converge"), which no convention allows; the slowest took 15615 iterations. Four causes, all in
the C# eigensolver (NumPy's LAPACK `geev` had none of them):

- Deflation tested a subdiagonal element against its two diagonal neighbours. On a Φ near a
  defective cluster at 0 those neighbours are tiny too, so it never deflated.
- The Hessenberg reflector was scaled by `2/vᴴv`; for a column near `2^−540` `vᴴv` is subnormal,
  `2/vᴴv` is ∞, and ∞·0 made Φ NaN.
- No balancing: on a graded Φ (dampings `2^−39` and `2^−4` together) the small eigenvalues lost
  accuracy; `graded_two` was off by `1.3·10⁻⁶` in frequency.
- A Φ with an ∞ entry (normal equations on a near-singular `E₁ᴴE₁`) went into the iteration.

## Decision

- Deflate when `|h(k,k−1)| ≤ 2.2·10⁻¹⁶·‖H‖_F`: backward stable, as the matrix's own rounding.
- Normalize the reflector by its length, computed with `hypot` (no squares).
- Before the reduction, scale Φ by a power of 2 to a largest part in `[1/2, 1)`, balance it by
  powers of 2 (Parlett and Reinsch, LAPACK's `zgebal` rule), then scale again, because balancing
  can shrink it to where the shifts' products underflow. Powers of 2 change no angle.
- A non-finite Φ is `ArgumentException` with the rank message, as a zero pivot already was.
- At most 300 iterations per eigenvalue, then `InvalidOperationException` as before.

Least squares by QR instead of the normal equations was tried and dropped: no record with an
independent answer told them apart, because the correlation matrix's eigenvectors lose a weak
signal before `E₁`'s conditioning matters.

## Consequences

- The fuzz (20000 records each at magnitudes `2^±20`, `2^±1000`, `2^±1022`) now has no exception
  but `ArgumentException` and every value in `(−fs/2, fs/2]`; slowest record 30 iterations.
  The Python test runs the same kind of fuzz on NumPy.
- Vectors `graded_three` and `graded_two` (2 new, 33 in all): exponentials whose dampings span
  `2^−39.5` to `2^−1.25` and whose amplitudes span `2^−36` to `2^23`, expected the frequencies they
  were built from.
- Mutants: the neighbour deflation test, `2/vᴴv`, no rescale after balancing and no finite check
  each fail the fuzz; no balancing fails both new vectors. The first rescale, before balancing,
  is a guard against balancing's sums overflowing on a Φ near `10³⁰⁸`. No test reaches it.
- Values on records whose answer is not computable in double (a probe of 3000 records with
  magnitudes `10^±300`) still differ between the languages. Where an independent answer exists
  they agree.
