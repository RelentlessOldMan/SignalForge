# ADR 0723: Whittaker–Eilers weights, re-review of the QR solve

Status: accepted, 2026-12-03. Amends [ADR 0721](0721-whittaker-eilers-weights-qr.md).

## Context

A deeper review of ADR 0721's banded Givens solve compared Python and C# over 388 random extreme
cases and found them equal to the bit, with no overflow inside the solve. It also found three
defects and several claims in ADR 0721 that were wrong or too broad.

## Decision

- **Cost.** A row entering `R` moved column by column until it filled an empty row of `R`. Past
  column `j + d` the rest of the row is exactly zero, because `R`'s rows hold exact zeros beyond
  the band, but the loop kept shifting the zero row to the last column. So about half the
  `2n` rows took `O(n)` steps each: the solve was `O(n²·d)`. 16000 samples took 0.8 s in C#
  against 2 ms unweighted, and Python took minutes for 40000. A row now stops once its remaining
  entries are all zero. A zero row changes nothing it passes, so the result is unchanged to the
  bit, and the cost is the `O(n·d²)` ADR 0721 stated.
- **A trend beyond the doubles.** The trend is solved at the samples' scale near 1 and scaled
  back by `2^e`. Where it extrapolates past the largest double (a line through samples near
  `10³⁰⁸` continued across a gap), Python returned infinity with a NumPy warning and C# returned
  infinity silently. The weighted form now raises `ValueError` (C#: `ArgumentException`) when
  any trend value is not finite. The unweighted form is not checked here.
- **The C# parameter name.** The too-large error named an internal parameter `w`; it now names
  `weights`.

## Corrections to ADR 0721

- **The bound.** The test is on the exponents: it raises when half the exponents' difference is
  above 1000. `√(w/λ)` below `2^1000.5` always passes, from `2^1001` always raises, and between
  depends on the mantissas (`w = 2^1023`, `λ = 2^−978` gives `√2·2^1000`, which passes).
- **Accuracy at high orders.** "The error no longer grows with `λ/w`" holds for orders 1 to 4 at
  `n = 20`. The re-review measured orders 5 and 6 at `n = 30` growing by about three orders of
  magnitude before levelling off (order 6, unit weights, 4 gaps: `3·10⁻¹³` at `λ = 10⁴`,
  `9·10⁻¹⁰` at `10¹⁵`). This fits any backward-stable solve with `D_d` this ill-conditioned, and
  is not a defect of the rotations. ADR 0721's table and random cases covered only orders up to 4,
  weights below 2 and `λ` up to `10¹²`. Its table's samples were not recorded; the re-review's
  order-4 figures with other samples were within a factor of 5.
- **The singular guard.** 3000 cases with exactly `d` to `d + 3` weights above 0, at the
  extremes, never reached it, which supports ADR 0721's statement that it is unreachable.

## Limitation: subnormal `√(w/λ)`

When `√(w/λ)` is below `2^−1022` (weights near `10⁻³¹²` or less against `λ` near the largest
double), it keeps only part of its 53 bits, and so does the rotation's sine `√(w/λ)/a`, so the
trend loses digits. Samples `(1, 2, 0.5, 3, 2.5, 1)`, order 1, `λ` the largest double, weights
`5·10⁻³²⁴·k` for `k = 1, …, 6`: the trend is `1.7619047417751907` in both languages, `2·10⁻⁸`
from the weighted mean `37/21`; the same problem with weights and `λ` scaled by `2^1000` is
correct to `2·10⁻¹⁶`. The re-review measured larger losses where the trend extrapolates (`n = 40`,
the last `d` weights `5·10⁻³²⁴`: `3·10⁻⁷` at order 2, `0.13` at order 6).

Scaling the weights and `λ` together does not help, as their ratio is what is subnormal. Not
fixed. Leads: when every `w/λ` is below about `2^−1000` the trend is the `λ → ∞` limit, the
weighted least-squares polynomial of degree below `d`, to far below rounding, which can be solved
with the weights scaled near 1; weights spanning more than the doubles' range need more.

## Consequences

- **Tests.** Both languages time a weighted solve of 40000 (Python) or 200000 (C#) samples
  against a bound far above the fixed solve's time and far below the old one's, and compare it
  with the unweighted trend; both check the raise for a trend past the largest double; C# checks
  the parameter name.
- **Vectors.** One error case, `trend_too_large`, from the line by hand.
