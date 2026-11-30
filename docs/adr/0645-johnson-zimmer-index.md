# ADR 0645: The Johnson–Zimmer index

Status: accepted, 2026-11-30.

## Context

Eberhardt's index (ADR 0620) needs no density, but its value at random, `4/π`, holds only
for large samples. Johnson and Zimmer (1985) worked with the squares `x = u²` of the
distances `u` from random points to the nearest individual: `I = (n + 1) Σx²/(Σx)²`. At
random `x` is exponential, so `x/Σx` follows a flat Dirichlet distribution and
`E[Σx²/(Σx)²] = n · 2/(n(n + 1))`: the index has mean 2 at every `n`. It is larger for a
clumped pattern and smaller for a regular one. As `Σx²/(Σx)²` lies in `[1/n, 1]`, the index
lies in `[(n + 1)/n, n + 1]`.

## Decision

- **The API.**
  - Python: `johnson_zimmer_index(point_distances)` in `measurements`, giving a float.
  - C#: `Measurements.JohnsonZimmerIndex(ReadOnlySpan<double> pointDistances)`.
- **The form.** With `t` the largest distance and `w = (u/t)²`, `s_1 = Σw` and `s_2 = Σw²`
  are added in order (ADR 0623), and the value is `(n + 1) s_2/(s_1 s_1)`, held to
  `[(n + 1)/n, n + 1]`. Scaling by `t` keeps `u⁴` from overflowing; the largest distance
  adds 1 to both sums, so a small `w` that underflows changes nothing that shows.
- **The arguments.** The distances, not their squares, as for `eberhardt_index`, so the two
  take the same data. One-dimensional, real, finite, at least 0, with a value above 0.
  Otherwise `invalid_argument`.

## Consequences

- **Vectors.**
  - The generator forms the value with fractions.
  - The tolerance is `abs 1e-14, rel 1e-14`, for the rounding of the two sums.
- The mean 2 is derived here, not read from the paper, and no published worked value was
  read, so no vector checks a published figure; the tests check the mean by simulation.
