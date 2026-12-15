# ADR 0860: A sum with no order in the conventions may differ by ulps between the languages

Status: accepted, 2026-12-15. From the review of ADRs 0161 to 0180.

## Context

The review found that Python's `np.sum` and `np.mean` (pairwise, in blocks) and `math.hypot`
round differently from C#'s loops in index order and `Sqrt(re² + im²)`, so `gammatone`'s gain,
`sound_exposure`, `block_leq` and `octave_band_levels` can differ by an ulp between the
languages. Confirmed again: over 200 random inputs of 1000 samples, the pairwise sum of squares
behind `sound_exposure` differs from the sum in index order in 186.

Where the order changes a result beyond rounding (adaptive filters, recursions, a running
statistic, a test that needs the same sum twice) the conventions already fix it, "summed in order
of `j`". The four above are plain sums of many terms, whose error either order bounds by about
`N·ε` of the sum of magnitudes.

Making the languages agree bit for bit would need one of:

- Python sums in index order: a Python loop, hundreds of times slower than `np.sum` on long
  signals, and less accurate (pairwise error grows as `log N`, in order as `N`);
- C# copies NumPy's pairwise summation: its block size and unrolling are NumPy internals, not a
  documented contract, and may change or vary with the build;
- both sum exactly (`math.fsum` and a C# port of it): slower, and a new algorithm to keep for no
  user-visible gain.

## Decision

A sum the conventions give no order for may be summed in any order, and a magnitude `√(a² + b²)`
with no stated form may be computed by any method free of overflow at the sizes involved. The
results may differ by a few ulps between the languages. Vectors and cross-language comparisons
compare such results within a tolerance (`docs/testing.md`), never exactly. Where an order matters
beyond rounding, the conventions fix it, as before.

## Consequences

- Written in the conventions (Samples and numeric types) and in `docs/testing.md`.
- No code changes; the four functions' vectors already pass within their tolerances in both
  languages.
