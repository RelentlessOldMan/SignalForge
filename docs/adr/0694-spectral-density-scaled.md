# ADR 0694: Spectral moments and shape with the density at a power-of-2 scale

Status: accepted, 2026-12-02. Amends [ADR 0658](0658-spectral-moments-scaled.md).

## Context

ADR 0658 scaled the bin edges, but not the density `d_k`. A probe of the band measures ran each
vector case with its PSD scaled so that the total power was just under `2^1023`, and also scaled
to `2^−1000` and `2^−1060`. It found that `spectral_moments` and `spectral_shape` failed, in both
languages:

- With a PSD near `2^1018`, the total power is finite, but `d_k` times the cube (or higher power)
  of `f − c` overflowed. The centroid came out as `+∞`, the RMS bandwidth as NaN, and the shape
  raised "the band has no spread".
- With a subnormal PSD, the density lost bits in the products, so the centroid, bandwidth and
  shape drifted by about `1e−6` (relative).

The centroid, the RMS bandwidth and the shape do not depend on the PSD's scale, and the power is
linear in it.

## Decision

Take `g` as the exponent of the largest `d_k`. When `|g| > 200`, every `d_k` is divided by `2^g`,
which is exact both for normal values and when it lifts subnormals. The moments then multiply
the power by `2^(e + g)` and leave the centroid and bandwidth at `2^e`. The shape needs no scale
back.

A PSD with `|g| ≤ 200` is not scaled, so its results are unchanged to the bit. A PSD whose bin
powers or total power overflow still raises "psd too large", as before.

## Consequences

- Tests in both languages, run on a 10-bin dyadic PSD:
  - times `2^1018`, the power is exactly `2^1018` times larger, and the centroid, bandwidth and
    shape are equal to the bit;
  - the same holds times `2^−1060`.

  All of these failed on the old code.
- Mutants caught:
  - Python: no density scaling in the moments, no density scaling in the shape, the power scaled
    back by `2^e` only, and the centroid scaled back by `2^(e + g)`.
  - C#: `g` forced to 0, the power scaled back by `2^e` only, no density scaling in the shape,
    the sign of the shift flipped, and scaling only down or only up.
- Vectors from exact rationals:
  - moments: the asymmetric PSD times `2^1020`, and the two-end PSD times `2^−1065`;
  - shape: the offset-axis PSD times `2^1018`, and the leaning PSD times `2^−1062`.
- The same probe also flagged:
  - spectral flatness a few ulps above 1 at large scales (rounding in the geometric mean);
  - subnormal rounding in ACPR and NPR;
  - absolute thresholds in the peak finder.

  These are recorded in `docs/status.md` or are expected.
