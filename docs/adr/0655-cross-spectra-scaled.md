# ADR 0655: Cross-spectral sums scale x and y past 2^±200

Status: accepted, 2026-11-30. Amends ADRs [0192](0192-coherence.md),
[0193](0193-transfer-function.md), [0194](0194-cross-spectral-density.md),
[0195](0195-transfer-function-h2.md) and [0198](0198-coherent-output-power.md).

## Context

Coherence, H1, H2, the cross-spectral density and the coherent output power share Welch's sums
`Sxy = Σ X_s·conj Y_s`, `Sxx = Σ|X_s|²` and `Syy = Σ|Y_s|²`. Coherence divides `|Sxy|²` by
`Sxx·Syy`, a product of four samples, which leaves the doubles once the samples are past about
`2^±256`. A parity probe with every sample times `2^−540` found coherence NaN in both languages;
`2^±300` is enough. H1 and H2 divide a square by a square, so they fail past about `2^±512`:
NaN where `Sxx` underflowed to 0, 0 or `±∞` where it overflowed. Coherence does not depend on the
scale of `x` or `y`; H1 and H2 are proportional to `scale(y)/scale(x)`, the cross-spectral
density to `scale(x)·scale(y)`, and `Pyy` to `scale(y)²`.

## Decision

With `ex` the exponent of the largest real or imaginary part of `x` (`2^ex ≤ |part| <
2^(ex + 1)`), when `|ex| > 200`, `x` is multiplied by `2^−ex` before the segments, both parts
separately; `y` the same with its own `ey`. At the end, H1 and H2 are multiplied by
`2^(ey − ex)`, the cross-spectral density by `2^(ex + ey)`, and the coherent and noncoherent
output power by `2^(2·ey)`; coherence and `γ²` are not scaled back. A result past the doubles is
`±∞`, one below them rounds to the nearest double. Scaling by a power of 2 commutes with rounding,
so arrays with `|e| ≤ 200` give the same results as before. A sample more than `2^1074` below the
largest of its array, past `2^200`, is lost to the scaling; its square was already below the
doubles, or the largest sample's square was past them.

## Consequences

- Nine vectors, hand-derived cases times powers of 2: coherence at `2^−300` and `2^300`, H1 at
  `2^−600` and with x and y scaled apart, H2 at `2^600` and apart, the cross-spectral density
  apart, and the coherent output power at `2^300` and `2^−300`. All but the cross-spectral
  density (a product of one x and one y, already in range) failed in both languages before.
- Mutation checks: scaling `y` by `ex`, never scaling, a threshold of 600, swapping or dropping
  the H1 and H2 scale, dropping the cross-spectral density's `2^ex`, and not scaling the
  noncoherent power back each failed at least one vector.
- The same probe's `complex_cross_spectra` flags (complex input to these functions) are gone
  too.
