# ADR 0759: Wavelet packet transform

Status: accepted, 2026-12-08. Builds on [ADR 0741](0741-dwt-multilevel.md) and
[ADR 0743](0743-dwt-multilevel-scaled-once.md).

## Context

The multilevel discrete wavelet transform splits only the approximation at each level, so its
bands are octaves: narrow at low frequencies, wide at high ones. The wavelet packet transform
splits the details too, giving `2^L` bands of equal width. It is the usual tool where the high
bands need resolving (speech, vibration, subband coding), and the full tree a best-basis search
picks from.

## Decision

- `wpt(samples, wavelet, levels, *, order="natural")` (C# `Dsp.Wpt`, returning `double[][]`,
  with `PacketOrder.Natural` or `PacketOrder.Frequency`) returns the `2^L` nodes of level `L`,
  each `N/2^L` long. Level 0 is the samples; every node of level `l` is split by `dwt` into its
  approximation and detail, which become nodes `2n` and `2n + 1` of level `l + 1`. Node `n`'s
  `L` bits from the top are its path, 0 the approximation, 1 the detail. Node 0 is
  `dwt_multilevel`'s `a_L` and node 1 its `d_L`.
- `order="frequency"` puts the bands from low to high: position `p` holds natural node
  `p XOR (p >> 1)`, its Gray code. A detail step mirrors the spectrum of the band it splits, so
  the natural order of the bands below a detail is reversed; the Gray code undoes that.
  Other libraries offer the same two orders under the same names.
- `iwpt(coefficients, wavelet, *, order="natural")` (C# `Dsp.Iwpt`) undoes it: the nodes put
  back into natural order, then neighbours `2n` and `2n + 1` joined by `idwt` until one array
  remains. The levels are read from the count.
- Scaling as `dwt_multilevel` (ADR 0743): the input once by `2^−min(e, 0)`, each split by
  `dwt`'s rule (ADR 0740), outputs scaled back; so no level rounds to the subnormals.
- Rules as the multilevel pair, adjusted: integer `levels ≥ 1`; samples real, finite, a nonzero
  length divisible by `2^levels`; coefficients a power of 2 real, finite arrays, at least two,
  all the same nonzero length; order `"natural"` or `"frequency"`. Any node past the doubles
  before the last level, approximation or detail, is `invalid_argument`, since every node is
  transformed again; a last-level node is returned, `inf` where past the doubles.
- The whole tree and a best basis are left out: with the tree a list of levels, each a `wpt`
  call, a caller has it; a best basis needs a cost function, a choice with no single answer.

## Consequences

- 35 vectors in `dwt.json`, the expected values the exact transform in `decimal`, carried from
  level to level and rounded once: Haar by hand in both orders and of a constant, db2, db4 and
  db10 in frequency order, db7; the inverses of Haar by hand in both orders, db3 in frequency
  order, db5, db10 and of subnormals; overflow at the last level both ways; 18 error cases,
  among them a detail node past the doubles before the last level.
- Tests in both languages: inversion in both orders, energy, every node split by `dwt` (exact),
  nodes 0 and 1 against `dwt_multilevel` (exact), the Gray code permutation, a tone at the
  centre of each band landing in its frequency-order position, subnormals rounded once, and the
  argument rules. With db10 at 3 levels a tone keeps at least 0.96 of its energy in its band,
  except bands 3 and 4, which share 0.19 across a quarter of the rate.
- Mutants 14 of 14.
- Cost `O(N · N_taps · L)`, as the stationary transform's per level but with `N` coefficients a
  level, not `N` per band.
