# ADR 0899: Welch's scale with the sample rate's exponent split off

Status: accepted, 2026-12-16.

## Context

Welch's PSD, the spectrogram, the cross-spectral density and the coherent output power all scale
by `1/(fs·Σw²)`, computed as one double. Found by the extreme-scalar fuzz: at `fs = 2^−1040` with
a rectangular window of 4, that scale is `2^1038·…` past the doubles, so it overflowed to `+∞`.
Every bin became `+∞`, and a zero bin `0·∞ = NaN`, with a NumPy warning in Python. At
`fs = 2^1022`, `4·fs` overflowed instead, the scale became 0, and every bin 0. The true values,
`[2^840, 2^840, 0]` and `[2^−22, 2^−22, 0]` for the inputs in the vectors, are well inside the
doubles. Both languages did the same thing.

## Decision

When the sample rate's binary exponent `k` (`fs = m·2^k`, `m` in `[0.5, 1)`) is past `±200`, the
scale is computed from `m` alone, `1/(m·Σw²)`, and the result is multiplied by `2^−k` at the
end, in the same exact `ldexp`/`ScaleB` that already restores the samples' exponent
(ADR 0655, ADR 0683). Within `±200` nothing changes, so every earlier result is the same bit for
bit. A spectrogram time `(s·step + n/2)/fs` past the doubles is `+∞` with no warning in Python,
as in C#.

## Consequences

- Eight vectors (`welch_psd`, `spectrogram`, `cross_spectral_density`, `coherent_output_power`,
  each `rate_tiny` and `rate_huge`), worked by hand, and a test in each language (including the
  smallest rate, `2^−1074`) fail on the old code in both.
- Coherence and the transfer functions use only ratios of the same sums, so they never needed the
  scale.
