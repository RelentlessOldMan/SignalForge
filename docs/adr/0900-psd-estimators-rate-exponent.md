# ADR 0900: The other PSD estimators split off the sample rate's exponent too

Status: accepted, 2026-12-16.

## Context

ADR 0899 split the sample rate's exponent off Welch's scale. The multitaper, Yule-Walker, Burg,
Blackman-Tukey and covariance-method PSDs had the same fault in another form: each runs on the
samples scaled to unit size (ADR 0683) and divided that density by `fs` itself before restoring
the samples' exponent. At `fs = 3·2^−1060` with samples times `2^−540`, the true PSD is about
`2^−20` times that at `fs = 3`, but `value/fs` overflowed first, so every bin was `+∞` (and the
multitaper PSD warned in Python). `ar_psd` took `σ²/(fs·|A|²)` directly, so `fs·|A|²` lost bits
in the subnormals and its result was off in the sixth digit. Both languages did the same thing.

## Decision

Each estimator divides by `m`, where `fs = m·2^k` with `k` past `±200` (else `m = fs`, `k = 0`,
ADR 0899's rule), and multiplies by `2^−k` in the exact scaling it already does at the end. The
split is one helper in each language (`_rate_split`, `RateSplit`), which Welch's scale now uses
too. Within `±200` nothing changes.

## Consequences

- Twelve vectors: each estimator's first hand or independent case again with the samples (or
  `ar_psd`'s error) and the rate scaled by powers of 2, so the expected PSD is that case's times
  a power of 2, exactly. The six at a tiny rate fail on the old code in both languages; the six
  at a huge rate passed already and guard the other side.
- A test in each language checks the same exact relation for all six estimators, adaptive
  multitaper included.
