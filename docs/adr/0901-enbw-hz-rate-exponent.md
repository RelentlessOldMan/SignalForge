# ADR 0901: The ENBW in Hz with the sample rate's exponent split off, and STFT centers past the doubles

Status: accepted, 2026-12-16.

## Context

Welch's PSD and the spectrogram report the window's equivalent noise bandwidth in Hz as
`enbw_bins·fs/n`, computed left to right. For the periodic Hann window of 4, `enbw_bins = 3/2`,
so at `fs = 3·2^1022` the product `(3/2)·fs` overflowed to `+∞` and so did `enbw_hz`, though the
true value, `9·2^1019`, is inside the doubles. Both languages did the same thing. Separately, an
STFT center `(s·step + n/2)/fs` past the doubles was `+∞` in both languages but raised NumPy's
overflow warning in Python, as the spectrogram's did before ADR 0899.

## Decision

`enbw_hz` is `enbw_bins·m/n·2^k`, with `fs = m·2^k` split as in ADR 0899 and ADR 0900 (one helper
in each language, `_enbw_hz`, `EnbwHz`); within `±200` it is the same double as before. Python
computes the STFT centers with overflow ignored, so one past the doubles is `+∞` without a
warning, as in C#.

## Consequences

- Two vectors (`welch_psd.enbw_huge`, `spectrogram.enbw_huge`, by hand) and a test in each
  language fail on the old code in both; a third (`stft.rate_tiny`) pins the `+∞` centers, and
  the Python test fails on the old code's warning.
- Bin widths and frequencies, `k·fs/n`, never needed the split: `fs/n` cannot overflow.
