# ADR 0719: State levels by the histogram mean

Status: accepted, 2026-12-03.

## Context

State levels (ADR 0717) take each state from the fullest bin of its half of the histogram, IEEE
181's mode method. IEEE 181 also gives a mean method: the mean of each half's histogram. It
moves smoothly with the samples instead of jumping a whole bin, but a slow edge's samples pull
it towards the middle.

## Decision

- **The API.**
  - Python: `state_levels(samples, *, bins=100, method="mode")`, with `method` `"mode"` or
    `"mean"`, as other string options are (`fade`'s `shape`).
  - C#: `Measurements.StateLevels(samples, bins, method)` with the enum
    `StateLevelMethod { Mode, Mean }`; other values throw.
  - The default stays the mode, so existing calls are unchanged.
- **The mean.**
  - The bins and halves are ADR 0717's; the middle bin of an odd count is still in neither.
  - Each level is the mean of the bin centres of the half's samples:
    `c = Σ nₖ(2k + 1) / (2·bins·Σ nₖ)` over the half's bins, then `a + c·w` as for the mode
    (halved if `w` overflows).
  - Both sums are integers, so `c` is one rounded division, the same in both languages while
    the sums stay below `2⁵³`. With one bin occupied in a half, the mean is that bin's centre,
    the mode's level.
  - Bin centres, not the samples themselves: the mean is then of the same histogram as the
    mode, and computed without a float sum.
- **The rules.** As ADR 0717, and `method` must be one of the two.

## Consequences

- **Resolution.** The mean is within half a bin of the mean of the half's samples, since each
  sample is within half a bin of its centre.
- **Bias.** Samples on the transitions sit in the halves and pull the mean levels towards each
  other; the mode ignores them unless they fill a bin. The mode stays the default for that
  reason.
- **Vectors.** The generator takes the exact mean of the exact bin centres. One case is checked
  by hand: ADR 0717's hand case by the mean gives 0.15 and 0.95.
- **Not built.** The mean of the samples themselves, explicit histogram bounds.
