# ADR 0817: Channel power, ACPR, NPR and RRC ACPR on scaled bins

Status: accepted, 2026-12-11. It extends ADRs 0813 to 0816, from the review of ADRs 0119 to 0140.

## Context

`channel_power`, `acpr`, `noise_power_ratio` and `acpr_rrc` summed bin powers `psd·Δ` from
`_bins`/`Bins` times each bin's overlap with a channel (or its RRC weight) over the bin's width.
Those products leave the doubles at both ends:

- On bins `2^−60` Hz wide on a PSD near `2^−960`, power times overlap is below the least
  subnormal: channel power gave 0, `acpr` raised "the main channel has no power" and
  `noise_power_ratio` "the loaded band has no power". Near `2^−1000`, `acpr_rrc` kept a few bits
  of each channel and its dBc was off in the eighth digit.
- On bins `2^600` Hz wide on a unit PSD, power times overlap passes the largest double: channel
  power gave `inf`, ACPR and NPR `inf` and NaN.
- At `2^−1068` Hz spacing, the RRC taper was taken on subnormal distances and gave wrong weights.

## Decision

- All four take the scaled bins of ADR 0813: powers over `2^s`, exactly.
- One channel's sum is formed as `(a, e)`, the power `a·2^e`: the powers the channel takes are
  divided by the power of 2 of their largest, and the overlaps and widths by that of the widest
  bin, all exactly, so no product leaves the doubles. `a·2^e` is the old sum to the bit wherever
  no old term was subnormal or infinite; each reported power is scaled back once, so it is 0 or
  `inf` only when the power itself is.
- NPR puts the parts of the loaded band on the exponent of the larger, exactly, and divides by the
  band width over its own power of 2.
- `acpr_rrc` divides the distances and the symbol rate by the power of 2 of the symbol rate,
  exactly, before taking the taper; far bins whose scaled distance passes the doubles weigh 0, as
  before.
- A dB value is the old difference of logs wherever both powers scale back to normal doubles, and
  otherwise the difference of the logs of the `a` plus the exponents' difference times `log10 2`,
  so a power that underflows keeps its digits in the ratio.

## Consequences

- Eight vectors by hand in exact fractions: channel power, ACPR and NPR on tiny and on wide bins,
  and `acpr_rrc` on tiny bins and at subnormal spacing.
- Tests in both: powers of 2 on the axis and the PSD, from `2^−1068` spacing to a PSD near
  `2^1021`, scale every power exactly and each dB value to rounding; an NPR on a PSD of whole
  multiples of the least subnormal keeps the digits of the unscaled ratio.
- `_bins`/`Bins` now only check their arguments for callers that need no powers.
