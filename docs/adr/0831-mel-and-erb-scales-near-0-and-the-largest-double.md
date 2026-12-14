# ADR 0831: Mel and ERB scales near 0 and near the largest double

Status: accepted, 2026-12-14. It amends ADRs 0154, 0155 and 0160, from the review of ADRs 0141
to 0160.

## Context

In both languages:

- HTK mel and the ERB rate took `log10(1 + x)`, and their inverses `10^x − 1`. For a tiny `x`,
  `1 + x` keeps only the digits of `x` above `2^−52`. So `mel_to_hz(1e−10)` gave `6.2·10⁻¹¹`
  instead of `1.0·10⁻¹⁰`, and `hz_to_mel(1e−10)` was off by `6·10⁻⁴` relative.
- `mel_filterbank` at a tiny sample rate (`4e−300`) put every edge at 0, so its weights were
  `nan`.
- `erb_bandwidth` and `hz_to_erb_rate` formed `4.37 f`, which passes the doubles for `f` above
  about `4·10³⁰⁷`. So `hz_to_erb_rate(1e308)` was `inf`, though it is about 6545.
- `erb_rate_to_hz` formed `(10^(E/21.4) − 1)·1000`, which passes the doubles for `E` from about
  6535, though the result is finite up to about 6548.
- `mel_filterbank` formed the bin frequencies `k·fs` before dividing by `nfft`. At
  `fs = 1.5·2^1023` and `nfft = 8`, three of its five bins were `inf`, so their weights were 0.

## Decision

- HTK mel is `2595·log1p(f/700)/ln 10`, and its inverse is `700·expm1(m·ln 10/2595)`.
- The ERB rate is `21.4·log1p(x)/ln 10`, and its inverse is `expm1(E·ln 10/21.4)·1000/4.37`.
- `x = 4.37 f/1000` is formed from `f/2^4` and scaled back when `f > 2^1000`. The scaling is
  exact, so below `2^1000` the value is the old one to the bit, and `erb_bandwidth` there is
  unchanged.
- The inverse likewise divides its `expm1` by `2^4` before the `·1000` when it passes `2^1000`.
- `mel_filterbank` forms `k·(fs/2^s)/nfft` and scales back by `2^s`, where `s` is the exponent
  of `fs` when that passes 500, else 0. The bins are bit for bit the old ones inside the band.
- C# uses the library's existing `log1p` and `expm1` (`Spectral.LogP1`, `Spectral.ExpM1`).
  NumPy uses its own. Both are within a few units in the last place, so the two languages
  agree to the vectors' tolerances. They no longer agree to the bit.
- Results that truly pass the doubles are still `inf`, as before.

## Consequences

- HTK mel, the ERB rate and their inverses change in their last bits for ordinary values. The
  existing vectors' tolerances (`10⁻¹²`, `10⁻¹³` relative) hold.
- New vectors:
  - `htk_tiny`, two cases, in decimal.
  - ERB `tiny` and `huge`, five cases, in decimal. `erb_rate_to_hz.huge` is held to `10⁻¹²`
    relative, since `exp` near 704 multiplies its argument's rounding by 704.
  - `mel_filterbank.huge_rate` (decimal and by hand) and `tiny_rate` (by hand).
- Tests in both languages check the series near 0 and the values near the largest double.
