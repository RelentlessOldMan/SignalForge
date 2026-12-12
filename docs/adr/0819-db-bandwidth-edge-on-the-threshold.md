# ADR 0819: dB bandwidth edge on the threshold

Status: accepted, 2026-12-11. It amends ADR 0122, from the review of ADRs 0119 to 0140.

## Context

`db_bandwidth` walks out from the peak to the first bin `i` with `psd[i] ≤ t` and interpolates
between it and its inner neighbour `j`: `f_i ∓ (t − psd[i])/(psd[j] − psd[i])·Δ`. The neighbour is
above `t` except when it is the peak itself and `t` equals the peak, which happens when
`10^(−drop_db/10)` rounds to 1 (a drop below about `10⁻¹⁶` dB). A bin tying the peak then gave
`0/0`: the edge and the bandwidth were NaN, in both languages.

## Decision

A bin exactly on the threshold, `psd[i] = t`, is the edge `f_i`. Wherever the neighbour was above
`t` the formula gave `f_i` already, to the bit, so only the `0/0` changes.

## Consequences

- One vector by hand: the threshold on a tied peak, lower edge at the peak and upper at the tie.
- Tests in both: thresholds on tied peaks from drops of `10⁻¹⁷` and `10⁻³⁰⁰` dB, and a bin on the
  threshold before the PSD rises again stays the edge.
