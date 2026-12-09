# ADR 0793: Second-stage correction of the Y-factor noise figure

Status: accepted, 2026-12-09. It extends [ADR 0105](0105-noise-figure-y-factor.md), whose
decision left the correction out.

## Context

A Y-factor measurement reads the noise figure of everything after the noise source: the device
and the receiver behind it. When the device's gain is low or the receiver noisy, the receiver's
share is large (a 3 dB amplifier ahead of a 2000 K receiver reads 5.5 dB high). Noise figure
meters remove it by calibrating first: they measure the receiver alone with the same source,
which gives its noise temperature, and the ratio of the two hot-minus-cold differences gives the
device's gain. Friis' formula then leaves the device.

## Decision

- Python `noise_figure_y_factor_corrected(hot_power, cold_power, receiver_hot_power,
  receiver_cold_power, enr_db, *, cold_temperature=290.0)`, and C#
  `Measurements.NoiseFigureYFactorCorrected(...)`.
- Each power pair gives its noise factor by ADR 0105's formula, through one shared function that
  `noise_figure_y_factor` now uses too, so the parts equal that function's results exactly. Its
  argument rules and its rejection of `F ≤ 0` apply to each pair; the receiver pair's errors name
  the receiver arguments.
- `G₁ = (hot − cold)/(receiver_hot − receiver_cold)`, the ratio of the noise the source adds
  through the chain and through the receiver alone. Rejected unless finite and positive.
- `T₁ = T₁₂ − T₂/G₁` with `Tᵢ = T₀(Fᵢ − 1)`, and `F₁ = 1 + T₁/T₀`. Rejected unless finite and
  positive; `0 < F₁ < 1` is returned, as ADR 0105 returns it.
- **Result** `CorrectedNoiseFigure(noise_factor, noise_figure_db, noise_temperature, gain_db,
  system_noise_factor, receiver_noise_factor)`: the device's figures, its gain in dB, and the two
  measured noise factors, which a meter shows beside the corrected one.
- One ENR and one cold temperature for both measurements: the same source calibrates and
  measures. Mismatch and the source's ENR changing with frequency are the caller's.

## Consequences

- Vectors come from the noise temperatures' definitions in exact fractions; the tests simulate a
  device ahead of a receiver and recover both, the gain, and Friis' sum.
- The Y-factor function's internal error message changed wording; its rules and argument names
  did not.
