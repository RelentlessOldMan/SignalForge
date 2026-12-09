# ADR 0792: Noise figure by the cold-source method

Status: accepted, 2026-12-09. It adds a second measurement method beside
[ADR 0105](0105-noise-figure-y-factor.md)'s Y factor.

## Context

The Y-factor method needs a calibrated noise source switched hot and cold. Network analyzers and
many test sets measure noise figure without one: they terminate the input at a known temperature,
measure the output noise power in a known bandwidth, and divide out the device's gain, which they
measure separately. That is the cold-source (or gain) method. Its result depends on knowing `G`
and `B` absolutely, where the Y factor needs only a power ratio.

## Decision

- Python `noise_figure_cold_source(output_power, gain_db, bandwidth, *,
  source_temperature=290.0)`, and C# `Measurements.NoiseFigureColdSource(outputPower, gainDb,
  bandwidth, sourceTemperature = 290)`.
- **Formula:** the device's available output noise is `k·B·G·(T_s + T_e)`, so
  `T_e = P/(k·B·G) − T_s` and `F = 1 + T_e/T₀` with `T₀ = 290 K`. Boltzmann's constant is the SI's
  exact `1.380649e-23 J/K`. `P` is in watts and `B` in hertz; a caller with other units scales
  `P` (or folds the factor into `gain_db`).
- **Arguments:** `output_power` and `bandwidth` finite and positive, `gain_db` finite (losses
  negative), `source_temperature` finite and not negative (a 0 K load is allowed: the output is
  then the device's own noise). `k·B·G` that overflows or underflows to 0 is rejected, and so is
  an `F` that is not finite or not positive, as the Y-factor method rejects it; `0 < F < 1` (a
  negative `T_e`, less noise than the source alone explains) is returned for the caller to judge.
- **Result** `ColdSourceNoiseFigure(noise_factor, noise_figure_db, noise_temperature)`, a new type:
  there is no Y factor to report, so `NoiseFigure` does not fit. `noise_temperature` is `T_e`
  itself, which equals `T₀(F − 1)`.
- No mismatch or second-stage correction: the gain is the caller's, already corrected however
  they measured it.

## Consequences

- Vectors come from the formula worked in exact fractions by hand; the tests simulate devices
  and check one against the Y-factor method on the same device.
- A wrong `gain_db` or `bandwidth` moves the answer one for one; the docstrings say so through the
  formula. The method's uncertainty analysis is not built.
