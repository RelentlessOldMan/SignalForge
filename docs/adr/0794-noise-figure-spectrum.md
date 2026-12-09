# ADR 0794: The Y-factor noise figure across a spectrum

Status: accepted, 2026-12-09. It extends [ADR 0105](0105-noise-figure-y-factor.md).

## Context

A noise figure analyzer does not measure at one frequency: it sweeps, or takes two spectra with
the source hot and cold, and shows the noise figure against frequency. The source's ENR comes as
a table against frequency too. ADR 0105's function takes two scalar powers, so a caller had to
loop over bins and lose which bin failed.

## Decision

- Python `noise_figure_y_factor_spectrum(hot_psd, cold_psd, enr_db, *, cold_temperature=290.0)`,
  and C# `Measurements.NoiseFigureYFactorSpectrum(hotPsd, coldPsd, enrDb, coldTemperature = 290)`
  with `enrDb` one `double` or a `double[]` (two overloads).
- The spectra are 1-D, the same length, at least one bin. Any power or PSD unit does, as for the
  scalar call: only each bin's ratio matters, so the spectra need not be calibrated and the gain
  may vary across the band.
- `enr_db` is one value for every bin or one per bin. Interpolating an ENR table to the bins is the
  caller's: the table's frequencies and its interpolation have no single convention.
- Each bin goes through the scalar call's shared function, so its values equal
  `noise_figure_y_factor`'s exactly and its rules are the same. The first bin to break them is
  `invalid_argument`, its message starting `bin i:`.
- **Result** `NoiseFigureSpectrum(y_factor, noise_factor, noise_figure_db, noise_temperature)`,
  each an array over the bins.
- No second-stage correction per bin: that would need four spectra, and is left until asked for.

## Consequences

- Vectors come from the noise temperature's definition in exact fractions, bin by bin.
- A spectrum with one bad bin is rejected entirely rather than returning NaN there, as every
  other measurement rejects what it cannot measure.
