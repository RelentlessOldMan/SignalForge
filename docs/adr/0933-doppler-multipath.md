# ADR 0933: Time-varying and Doppler multipath

Status: accepted, 2026-12-16.

## Context

`multipath` is a static tapped delay line, and `doppler_fading` (ADR 0931) a flat gain that
changes with every sample. Mobile channels are both: several delayed paths, each fading on its
own, as in the tapped-delay-line profiles of cellular test specifications. Equalizers and
OFDM receivers are judged against that.

## Decision

- `time_varying_multipath(samples, delays, gains)` in the channel module, C#
  `Channel.TimeVaryingMultipath`, `y[n] = Σᵢ gains[i][n]·x[n − delays[i]]`, with a gain per
  path and output sample. It is deterministic, any gain process can drive it, and the shared
  vectors test it. The gain is indexed by the output sample, the time the channel is seen at
  the receiver, so constant rows reduce it to `multipath`.
- `doppler_multipath(samples, delays, powers, doppler_hz, sample_rate, *, seed,
  num_sinusoids=16)`, C# `Channel.DopplerMultipath`: each row `√powers[i]` times a
  `doppler_fading` gain, drawn path by path from one stream. One Doppler for every path, as in
  the usual profiles; a user who wants a different spectrum per path builds the rows and calls
  `time_varying_multipath`.
- Powers are linear, not dB, and not normalized: the caller sets the profile's total.
- No named profiles (EPA, EVA, ETU and so on): their tables belong to the standards; a caller
  passes the delays and powers.

## Consequences

- Vectors cover `time_varying_multipath`; tests check `doppler_multipath` against its rows, the
  path powers and their independence over 4000 draws.
- The cost is `M` complex exponentials per sample per path.
