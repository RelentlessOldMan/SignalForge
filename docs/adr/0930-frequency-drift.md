# ADR 0930: Frequency drift

Status: accepted, 2026-12-16.

## Context

`frequency_offset` applies a fixed offset. A low-orbit satellite's Doppler, a warming
oscillator and a moving receiver give an offset that changes with time, near enough linearly over
a burst; carrier loops are judged by how well they follow such a ramp. `chirp` makes a ramp over
a whole record from its start and stop frequencies, not an impairment on given samples at a rate
in Hz per second.

## Decision

- `frequency_drift(samples, offset_hz, rate_hz_per_s, sample_rate, phase=0)`, C#
  `Channel.FrequencyDrift`, in the channel module beside `frequency_offset`, with its checks.
- The phase in cycles is `ν·n + h·n²`, `ν = fmod(Δf, fs)/fs` as in the frequency offset and
  `h = fmod(rate/fs/fs/2, 1)`, then reduced to the nearest whole cycle before it is turned into
  radians. Reducing `h` keeps a large rate's fraction exact where `h·n²` would pass `2^53`, and
  reducing the cycles keeps long records accurate.
- `rate/fs/fs` past the doubles is an invalid argument rather than reduced some other way: no
  real drift is near it.
- Samples are not checked for finiteness, as in the frequency offset.
- Vectors from a stdlib generator: rates and offsets that are multiples of an eighth of a cycle by
  hand (with a negative rate, a rate past `2·fs²`, an `h` of `2^45 + 1/8` and a huge offset), and
  the formula for a low-orbit Doppler ramp and others.

## Consequences

- The frequency between samples `n` and `n + 1` is `Δf + rate·(n + ½)/fs`; the tests check it.
- Phase stays exact only while `n·n` is exact, below about 9.5·10⁷ samples.
