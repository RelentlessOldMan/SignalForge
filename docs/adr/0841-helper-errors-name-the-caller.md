# ADR 0841: Helper errors name the caller's parameter

Status: accepted, 2026-12-14. Follows ADRs 0838 and 0839.

## Context

ADR 0839 left a lead: a wider scan of `nameof` sites it could not match to a public parameter.
A second scan listed each private helper that names one of its own parameters together with
every method that calls it without a parameter of that name. Reading each pair by hand, most
were false: the scan pinned calls to the wrong method, or the caller passes a constant or an
already checked value, so the throw cannot be reached from there. These were real:

| Public methods | Old `ParamName` | Now |
|---|---|---|
| `Duck` (real and complex), samples and key of different lengths | `length` | `samples` |
| `TwoToneImd`, `TwoToneIp2`, `TwoToneIp5`, `TwoToneIp7` (real and complex), `f1` not finite | `fundamental` | `f1` |
| `EarlyDecayTime`, `DecayCurvature` (real and complex), decay too short | `stopDb` | `impulseResponse` |
| `Phaser` (real and complex), empty samples | `length` | `samples` |
| `Phaser`, `Tremolo`, `Vibrato`, `Chorus` (real and complex), `AutoPan`, rate not finite or its phase overflowing | `frequency` | `rate` |
| `WriteSigmfChannels`, a time origin or center frequency not finite | `signal` | `channels` |
| `BurgPsd` (real and complex), samples not finite | `x` | `samples` |
| `DfeEqualizer`, phase loop gains not finite or negative | `loop` | `phaseLoopGains` |

`WriteSigmf` delegated to `WriteSigmfChannels` and was right only because the helper's
parameter happened to be `signal`. Both now go through one private writer that takes the name.
`ReverberationTime` and `DecayTime` keep `stopDb`: they have it, and it is the threshold the
decay fails to reach. The tone and LFO messages now say `f1` and `rate` too.

## Decision

As in ADRs 0838 and 0839: each helper takes the caller's parameter name, or its own parameter is
renamed to the public one where every caller has the same name.

Python raises `ValueError` without a name, so it is unchanged.

## Consequences

- 12 C# tests check `ParamName`, all failing on the old code; the `SigmfChannels` one also pins
  `WriteSigmf`'s name, right before only by accident. Mutants 24 of 26. The two survivors move
  the name of `Chorus`'s own carriers, which `Chorus` never reaches with a bad rate: it runs
  `Vibrato` first, which checks the same rate and names it `rate`.
- Left as leads: a public method that calls another public method passes the error through with
  the callee's names (`Duck` with a bad key names `samples` from `EnvelopeFollower`; `Vocoder`
  through `Svf` and `EnvelopeFollower`); `LmsEqualizer` taps overflowing to NaN reach a decider
  that names `symbols`; a few `SignalFiles` metadata errors name no parameter.
- `ReadNpy`'s `nameof(T)` for an element type that is not double or Complex is kept: the type
  argument is what is wrong.
