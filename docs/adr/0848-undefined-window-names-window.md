# ADR 0848: An undefined window names the caller's window

Status: accepted, 2026-12-14. Follows ADRs 0841 and 0847.

## Context

From the ADR 0841 lead: `Spectral.Window` names its own parameter, `type`, for an undefined
`WindowType`, and every public C# method that takes a `window` passed that name through, about
40 overloads (`WelchPsd`, `CrossSpectralDensity`, `Coherence`, `TransferFunction`,
`CoherentOutputPower`, `WelchDof`, `Stft`, `Istft`, `Spectrogram`, `BlackmanTukeyPsd`,
`FirLowpass`, `FirHighpass`, `FirBandpass`, `FirFrequencySampling`, and the measurements that
call them, such as `Sfdr`, `ToneMetrics`, `TwoToneImd` and the phase-noise ones).
`WelchDof(16, 8, 4, (WindowType)99)` named `type`.

## Decision

`Window` gains an internal overload that takes the caller's name for the type, and the public one
passes `nameof(type)`. The six call sites (Welch's segment preparation, `Istft`, `WelchDof`,
Blackman–Tukey, the windowed FIR design and frequency sampling) pass `nameof(window)`. The
Kaiser `beta` check keeps `beta`, the name every caller uses.

Python raises `ValueError` without a name, so it is unchanged.

## Consequences

- `WindowNameTests` reaches each call site through a public method; it fails on the old code.
- Mutants 7 of 7, one per call site and the helper.
