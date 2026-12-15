# ADR 0866: chirp rejects a phase past the doubles

Status: accepted, 2026-12-15.

## Context

`chirp` computes `θ[n] = 2π·(ν₀·n + (ν₁ − ν₀)·n²/(2N)) + φ` directly, with `ν = f/fs`. Every
argument may be finite while `θ[n]` is not: `start/fs` past the doubles at a tiny rate, `ν₀·n`
or `stop − start` near the top of the range, or a huge `phase` added to a huge sweep. The samples
were then NaN, unlike `fm_modulate` and `pm_modulate`, which reject such a phase (ADR 0764), and
`tone`, which reduces its frequency first and never overflows.

## Decision

- `chirp` (C# `Chirp` and `RealChirp`) rejects the call as `invalid_argument` when any `θ[n]`, as
  the convention's expression rounds it, is not finite. The message matches FM's: "the phase is
  past the doubles".
- The phase is not reduced first to rescue such calls: at any `θ` this large the spacing of
  doubles far exceeds 2π, so the samples would carry no information.

## Consequences

- No finite arguments give NaN samples. Huge but finite phases still give finite samples.
