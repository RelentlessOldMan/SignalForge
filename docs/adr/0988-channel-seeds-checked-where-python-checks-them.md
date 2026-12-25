# ADR 0988: Channel seeds checked where Python checks them

Status: accepted, 2026-12-25.

## Context

ADR 0834 has both languages check arguments in the same order. The C# int-seed overloads of
`Awgn`, `PhaseNoise`, `RicianFading`, `DopplerFading`, `RicianDopplerFading`,
`DopplerMultipath`, `ClassANoise` and `ClockJitter` turned the seed into a `Random` before
calling the `Random` overload, so a negative seed was reported before every other argument.
Python makes its generator part way through: after the arguments the first draw needs (the
samples, the scalars, the number of sinusoids), before the checks that come after it (`awgn`'s
noise-variance overflow, the Doppler checks inside `sinusoid_fading`). So `awgn` with a negative
seed and a negative signal power named `seed` in C# and the signal power in Python. Found by a
deep review of the channel module.

## Decision

The int-seed overloads pass the seed down unchecked, in a private `Random` that never draws. Each
`Random` overload turns it into the seeded generator, checking the seed, at the point where
Python makes its generator. A generator passed by the caller is used as it is. This keeps one
copy of each function's checks, where repeating them in the int overload (as `BinarySymmetric`
does, ADR 0834) would not put the seed in the middle.

## Consequences

- C# only; Python's order is unchanged. Tests in both languages pin the order: an argument
  checked before the seed is named with the seed also bad, and a check after the seed is not
  reached. Mutants 9 of 9.
