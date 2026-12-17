# ADR 0949: the FM stereo pilot level held between y and z

Status: accepted, 2026-12-17.

## Context

ADR 0946 takes the pilot level's step in halves where `z − y` overflows,
`h = s·(z/2 − y/2)`, `y ← (y + h) + h`, and says the result cannot leave the doubles because the
true level lies between `y` and `z`. The true level does; the rounded one need not. At smoothing 1,
signal `[-8.436536739252796e306, MAX/2]` at `π/2` gives `z = MAX` and `y = −1.687e307`, and
`(y + h) + h` rounds past `MAX`, so the call raised where the level is `MAX`. Found by the review of
ADRs 0941 to 0947.

## Decision

In the halves branch only, the result is clamped to `[min(y, z), max(y, z)]` (the old `y`). The true
level is in that interval for any smoothing in `(0, 1]`, so the clamp never moves the result away
from it. The ordinary branch is unchanged, bit for bit.

## Consequences

- The level is now always finite once each `z` is.
- A by-hand vector at smoothing 1, where the level equals `z` exactly.
