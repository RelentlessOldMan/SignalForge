# ADR 0798: Modified Rapp's phase where its powers overflow

Status: accepted, 2026-12-10. It amends [ADR 0795](0795-modified-rapp.md), from the review of
ADRs 0792 to 0797.

## Context

ADR 0795 computes the phase as `α r^q/(1 + v^q)` for `v = r/β ≤ 1` and `α β^q/(1 + v^{−q})`
above. When `r^q` or `β^q` overflows but `α` is small enough that the phase is finite, or `α`
is 0, the product `α·∞` gave an infinite phase or `0·∞` gave NaN, and the output was NaN in
both languages. With `α = 0` that broke ADR 0795's own promise that the result equals Rapp
exactly. Python also raised an overflow warning outside its `errstate`, an error under the test
settings.

## Decision

- **`α = 0`** returns `rapp_amplifier`'s output as it is, without computing a phase.
- **A phase that comes out not finite** is computed again with the power split in four:
  `p = r^{q/4}` below `β` or `β^{q/4}` above, and `Φ = (((α·p)·p)·p)·p/(1 + v^{±q})`, left to
  right in both languages. Where the overflow happened `p > 1`, so each step grows towards the
  answer and none overflows unless the phase itself is past the doubles (to within the factor
  `1 + v^{±q} ≤ 2`). Only then is the output not finite, as before.
- The first formulas are kept wherever they give a finite phase, so every other result is
  unchanged bit for bit.
- Python computes both branches inside one `errstate`, so no warning escapes.

## Consequences

- Three new vector cases, by hand: a subnormal `α` bringing an overflowing `r^q` or `β^q` to a
  phase of exactly ±1 (with `(b/r)^q` or `(r/b)^q` overflowing too), and `α = 0` where even
  `r^{q/4}` overflows.
- Tests in both: `α = 0` against Rapp where the powers overflow, and the ±1 phases.
