# ADR 0865: FSK rejects a modulation index whose phase overflows

Status: accepted, 2026-12-15.

## Context

`fsk_modulate`, `fsk_demod_noncoherent` and `gfsk_modulate` (ADRs 0054, 0864) accept any positive
finite modulation index `h`. Their phase is `(π·h)` times a sum bounded by the data, so near
`h = 1e307` the product overflows: the modulators returned NaN samples and the detector compared
NaN energies. Every other function rejects arguments that would give NaN (ADR 0857).

## Decision

- Each rejects `h` as `invalid_argument` (naming `modulation_index`) where `(π·h)·B` is infinite,
  `π·h` rounded first as in the phase itself and `B` an exact integer: `(M − 1)·N` for
  `fsk_modulate` with `N` symbols, `M − 1` for `fsk_demod_noncoherent`, `N` bits for
  `gfsk_modulate`.
- `B` bounds the size of what `π·h` multiplies (`|S_i + a_i·n/sps| ≤ (M − 1)·N` for FSK, and
  `|S + Σ a_k·p| ≤ N` for GFSK), and rounded multiplication is monotonic, so a finite bound
  guarantees a finite phase. The check depends only on the sizes, not the bits, so it is
  conservative: alternating bits, whose phase stays small, are rejected at the same `h`. That costs
  nothing, since at any `h` this large the spacing of doubles far exceeds 2π and the phase is
  already meaningless.
- No bits means `B = 0`, which never overflows: an empty call still returns no samples.

## Consequences

- No call returns NaN for a finite `h`. GMSK (`h = ½`) can never reach the bound.
