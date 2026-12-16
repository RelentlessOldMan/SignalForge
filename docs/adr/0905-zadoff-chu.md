# ADR 0905: Zadoff–Chu sequences

Status: accepted, 2026-12-16.

## Context

Zadoff–Chu sequences are the constant-amplitude, zero-autocorrelation (CAZAC) sequences behind
LTE and NR synchronization, random-access preambles and reference signals, and a common choice
for channel sounding and timing. SignalForge had a PRBS but no CAZAC sequence.

## Decision

- `zadoff_chu(root, length, *, q=0)` in `waveforms` (C# `Waveforms.ZadoffChu(root, length, q = 0)`),
  complex: `x[n] = exp(−jπ·u·n·(n + c_f + 2q)/N)`, `c_f = N mod 2`, `n = 0 … N − 1`. For odd `N`
  and `q = 0` this is the formula of 3GPP TS 36.211; `q` is the usual extra parameter (for odd
  `N` it is a cyclic shift times a constant phase).
- The root is in `1 … N − 1` and coprime to `N`, the condition for zero autocorrelation; nothing
  else is accepted, so a root is not silently reduced mod `N` (which for even `N` changes the
  sequence). `2 ≤ N ≤ 2^30`, which keeps the phase index exact in 64-bit integers. `q` is any
  integer and enters as `2q mod 2N`. The length is checked first, then the root, then `q`.
- The phase index `k = u·n·(n + c_f + 2q) mod 2N` is computed exactly in integers, and the
  sample is `cos(πk/N) − j·sin(πk/N)`, so both languages take the cosine and sine of the same
  double and the phase never grows with `n`.
- No cyclic shift argument: it is `np.roll`, and LTE's shift rules differ per channel.
- Vectors from the definition with the exact phase index and 50-digit cosine and sine; the
  generator checks `|x| = 1`, zero cyclic autocorrelation at every nonzero lag, and that the LTE
  primary synchronization sequences written with the standard's own two-part formula are the
  length-63 sequences less element 31. Three short cases by hand.

## Consequences

- A preamble, a sounding sequence or an OFDM pilot can be built from it; detection is
  `cross_correlation` with the sequence.
