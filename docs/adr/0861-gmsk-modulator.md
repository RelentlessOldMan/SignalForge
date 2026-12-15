# ADR 0861: GMSK modulator

Status: accepted, 2026-12-15.

## Context

MSK is built (ADR 0780), and that ADR names GMSK, MSK with a Gaussian-filtered frequency pulse,
as not covered. GMSK is the modulation of GSM, Bluetooth's basic rate and many low-power links:
its spectrum falls off far faster than MSK's, which is why it is used, at the price of
intersymbol interference set by `BT`, the filter's 3 dB bandwidth times the symbol time.

## Decision

- `gmsk_modulate(bits, samples_per_symbol, bt)` in `modulation` (C# `Modulation.GmskModulate`).
  A detector is a separate slice.
- The phase is `π/2·Σ_k a_k·p(t − k − ½)`, `p` the integral of the rectangle of one symbol
  through the Gaussian filter, normalised to rise from 0 to 1, so each bit still turns the phase a
  quarter turn in all. `p` is evaluated in closed form from `erfc`, not by sampling and
  filtering, so there is no filter length, sample-rate-dependent error or truncation choice to
  agree on, and the result does not depend on `sps` beyond where it is sampled.
- **No truncation of the pulse** beyond where it is within 1e-44 of 0 or 1 (14 standard
  deviations of the Gaussian, in `c·(τ ± ½)`): the usual 3- or 4-symbol cut is a hardware
  approximation, and leaving it out keeps `BT → ∞` exactly `msk_modulate` and every case
  computable from first principles. Bits contribute only between the first bit and the last: no
  padding symbols are assumed, so the first samples already lean toward the first bits, and a
  caller who wants a settled start prepends bits.
- The pulse is computed in a rearranged form, for `τ ≤ 0`,
  `τ·(Φ(y₁) − Φ(y₂)) + (Φ(y₁) + Φ(y₂))/2 − ϕ(y₁)·expm1(c²τ)/c`, and mirrored for `τ > 0`.
  The textbook `H(τ + ½) − H(τ − ½)` with `H(x) = x·Φ(cx) + ϕ(cx)/c` subtracts two values of
  size `1/c`, so it loses all its digits as `BT` goes to 0, and the `expm1` of `c²τ` would
  overflow for `τ > 0` at large `BT`; the mirror avoids both.
- `bt` must be positive and finite, and so must `c = 2π·BT/√(ln 2)`, which rejects `bt` above
  about 1.3e307 instead of letting `0·∞` make a NaN. Arguments as for MSK otherwise.
- Expected values come from the closed form in 60-digit decimal in a stdlib generator, with
  `erfc` from its Maclaurin series, checked against Simpson's rule on the filtered rectangle and
  by hand at the centre of a lone bit (`p(0) = ½`, phase π/4). Tolerance 1e-12 absolute.

## Consequences

- GMSK waveforms can be generated for spectra, links and test signals; detection (a Laurent
  approximation or a Viterbi receiver) is a later slice.
- The output agrees with `msk_modulate` to 1e-7 at `BT = 1e6` and exactly at `BT = 1e300`; tests
  in both languages check that, and that inverting the bits conjugates the output.
