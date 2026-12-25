# ADR 0976: FSK and MSK make nothing per symbol when there are no symbols

Status: accepted, 2026-12-25.

## Context

With no input, `fsk_modulate`, `msk_modulate`, `fsk_demod_noncoherent` and `msk_demodulate`
still built what one symbol needs: the `sps` sample offsets and phases, the `M` tone references
of `sps` samples, or the matched filter of `2·sps − 1` taps. At `sps = 2^31 − 1` Python tried to
allocate 16 to 32 GiB to return nothing (at `2^30` `fsk_modulate` held 8 GiB before returning an
empty array), and C# `FskDemodNoncoherent` overflowed `order·sps` and threw `OverflowException`
or `IndexOutOfRangeException`, neither a bad-argument error. Found by a deep review of the
modulation module; the review named the detector, and a probe of every function that takes
`samples_per_symbol` found the other three in Python.

## Decision

Each of the four returns an empty result for empty input once its arguments are checked, before
it makes anything `sps` long, both languages (C#'s three others already did). The arguments are
still checked first, so a bad `order`, `sps` or `h` is `invalid_argument` with or without input.

## Consequences

- No output change for any input with symbols.
- 5 vectors by hand (each function's empty input at `sps = 2^31 − 1`, the detector at `M = 16`
  and 2), a Python test that empty input at `sps = 2^20` traces under 1 MiB (it traced 805 MB);
  mutants 4 of 4.
