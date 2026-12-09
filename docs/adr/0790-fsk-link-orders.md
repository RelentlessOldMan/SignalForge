# ADR 0790: 8- and 16-FSK in the link

Status: accepted, 2026-12-09

## Context

The link runs 2- and 4-FSK with noncoherent detection ([ADR 0057](0057-fsk-link.md)). The
modulator, the noncoherent detector and the closed-form error rate already take `M` = 8 and 16
([ADR 0054](0054-fsk.md)), so only the link's list of names and its bits per symbol kept the
larger orders out.

## Decision

- `modulation` also takes `"fsk8"` and `"fsk16"`: `M` = 8 or 16, `k = log2 M` = 3 or 4 bits per
  symbol, everything else as ADR 0057 has it: modulation index 1, timing from the whole stream's
  detector energy, the frame from the preamble's known tones, `fsk_ber_theory(eb_n0_db, M)`.
- `samples_per_symbol` must be at least `M`, as before: the `M` tones `h·a/2` cycles per symbol
  apart are orthogonal over a symbol only if the samples resolve them. The default of 4 is
  therefore rejected for both new orders; there is no automatic choice.
- C# codes 9 (`"fsk8"`) and 10 (`"fsk16"`); the equalizer and multipath checks reject them as
  they reject the other FSK names.

## Consequences

- Noiseless runs at 8 to 32 samples per symbol find the delay and decide every bit, with carrier
  offsets to 35 Hz and clock offsets of ±60 ppm at 1000 Bd.
- 8-FSK at Eb/N0 5 dB gives 774 bit errors in 60000 against 773 from theory (Python); 16-FSK at
  4 dB gives 1338 in 80000 against 1300. Three link configs are compared across the languages:
  8-FSK at 5 dB gives 764 and 845 errors against 773, 16-FSK at 4 dB gives 1377 and 1378 against
  1300.
- Larger orders (32 and up) are not offered: `fsk_modulate` stops at 16.
- 19 Python and 19 C# tests fail on the old code; mutants 10 of 10.
