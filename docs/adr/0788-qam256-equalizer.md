# ADR 0788: 256-QAM decisions in the equalizers

Status: accepted, 2026-12-09.

## Context

The LMS, RLS and decision-feedback equalizers decide on `"qpsk"`, `"psk8"`, `"psk16"`, `"qam16"`
or `"qam64"` once their training runs out (ADRs 0066, 0069, 0076, 0077, 0785). 256-QAM has a
mapper and a hard demapper and, since ADR 0787, a carrier loop, but no equalizer decision. The
link needs one before it can carry 256-QAM with an equalizer.

## Decision

- `decision="qam256"` (C# `"qam256"`) is accepted by `lms_equalizer`, `rls_equalizer` and
  `dfe_equalizer`.
- The reference is `qam256_map(qam256_demap_hard(y))`, as for the other modulations, so its ties
  go the hard demapper's way.
- The pilots' slip step stays `σ = π/2`, the turn that takes 256-QAM onto itself.

## Consequences

- 4 vectors, added to the existing generators, from the conventions' recurrence run step by step
  there, with 256-QAM decided independently from the bit rules and the PAM-16 rule:
  - `equalizer.json`: `lms_equalizer.qam256_center_given` (every decision right after training,
    checked there) and `qam256_ties_by_hand` (0 and the edges 8, 4, 2 and 14, checked against the
    by-hand errors);
  - `dfe.json`: the same two for `dfe_equalizer`.
- Tested in both languages:
  - the decisions near and off the points, against the mapped hard decisions;
  - RLS equal to the DFE with forgetting, and error-free after training;
  - a quarter turn the decisions cannot see, undone by the pilots;
  - the phase loop through an echo at 40 dB and 0.002 rad a symbol with no symbol errors, where
    the 64-QAM decision and the taps without the loop fail;
  - bad decision names.
- 4 vectors and 10 tests (5 in each language) fail on the old code; mutants 8 of 8.
- Not covered: 256-QAM in the `qpsk_link`.
