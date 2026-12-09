# ADR 0785: 16-PSK decisions in the equalizers

Status: accepted, 2026-12-09.

## Context

The LMS, RLS and decision-feedback equalizers decide on `"qpsk"`, `"psk8"`, `"qam16"` or
`"qam64"` once their training runs out (ADRs 0066, 0069, 0076, 0077). Their pilots correct the
phase loop's cycle slips in steps of the constellation's symmetry, `π/4` for 8-PSK and `π/2` for
the others (ADR 0075). 16-PSK has a mapper and a hard demapper (ADR 0782) and carrier
synchronization (ADR 0784), but no equalizer decision. The link needs one before it can carry
16-PSK with an equalizer.

## Decision

- `decision="psk16"` (C# `"psk16"`) is accepted by `lms_equalizer`, `rls_equalizer` and
  `dfe_equalizer`.
- The reference is `psk16_map(psk16_demap_hard(y))`, as for the other modulations, so its ties
  go the hard demapper's way.
- The pilots' slip step is `σ = π/8`, the turn that takes 16-PSK onto itself. A slip of `m·π/8`
  is corrected in one step of `m·σ`.

## Consequences

- 5 vectors, added to the existing generators, all from the conventions' recurrence run step by
  step there, with 16-PSK decided independently by `atan2`:
  - `equalizer.json`: `lms_equalizer.psk16_center_given`;
  - `dfe.json`: `dfe_equalizer.psk16_center_given`, `pilots_undo_a_psk16_slip_by_hand` (checked
    against the by-hand outputs), `pilots_psk16_window_one` and `rls_psk16_pilots`.
- Tested in both languages:
  - the decisions near and off the points, against the mapped hard decisions;
  - RLS equal to the DFE with forgetting, and error-free after training;
  - a π/8 slip that the decisions cannot see, corrected after the window, and slips of
    −3π/8, π/4 and 5π/8 corrected in one step;
  - the phase loop through an echo at 32 dB with no symbol errors, where the 8-PSK decision
    fails.
- 5 vectors and 8 tests fail on the old code; mutants 8 of 8.
- Not covered: 16-PSK in the `qpsk_link`.
