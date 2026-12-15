# ADR 0857: An equalizer decision on a NaN output names the samples

Status: accepted, 2026-12-14. Follows ADR 0841.

## Context

From the ADR 0841 lead: `lms_equalizer(samples=[1e308] * 3, training=[], num_taps=3, step=1,
decision="psk8", initial_taps=[1, 1, 1])` overflows, and the next output is NaN. The decision on it
went through the hard demapper, which raised `symbols must not be NaN` in Python and named
`symbols` in C#: a parameter of the demapper, not of the equalizer. With `decision="qpsk"` it raised
nothing, as the QPSK hard decision reads a NaN as bit 0, and the equalizer went on with that made-up
reference. The RLS and decision-feedback equalizers (with or without `forgetting`) do the same.

## Decision

Before a decision, the LMS, RLS and decision-feedback equalizers check the output: a NaN in either
part is `invalid_argument`, naming `samples` (`samples are too large: the equalizer output
overflowed to NaN`). The inputs are all checked finite, so only an overflow makes a NaN output,
and the samples are what to scale down; the taps play a part, but they are normal values in every
case found. Outputs without a decision (training, pilots, or no decision) are unchanged: a NaN there
is returned, as before. The rule is in the conventions, under the LMS equalizer.

This changes behavior for `decision="qpsk"`, which raised nothing before. The QPSK hard demapper
reading NaN as bit 0 while every other hard demapper rejects it is a separate lead in
`docs/status.md`.

## Consequences

- Tests in both languages fail on the old code: every decision, through LMS, RLS and both
  decision-feedback forms, and a NaN in the real part only or the imaginary part only.
- Mutants 11 of 11 (7 in C#, 4 in Python).
