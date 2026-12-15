# ADR 0858: The QPSK hard decision rejects NaN

Status: accepted, 2026-12-14. Follows ADR 0857.

## Context

Found for ADR 0857: `qpsk_demap_hard` (C# `QpskDemapHard`) read a NaN, in I or Q, as bit 0, in
both languages. Every other hard decision (BPSK, PAM-4, PAM-8, 8-PSK, 16-PSK, 16-, 64- and
256-QAM) rejects a NaN in either part as `invalid_argument`, as their conventions say; the QPSK
convention said nothing. A NaN has no sign, so bit 0 was a made-up decision, not a rule.

## Decision

The QPSK hard decision rejects a NaN in either part as `invalid_argument` (`symbols must not be
NaN`), as the others do, and the convention says so. Two vector cases, `qpsk_demap_hard.nan` (NaN
in I) and `qpsk_demap_hard.nan_q` (NaN in Q), carry it to both languages.

The QPSK link runner calls the hard decision on its equalized output and in its decision-directed
phase tracker. A NaN there could only come from an overflow; it now raises instead of counting as
bit 0. The link configs in `vectors/links/` are unaffected.

## Consequences

- Both new cases fail on the old code in both runners.
- Mutants 4 of 4 (3 in Python, 1 in C#; the shared C# NaN check's either-part logic is already
  covered by the other demappers' `nan_q` cases).
