# ADR 0898: The conformance runners report any library error as a failed case

Status: accepted, 2026-12-16.

## Context

Both runners turned a library's bad-argument error (`ValueError`, `ArgumentException`) into a
pass or a failure, but let any other exception out. One such exception aborted the whole Python
run and the C# report, with no report written. That happened with ADR 0896's `OverflowError`, and
it would happen for any I/O error or library bug. `vectors/selftest/must_fail.json` already says
a wrong case must fail and never crash the run.

## Decision

Any other exception the operation raises fails that case, with the message `raised <type>: ...`
(Python) or `threw <type>: ...` (C#), and the run goes on. It never counts as `invalid_argument`.
A malformed case is still reported as a bad case.

## Consequences

- The selftest case `library_error_not_an_argument` (`read_wav` of a file that does not exist,
  expecting `invalid_argument`) failed on the old code in both suites by crashing, and now
  fails cleanly.
