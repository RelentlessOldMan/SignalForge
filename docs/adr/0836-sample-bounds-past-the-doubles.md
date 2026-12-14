# ADR 0836: Sample bounds past the doubles

Status: accepted, 2026-12-14. From the review of ADRs 0161 to 0180.

## Context

Several measurements turn a time into a sample count as `⌊t·fs + 1/2⌋` and clip it to the
length:

- `clarity` and `definition` (`time`);
- `iacc` (`max_lag`);
- `lateral_fraction` (`start`, `stop`);
- `block_leq` (`duration`);
- `gcc_phat` (`max_delay`, `⌊t·fs⌋`).

Each input is finite, but the product can pass the largest double. C# floors `inf` to `inf` and
clips it to the length. Python's `math.floor(inf)` raised `OverflowError`, which is not
`invalid_argument`, where the answer is finite. For example, `definition([1, 1], 1e300,
time=1e300)` is 1.

This is the same fault ADR 0833 fixed for the pitch lags.

## Decision

Python caps each product at `2^62` before the floor. Every bound is then clipped to the length,
which is far below `2^62`, so the result is the same as C#'s. C# is unchanged.

## Consequences

- 6 vectors with hand values. 5 Python tests and all 6 vectors fail on the old code. 1 C# test
  pins the C# behaviour.
- `stage_support` floors fixed times (at most 0.1 s) times `fs`, which stays finite, so it is
  not changed.
