# ADR 0965: CFAR at each window's own scale, compared exactly

Status: accepted, 2026-12-24.

## Context

Past `2^±200` the CFAR detectors took the whole record at one power-of-2 scale, from its largest
cell (ADR 0697), so no training sum overflows. Cells far below that largest one were flushed or
rounded in the subnormals there: `ca_cfar([1e-300, 3e-300, 1e-300, 0, 0, 0, 2**202], 0, 1, 0.5)`
gave thresholds 0 and missed cell 1, whose exact threshold is `(√2 − 1)·2·10⁻³⁰⁰`. One unrelated
cell could also change another's detection: `os_cfar` on `[4u, 5u, 4u, 0, 0, 0, 0]`
(`u = 2^−1074`, rank 1, `pfa = 0.625`) detected cell 1, compared at a scale where `4.8u` is
normal, and lost it when a cell of 1 was appended, as `4.8u` then rounds to `5u`. The same held
in `go_cfar`, `so_cfar` and the 2-D detectors, in both languages. Found by a deep review of the
CFAR detectors.

## Decision

- Cell-averaging CFAR, one- and two-dimensional, takes each cell's training cells at the scale of
  the largest of them, by the old rule (its exponent past `2^±200`, else 0).
- Greatest-of and smallest-of CFAR take each side at its own scale, so a small side's mean is
  kept beside a far larger one. The two means `m·2^e` are compared exactly, by exponents and
  then mantissas.
- Ordered-statistic CFAR, one- and two-dimensional, takes the `k`-th cell unscaled: order does
  not depend on scale, and the threshold is scaled back from its exponents as before.
- Every detector compares the cell, unscaled, with `m·m_S·2^(j+j_S+e)` exactly: the product of
  the mantissas, rounded once, against the cell's mantissa shifted by the exponents' difference,
  clamped to ±3, where two binades apart decides. A subnormal threshold or one past the doubles
  no longer rounds before the comparison. In the generators of cell-averaging vectors, the sum
  and `k·S` are rounded to 53 significant bits, not to the subnormal grid, for the same reason.
- The thresholds are scaled back as before (ADRs 0706, 0708), with each cell's own exponent.

## Consequences

- Wherever the old scaled arithmetic stayed in the normal doubles, the bits are the same: no
  existing vector changed.
- 9 vectors, expected from exact fractions: `far_below_the_largest` for all six detectors,
  `subnormal_against_its_threshold` for `ca_cfar` and `os_cfar`, and `ca_cfar.huge_right_side`,
  a window whose largest cells are all on its right.
- Each cell's scale costs a pass over its training cells for its largest value.
