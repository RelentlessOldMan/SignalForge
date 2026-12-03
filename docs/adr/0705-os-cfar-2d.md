# ADR 0705: two-dimensional ordered-statistic CFAR

Status: accepted, 2026-12-02.

## Context

Two-dimensional cell-averaging CFAR (ADR 0704) loses targets next to other targets: a strong
cell in the training rectangle raises the mean. Ordered-statistic CFAR (ADR 0699) is the usual
answer in one dimension, and range–Doppler maps need it in two.

## Decision

- `os_cfar_2d(power, guard, train, rank, pfa)` in Python `dsp`, `Dsp.OsCfar2D` in C#. It
  returns `CfarDetection2D` as `ca_cfar_2d` does.
- The training cells are those of `ca_cfar_2d`. `rank` counts among the training cells of a
  full window, `N_full = (2(g_r + t_r) + 1)(2(g_c + t_c) + 1) − (2g_r + 1)(2g_c + 1)`, and a cell
  with `N` of them uses `k = ⌈rank·N/N_full⌉`. That is `os_cfar`'s rule with `2·train` replaced by
  `N_full`, so one row with `guard = (0, g)`, `train = (0, t)` is `os_cfar` exactly.
- `α` is `os_cfar`'s, from each cell's own `N` and `k`, by the same bisection.
- Python takes each row's windows over a NaN-padded map, so cells outside the map sort last and
  are not counted; C# gathers each cell's training cells and sorts them.
- The argument checks and the power-of-2 scaling are shared with `ca_cfar_2d` in both languages.
  The scaling here matters only in the subnormals, where a threshold could otherwise round onto
  its own cell: OS-CFAR multiplies one cell, so it cannot overflow where the threshold fits.
- The rules and the formula are in `docs/conventions.md` → Detection.

## Consequences

- Tests in both languages:
  - hand values with `rank = 1`, `pfa = 1/2`, where `α = N`;
  - the largest of eight, and of five at an edge, against the closed-form product;
  - five window shapes against the definition, each cell's `α` checked from its own `N` and `k`;
  - one row against `os_cfar`, bit for bit;
  - the false-alarm rate in a 300 × 300 exponential map, within 0.0015 of 0.01;
  - exact scaling at `2^1020`, `2^−1000` and `2^−1060`;
  - a subnormal cell of 5 units of `2^−1074` above a threshold of 4.8 units, lost unscaled;
  - the argument rules, a rank outside `[1, N_full]` naming `rank`.
- Mutants caught in both languages: no scaling, and no scaling back; `≥` for `>`; the guard
  rectangle off by one either way; `k` from `2·(t_r + t_c)` or `rank` alone; `α` from `N_full`;
  cells outside the map counted; the `k`-th smallest off by one; each rank bound loosened.
- 16 vectors from a stdlib generator: training cells found cell by cell, `α` by bisection on the
  exact product in rationals, hand-checked cases with `α` of 8, 5, 3, 2 and 1. 8 are error cases.
- Not built: 2-D greatest-of and smallest-of CFAR, whose halves have no single natural split in
  two dimensions.
