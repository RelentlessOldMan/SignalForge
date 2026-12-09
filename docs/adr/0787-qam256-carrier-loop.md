# ADR 0787: 256-QAM carrier loop

Status: accepted, 2026-12-09.

## Context

256-QAM has a mapper and demappers (ADR 0776) and error rates. QPSK, 8-PSK, 16-PSK, 16-QAM and
64-QAM have decision-directed carrier loops on the shared recurrence (ADRs 0047, 0048, 0053,
0784). 256-QAM has none, so it cannot be tracked, equalized with a phase loop or run in the link.

## Decision

- `qam256_carrier_tracking(symbols, kp, ki, *, phase=0)` in `sync` (C# `Sync`), the shared
  recurrence with the 256-QAM decision, the same arguments and result as the other loops.
- Each part is decided as `qam256_demap_hard` decides it, and mapped back as `qam256_map` maps
  it. With `a = |v|` and `Tₖ = k/√170`:
  - `s_b = −1` when `a < T₈`;
  - `s_c = −1` when `T₄ < a < T₁₂`;
  - `s_d = −1` when `T₂ < a < T₆` or `T₁₀ < a < T₁₄`;
  - each is `+1` otherwise. The magnitude is `8 + s_b·(4 + s_c·(2 + s_d))`, negative when
    `v < 0`, times `1/√170`.
- The ties then go the same way as in the demapper, so `d = qam256_map(qam256_demap_hard(r))`
  exactly. That is the rule the vectors and tests check.

## Consequences

- An outer point, `15·√2/√170` from the origin, crosses a decision edge when turned by about
  0.047 rad, so the loop wants a small starting error: the link's preamble estimate gives one.
- 6 vectors added to `carrier_loop.json` by `generators/carrier_loop.py`. The decision there is
  built from the bit rules and the PAM-16 map rule. One symbol and the ties are by hand. The
  ties are off the axes, where the error reads both decisions.
- Tested in both languages:
  - one symbol by hand, and an inner point;
  - the decisions against the mapped hard decisions, ties included;
  - the integrator removing the lag;
  - tracking at Es/N0 34 dB without errors;
  - the lock to a multiple of π/2;
  - the mean slope `A`;
  - bad arguments.
- Mutants 16 of 16.
- Not covered: 256-QAM decisions in the equalizers, and 256-QAM in the link.
