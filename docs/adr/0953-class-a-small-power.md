# ADR 0953: the Class A density with variances under the normal doubles

Status: accepted, 2026-12-17.

## Context

The review of ADRs 0948 to 0951 found, and probes confirmed, two losses in `class_a_pdf` where a
variance `sₘ` is under the normal doubles (below `2^−1022`):

- `sₘ = P·((m/A + G)/(1 + G))` and `π·sₘ` round there, keeping only a few bits. At `P = 1e-300`,
  `A = 30`, `G = 1e-20` and `z = 0` the density was off by `5.4e-5`.
- `r² = |z|²` near the peak is then under the normal doubles too and rounds before the division by
  `sₘ`, the mirror of ADR 0951: at `z = 1.3e-160` the same density was off by `2.7e-4`. At
  `P = 1`, `A = 1`, `G = 1e-320` the variance is the convention's own double, but `r²` still
  rounds: `z = 5.5e-160` was off by `1.6e-4`.

The code's comment said a subnormal `sₘ` takes the log form; only an overflowing factor did.

## Decision

- The density scales: `p(z; P) = 2^−2h·p(z·2^−h; P·2^−2h)`. Where the smallest `sₘ` is under the
  normal doubles and `h`, the floor of half `P`'s exponent (`frexp`'s exponent in Python,
  `ILogB + 1` in C#), is negative, the variances are taken at `P·2^−2h`, which is near 1, and `z`
  at `z·2^−h`; each term is put back by `2^−2h`. Where that product would leave the normal
  doubles, the term is taken in logs with `ln sₘ + 2h·ln 2`. `h = 0` elsewhere, so nothing changes
  there, and a subnormal ratio at `P` near 1 keeps the convention's double.
- `r²` under the normal doubles and not 0 is taken at `2^−2k`, `k` the larger part's exponent plus
  251 (in `ILogB` terms), so the scaled `r²` is near `2^−500`, and the `2^2k` is put back after the
  division by `sₘ`, as ADR 0951 does past the top.
- The generator takes a subnormal `sₘ` at `P < 1/2` as `P` times the double ratio, and a subnormal
  `|z|²`, in 40-digit decimals; at `P ≥ 1/2` a subnormal `sₘ` stays the convention's double.

## Consequences

- At the probe points the density is now right to about `4e-16`, and to about `1e-13` at `P = 1`,
  where the term in logs keeps `ln s₀ = −736`.
- Bit for bit wherever every `sₘ` and `r²` are normal doubles. One existing vector,
  `subnormal_variance_peak`, moves by `3.5e-15`: its subnormal `|z|²` is now exact in the generator,
  and the new value matches that independent reference; the old code still passes it within its
  `1e-12`.
- Six new vectors, which the old code fails: among them `P = 3` (the gate on `h`), `P = 0.25` (the
  term in logs with `h ≠ 0`) and `P = 1e-300` at `z = 1.2e-148`, where the last term at `P·2^−2h`
  is under the normal doubles though its exponential is not.
