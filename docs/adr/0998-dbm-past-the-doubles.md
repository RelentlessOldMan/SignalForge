# ADR 0998: dBm conversions past the doubles

Status: accepted, 2026-12-26.

## Context

A deep review of the units module found that the dBm conversions overflowed or underflowed in
their intermediate products in both languages, where the result is an ordinary double:

- `vrms_to_dbm(1e200)` gave `+inf` for 4013.01 dB, `vrms_to_dbm(1e-200)` `-inf` for −3986.99 dB,
  and `vrms_to_dbm(1, impedance=5e-324)` `+inf` for 3263.06 dB: `V²/R/1e-3` left the doubles.
- `w_to_dbm(1e306)` gave `+inf` for 3090 dB: `P/1e-3` overflowed.
- `dbm_to_w(3100)` gave `+inf` for 1e307: `10^(dBm/10)` overflowed before the `1e-3`.
- `dbm_to_vrms(3100)` gave `+inf` for 2.236e154, and `dbm_to_vrms(-3300)` gave 0 for 2.236e-166.

## Decision

Each conversion keeps its direct form wherever its intermediate (`P/1e-3`, `1e-3·10^(dBm/10)`,
`V²/R/1e-3`, `1e-3·10^(dBm/10)·R`) is a normal double, so ordinary results are unchanged bit
for bit. Where that intermediate is infinite or below the smallest normal double, while the
argument is finite, it takes another route:

- `w_to_dbm`: `10·log10(P) + 30`.
- `dbm_to_w`: `10^((dBm − 30)/10)`.
- `vrms_to_dbm`: `20·log10(V) − 10·log10(R) + 30`.
- `dbm_to_vrms`: `√R · √1e-3 · t · t` with `t = 10^(dBm/40)`. Neither product leaves the doubles
  unless the result does: `t` is finite and normal over the whole range where the result is
  finite and nonzero, and `(a·t)·t` lies between `a` and `a·t²`.

Zero and infinite arguments give the same results as before.

## Consequences

- Eighteen vectors in `units.json`, from 40-digit decimals of the formulas in the conventions.
  Fourteen of them failed before the change.
- Mutants 13 of 13.
