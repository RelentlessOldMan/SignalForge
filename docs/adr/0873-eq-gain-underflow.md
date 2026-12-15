# ADR 0873: an EQ gain that underflows to 0 is invalid_argument

Status: accepted, 2026-12-15.

## Context

The shelving and peaking EQ sections (ADR 0282) use `A = 10^(gain_db/40)`. A `gain_db` past about
12330 overflows it, and that was already `invalid_argument`. Below about −12930 it underflows to
0. Python then divided by zero (`α/A` in the peaking section, and `b/a0` with `a0 = 0` in the
shelves at a frequency near 0 or fs/2), raising `ZeroDivisionError`. C# got infinite or NaN
coefficients and rejected the design as a pole on the unit circle, naming no parameter.

## Decision

- `A = 0` is `invalid_argument` naming `gain_db` ("10^(gain_db/40) underflows to 0"), checked with
  the other arguments, before the design.
- A subnormal `A > 0` goes on to the design as before; the stability check judges it.
- `tilt_eq` shares `10^(gain_db/40)` in Python but already rejected `T = 0` in both languages as an
  unstable design, so it is unchanged.

## Consequences

- No finite arguments raise `ZeroDivisionError`. Every design with `A > 0` is unchanged.
