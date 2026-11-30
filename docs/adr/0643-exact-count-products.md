# ADR 0643: Products of counts as exact whole numbers

Status: accepted, 2026-11-30.

## Context

The 2x2 table measures multiply up to four counts, and the conventions say these products
are exact integers converted to a double once. Python's ints are exact; C# held them in
`long`, which wraps past `2^63`. A product of three counts wraps once they pass 2 097 151,
and one of four once they pass about 55 109, so a table of 220 000 values was enough. In C#,
`log_odds_ratio_standard_error` and its relatives gave NaN, `fossum_coefficient` a negative
value, and `risk_difference_standard_error` a value wrong in the sixth digit, while Python
gave the right ones.

A sweep of the C# library for products of counts, after the same fault in Kendall's W
(ADR 0642), found them.

## Decision

- Counts and their products are exact whole numbers: Python ints in Python, `Int128` in C#,
  which holds a product of four counts of any input that fits in memory. Each is converted
  to a double once, as Python's `float(int)` does; .NET's `Int128` to `double` conversion
  rounds the same way (checked on 200 000 values, halfway cases among them).
- This covers `risk_difference_standard_error`, `risk_difference_wald_z`,
  `log_odds_ratio_standard_error`, `log_odds_ratio_wald_z`,
  `haldane_log_odds_ratio_standard_error`, `log_relative_risk_standard_error`,
  `log_relative_risk_wald_z`, `yule_q_standard_error`, `yule_y_standard_error`,
  `fossum_coefficient` and `dennis_coefficient`. Products of two counts stay in `long`,
  which holds them for any array C# can hold.

## Consequences

- Tests in both languages check one table per function, past `2^63`, against the formula
  worked out in doubles from the counts.
