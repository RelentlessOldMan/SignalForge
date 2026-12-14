# ADR 0823: Harmonic centroid on scaled frequencies

Status: accepted, 2026-12-14. It amends ADR 0145, from the review of ADRs 0141 to 0160.

## Context

`harmonic_centroid` summed `√h·t` and `√h·(t − c)²` on the frequencies as given. Near the
largest double the sums passed it: tones `2^1023` and `1.5·2^1023` gave centroid and spread
`inf`, and tones near `1e200` a spread of `inf`. Below `2^−511` the squared deviations lost
digits: tones `2^−1000` and `3·2^−1000` gave spread 0 for `2^−1000`. Subnormal heights on tiny
frequencies gave products below the doubles: centroid 0. Both languages did this.

## Decision

The frequencies are divided by `2^q`, `q` the exponent of the largest matched one, exactly, so
the largest lies in `[1, 2)`. The centroid and spread are multiplied by `2^q` once at the end.
The heights are not scaled: with the weights `√h` in `[2^−537, 2^512]` no sum can pass the
doubles, and a term that falls below them is more than 480 binary orders under the largest
tone's, so it is lost to rounding anyway. Wherever the old sums were normal, both results are
the old ones to the bit.

## Consequences

- Three vectors by hand, with a relative tolerance only: the huge and tiny tone pairs above, and
  tones `2^−1060` and `3·2^−1060` with heights `2^−1074`.
- Tests in both: frequencies times `2^900`, `2^−1000`, `2^−1040` give the results times the same
  power exactly; heights times `2^−1070` or `2^1018` leave them unchanged.
