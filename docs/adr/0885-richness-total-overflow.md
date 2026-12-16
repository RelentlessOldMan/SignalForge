# ADR 0885: Menhinick's, Margalef's and Gleason's indices take a scaled total when it overflows

Status: accepted, 2026-12-15.

## Context

Menhinick's index `k/√N`, Margalef's `(k − 1)/ln N` and Gleason's `k/ln N` (ADRs 0541 to 0543)
take the total `N` of the record in order. Values whose total is past the largest double made
`N` infinite, and each index came back 0: four values from 1e308 to 1.7e308 give a Menhinick
index near 1.5e-154 and a Margalef index near 0.0028. Found by the near-max scale fuzz
(Menhinick's index) and a probe of the same family at 1e307.

## Decision

- Where the ordered total is infinite, it is taken again of the values times 2^-64, in the same
  order, so `N = S·2^64` with `S` finite (a record would need 2^64 values near the largest
  double to overflow again). Then `√N = √S·2^32` and `ln N = ln S + 64·ln 2`.
- Every record whose total is finite keeps its old result bit for bit.
- The other diversity and concentration indices already divide by the largest value first, or
  depend only on shares, and agreed with their scaled records.

## Consequences

- The three indices are right for any finite record.
