# ADR 0982: Block interleaving of no values gives no values for any block size

Status: accepted, 2026-12-25.

## Context

An empty input is a whole number (zero) of blocks of any size, and C# `BlockInterleave` and
`BlockDeinterleave` returned an empty result for rows and columns of `2^31 − 1`. Python
reshaped the input to `(-1, R, C)`, and NumPy refuses that shape when `R·C` times the item size
passes its limit, even with no elements: `ValueError: array is too big`. Found by a deep review
of the coding module.

## Decision

Python returns an empty copy of the input (its dtype kept) once the arguments are checked,
before reshaping, in both functions.

## Consequences

- 2 vectors (`empty_huge_blocks`, rows and columns `2^31 − 1`); mutants 2 of 2.
