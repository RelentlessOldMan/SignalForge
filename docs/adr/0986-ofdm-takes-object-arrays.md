# ADR 0986: OFDM takes object arrays

Status: accepted, 2026-12-25.

## Context

Python's `ofdm_modulate` and `ofdm_demodulate` checked their symbols and samples with their own
dtype test (integer, float or complex), so an object array of numbers, which every other sample
input takes (`sample_values`, ADR 0622), was refused, while an empty bool or string array was
taken. Found by a deep review of the modulation module.

## Decision

OFDM's input check uses `sample_values`, then checks one dimension and finite values as before.

## Consequences

- Python only; C#'s `Complex` spans can't hold anything else. An object array of numbers is
  now taken; bools and strings are refused, empty or not; the error for a 2-D input now says
  "must be one-dimensional", like the other sample inputs. A Python test checks object arrays
  against complex arrays, and bools and strings refused, in both directions. Mutants 2 of 2.
