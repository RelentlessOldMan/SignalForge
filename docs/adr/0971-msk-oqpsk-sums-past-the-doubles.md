# ADR 0971: The MSK and OQPSK detectors rescale a sum that passes the doubles

Status: accepted, 2026-12-24.

## Context

`msk_demodulate` decides each boundary by the sign of a matched-filter sum and
`oqpsk_demodulate` each rail by the sign of a symbol's sum. Only the sign is used, so the
decision does not depend on the samples' level, but the sums do: with samples near the largest
double a sum passed +∞ before its negative terms were added. C# then decided the wrong bit
without an error (OQPSK `[a, a, −a, −a, −a, −a, 0, 0, 0]`, `sps = 6`, `a = 1.7·10³⁰⁸`, gave bit
0 for the negative sum `−2a`), and Python raised `RuntimeWarning`, an error under the test
filter, and decided wrong with warnings off. Found by a deep review of the modulation module,
the same fault ADRs 0880 and 0884 fixed in the GMSK and FSK detectors.

## Decision

- The sums are computed as before. Where one is not finite (the samples are finite, so it
  passed the doubles), that sum alone is computed again over its samples times `2^−k`: for OQPSK
  `2^k` is the smallest power of two above `sps` (`k` is the bit length of `sps`), for MSK above
  the window's `2·sps − 1` samples. Every weight is at most 1, so no partial sum of the scaled
  samples can pass the doubles. The scaling is exact for samples above `2^(k − 1022)`, which do
  not change the sign of a sum that reached +∞ or −∞.
- Every other sum keeps its old value, so its decision is unchanged.

## Consequences

- The detectors decide the same bits at any finite level.
- Python's summation order (NumPy's) and C#'s (in sample order) are not the same, as before;
  they can differ only where a sum is within a rounding of 0.
- A vector in each of `msk.json` and `oqpsk.json`, a Python test in each module at three levels;
  mutants 5 of 5 (one Python mutant first survived because NumPy's strided dot summed the
  first window in an order that kept its sign; the window was changed to one that does not).
