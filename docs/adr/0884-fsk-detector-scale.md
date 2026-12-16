# ADR 0884: The FSK square-law detector rescales blocks whose energies overflow or underflow

Status: accepted, 2026-12-15.

## Context

`fsk_demod_noncoherent` (ADR 0054) decides each block by the largest `|c_m|² = re² + im²`. The
decision does not depend on the samples' level, but the energies do: samples near 2^600 made
every energy infinite and samples near 2^-600 made every energy 0, so every symbol tied and
decided label 0. Below about 2^-530 the energies are subnormal and close labels round to a tie.
Found by a scale fuzz that puts each function's input just under the largest double and at a
level where squares underflow, after ADR 0880 fixed the same fault in the GMSK detector.

## Decision

- The energies are computed as before. Where a block has an energy that is not finite, or its
  largest energy is below 2^-968 (so the energies near it are not all normal, and a tie may be
  rounding), the block's samples are multiplied by `2^-m`, `2^m` just above the largest
  `|Re|` or `|Im|` in the block, and its energies computed again. That scaling is exact for
  normal samples and does not change the decision.
- Every other block keeps its old energies, so its decision is unchanged.

## Consequences

- The detector decides the same bits at any level from subnormal samples up to the largest
  double.
- The link runner's own energies (timing search) are not changed; a link's samples are near 1.
