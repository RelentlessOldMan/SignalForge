# ADR 0966: PSK block phases scale each block

Status: accepted, 2026-12-24.

## Context

The synchronization estimates scale their input by a power of two so `|z|⁴` and higher powers
neither overflow nor underflow (ADR 0887). Python's `qpsk_block_phases`, `psk8_block_phases` and
`psk16_block_phases` scaled the whole record by the power of two of its largest part before
cutting it into blocks, so a block far below another was flushed or rounded in the subnormals
before its own phase estimate rescaled it. On blocks of one symbol `[1e300, 1e-300·e^{0.3j}]`
Python gave `[π/4, 0]` (QPSK), `[0, 0]` and `[0, 0]`, where C#, which cuts the raw symbols and
lets each block's estimate scale itself, gave `[π/4, 0.3 + π/4]`, `[0, 0.3]` and
`[0, 0.3 − π/8]`. A subnormal block after a normal one lost about 5·10⁻¹⁴. Found by a deep
review of the synchronization module.

## Decision

The block phases check the record without scaling it; each block is scaled by its own power of
two in its phase estimate, as C# does and as the conventions' "multiplies the block" says.

## Consequences

- Python now agrees with C#; C# is unchanged.
- 6 vectors in `vectors/cases/sync_block_scale.json`, from `atan2` of the stored parts and the
  unwrap rule (generator `vectors/generators/sync_block_scale.py`).
