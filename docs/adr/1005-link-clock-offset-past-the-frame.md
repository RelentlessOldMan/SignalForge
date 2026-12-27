# ADR 1005: A link clock offset past the frame

Status: accepted, 2026-12-27.

## Context

The link takes `clock_offset_ppm` up to `1e5` in size. A positive offset is a slow receive
clock: the receiver reads `1/(1 + ppm·10⁻⁶)` as many samples. With `clock_offset_ppm = 1e5`
and 1000 symbols at 4 samples a symbol, the 4040 transmitted samples become 3672, and the
matched filter's 3712 hold 928 symbols, fewer than the frame.

A deep review of the link module found that the single-carrier receiver then searched for the
frame over no offsets. Python failed with "attempt to get argmax of an empty sequence" (or, with
an equalizer, in its preamble search), and C# with an `ArgumentOutOfRangeException` naming no
parameter. Short frames were fine: the filter's tails cover the shortfall up to about 200
symbols. The FSK receiver pads its input to the transmitted length, and OFDM bounds the offset
by its cyclic prefix, so neither failed.

## Decision

If the receiver's symbol stream has fewer than `num_symbols` symbols, the config is an invalid
argument: `ValueError` in Python, `ArgumentException` naming `config` in C#, each message
naming the clock offset and the frame length.

Padding the stream with zeros instead, as FSK does, was not taken: the frame search would
pick a start from noise or zeros and report bit errors for symbols that never arrived.

## Consequences

- Two vectors at `clock_offset_ppm = 1e5` and 1000 symbols, with and without the equalizer.
  The C# runner now maps `clock_offset_ppm` and `equalizer_taps`. The old errors were already
  `ValueError` and an `ArgumentException` subclass, so the vectors pinned nothing new; tests
  in each language check the message and, in C#, the parameter name, and failed before. Tests
  at 20207 and 20207.5 ppm, where the receiver gets exactly 1000 symbols and then 999, pin the
  boundary. Mutants 6 of 6 (a wrong parameter name fails the build, analyzer CA2208).
- A config is checked against a length found only by running the channel, so the limit on
  `clock_offset_ppm` depends on the frame length; the conventions give the example.
