# ADR 0781: Offset QPSK

Status: accepted, 2026-12-09.

## Context

QPSK symbols change I and Q at the same instant, so the signal can pass through zero, a 180°
step. Offset QPSK delays Q by half a symbol, so only one rail changes at a time and the largest
step is 90°. It is the modulation of IEEE 802.15.4's 2.4 GHz PHY and of several satellite links.
MSK (ADR 0780) is the same structure with half-sine pulses; the rectangular form is the plain
one.

## Decision

- Two functions in `modulation` (C# `Modulation`): `oqpsk_modulate(bits, samples_per_symbol)`
  and `oqpsk_demodulate(samples, samples_per_symbol)`.
- The symbols are `qpsk_map(bits)`, with its checks. I of symbol `i` is held for `sps` samples
  from `i·sps`. Q is held from `i·sps + sps/2`. `sps` must be even and at least 2, so the delay
  is a whole number of samples.
- For `n ≥ 1` symbols there are `n·sps + sps/2` samples, so the last Q is whole. Q is 0 for the
  first `sps/2` samples and I is 0 for the last `sps/2`. No bits give no samples, not a lone
  half symbol. The output is the samples with their real and imaginary parts set separately,
  not a complex product, so a zero part is +0.
- The detector is integrate-and-dump. I is summed over `i·sps … i·sps + sps − 1` and Q over the
  same window moved `sps/2` later. A sum below 0 decides bit 1, and 0 decides bit 0, as
  `qpsk_demap_hard` does. The input must have no samples, or `n·sps + sps/2` for some `n ≥ 1`;
  half a symbol alone is refused. The samples must be finite. The timing and the phase are
  taken as known.
- No `oqpsk_ber_theory`. Each rail is an antipodal decision on `sps/√2` with noise of variance
  `sps·N0/2`, which is `Q(√(2Eb/N0))` per bit. That is `qpsk_ber_theory`: offsetting the rails
  changes the envelope, not the error rate.

## Consequences

- 21 vectors in a new `oqpsk.json` from `generators/oqpsk.py`, 9 of them errors:
  - the modulator, by hand and from the definition;
  - noiseless round trips, where the expected value is the input;
  - hand sums, ties and a real input.
- Tested in both languages:
  - the rails against `qpsk_map`;
  - the zero half symbols at each end;
  - the unit envelope between them;
  - round trips with gain;
  - that plain QPSK read as OQPSK goes wrong;
  - ties and empty inputs;
  - a Monte-Carlo run at 6 dB against `qpsk_ber_theory`.
- Not covered: shaped pulses (other than MSK's half-sine), timing and carrier recovery, and
  OQPSK in the link.
- Mutants 20 of 20.
