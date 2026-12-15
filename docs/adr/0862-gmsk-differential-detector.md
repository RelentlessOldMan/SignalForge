# ADR 0862: GMSK differential detector

Status: accepted, 2026-12-15.

## Context

The GMSK modulator is built (ADR 0861) without a detector. The optimum receivers (a Viterbi
detector on the phase trellis, or Laurent's decomposition with a matched filter) need a choice of
trellis depth or pulse count and a known carrier phase. Many GMSK receivers instead detect the phase
change over a symbol, which needs neither.

## Decision

- `gmsk_demodulate(samples, samples_per_symbol)` in `modulation` (C# `Modulation.GmskDemodulate`)
  is one-symbol differential detection: bit `k` is 1 when the phase rises from the first sample
  of symbol `k` to its last, the sign of `Im(x[(k + 1)·sps − 1]·conj(x[k·sps]))`, with that
  imaginary part written out so both languages compute it identically. A tie (zero samples) is 0.
- It uses only samples inside the symbol, so it decides every symbol with no sample past the end;
  the span is `(sps − 1)/sps` of a symbol, which is why `sps ≥ 2`.
- It needs no carrier phase or amplitude, and reads MSK too. Noiseless GMSK decodes without error:
  over every 9-bit pattern the angle of each decision stays clear of a tie (at least 0.015 rad at
  `BT = 0.2`, `sps = 2`; 0.24 rad at `BT = 0.3`; 0.45 rad at `BT = 0.5`). The price is about 3 dB
  in noise against a coherent detector.
- Vectors: noiseless waveforms from the generator's own closed form decide the bits they carry,
  with each decision checked to be at least 0.01 rad from a tie; ties and a short sequence by hand.

## Consequences

- GMSK links can be run end to end. A coherent detector (Laurent or Viterbi), and a BER theory for
  this detector, are later slices.
