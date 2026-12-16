# ADR 0924: Mueller and Muller timing recovery

Status: accepted, 2026-12-16.

## Context

Gardner timing recovery (ADR 0043) needs a sample between symbols and works without decisions.
The Mueller and Müller detector, the other standard choice, reads one sample per symbol and uses
decisions; it is what a receiver uses once it runs at about one sample per symbol, or when the
excess bandwidth is small and Gardner's detector gain falls.

## Decision

- `mueller_muller_timing(samples, samples_per_symbol, kp, ki, *, start=0.0, half_width=8)`, C#
  `Sync.MuellerMullerTiming`, beside `gardner_timing`, with the same arguments, checks, PI
  update, step limits and `TimingRecovery` result; the two share one private loop that differs
  only in the detector.
- The detector is the complex form `Re{conj(d_k)·z_(k−1) − conj(d_(k−1))·z_k}` with decisions
  `sgn(re) + j·sgn(im)`, `+1` at 0: one detector for BPSK and QPSK, the imaginary terms adding
  nothing for real BPSK. The order of the two terms makes it positive when sampling late, the
  same sign as Gardner's, so the loop update is shared.
- Decisions are not scaled to the constellation: scaling would change only the detector gain,
  which callers measure or set through `pi_loop_gains` anyway.
- `samples_per_symbol` stays at least 2, as for Gardner, so the step limits mean the same thing.
- Vectors from a stdlib generator (the kernel and I0 written out as in `timing_loop.py`): two
  cases worked by hand on the sample grid, the rest the recurrence on sinc-shaped bursts.

## Consequences

- A constellation-specific decision (8-PSK, QAM) would be a separate function or argument.
- A pulse with a double zero at `±T` (such as sinc²) gives this detector no slope; raised
  cosine pulses, the usual matched-filter output, do.
