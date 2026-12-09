# ADR 0786: 16-PSK in the link

Status: accepted, 2026-12-09.

## Context

16-PSK has a mapper and demappers (ADR 0782), error rates (ADR 0783), carrier phase and a carrier
loop (ADR 0784), and decisions in the equalizers (ADR 0785). The link (`qpsk_link`) runs QPSK,
16-QAM, 8-PSK, 64-QAM, FSK and OFDM, but not 16-PSK.

## Decision

- `modulation="psk16"` in `QpskLinkConfig`, 4 bits per symbol. It follows the 8-PSK path
  (ADR 0051) with one more doubling:
  - the coarse frequency is `power_frequency_offset(r, symbol_rate, 16)`;
  - the block phases are `psk16_block_phases`;
  - the preamble picks the multiple of π/8;
  - the carrier loop is `psk16_carrier_tracking`;
  - the decisions are `psk16_demap_hard`;
  - the theory is `psk16_ber_theory`.
- The equalizers, with or without feedback, decide with `decision="psk16"` (ADR 0785).
- In C#, the modulation code 7. The FSK and OFDM checks name their codes instead of testing
  `mod >= 4`.

## Consequences

- The coarse estimate covers only `|f| < Rs/32`, half the 8-PSK range: 31.25 Hz at 1000 Bd. The
  block phases need the residual to turn less than π/16 per block.
- Three link configs in `vectors/links/` run in both languages and are compared: noiseless with
  25 Hz, 14 dB, and a noiseless echo through the decision-feedback equalizer. At 14 dB, 112 and 119
  errors in 80000 bits (the random streams differ), against 114 from `psk16_ber_theory`.
- Tested in both languages:
  - no errors without noise, over offsets, phases and delays;
  - the coarse range: 40 Hz fails for 16-PSK and not for 8-PSK;
  - the BER at 14 dB within 0.7 to 1.4 times the theory, and the frequency within 0.05 Hz;
  - the carrier loop at 20 dB;
  - the π/8 ambiguity, over phases a multiple of π/8 apart;
  - an echo recovered with feedback, and not with the linear equalizer alone;
  - the scaling of rate and offset by 2^-1062;
  - bad modulation names.
- 10 Python tests and 10 C# tests fail on the old code; mutants 18 of 18.
- Not covered: pilots in the link for 16-PSK beyond what the equalizers do on their own.
