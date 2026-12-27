# Status

Updated with every chunk of work. Dates are absolute.

## Next

1. **Next slice to choose.** Grep `dsp.py`, `spectral.py`, `channel.py`, `measure.py` and
   `docs/adr/` before picking.
   - The STFT and its inverse are built (ADR 0684). A zoom FFT or chirp-z transform is not a
     candidate: `goertzel` already gives the unscaled DTFT at any frequencies, so it would add
     only speed.
   - Cell-averaging, ordered-statistic, greatest-of and smallest-of CFAR are built (ADRs 0697,
     0699, 0700), and 2-D cell-averaging and ordered-statistic CFAR (ADRs 0704, 0705). 2-D
     greatest-of and smallest-of are not: their halves have no single natural split in 2-D.
   - Notch and peak (band-pass) biquads are built (ADR 0698).
   - The discrete wavelet transform is built for Haar and Daubechies 2 to 10 (ADR 0756),
     periodic, one level (ADR 0736), multilevel (ADR 0741), stationary (ADR 0757), packet
     (ADR 0759) and in two dimensions, one level, multilevel and stationary (ADRs 0760 to 0762), and
     wavelet denoising decimated or stationary (ADR 0758), in two dimensions too (ADR 0763). A
     best-basis search is not: it needs a cost function, a choice with no single answer.
     Symlets and Coiflets are not.
     Symlets pick other zeros of the same factorization, but the published tables follow no
     stated rule: sym4 is one of two time-reversed choices that tie in phase nonlinearity, and
     sym8 is not the choice with the least nonlinearity (0.76 rad against 0.56), so a rule
     implemented from the description would not give the taps users expect. Coiflets need
     another polynomial.
   - The Hodrick–Prescott trend is built (ADR 0710), Prony's method (ADR 0711) and the ESPRIT
     model of damped exponentials (ADR 0712), its noise-robust form.
   - The Whittaker–Eilers smoother is built (ADR 0715), orders 1 to 10 (ADR 0739), uniform
     samples, with weights and gaps (ADR 0720), solved by least-squares QR (ADRs 0721, 0723,
     0724), and its leave-one-out cross-validation score (ADR 0726), with weights (ADR 0746),
     orders 1 to 10 (ADR 0755).
   - LOWESS and LOESS are built (ADRs 0713, 0727, 0728), local degree 0 to 2, with an integer
     span, on uniform samples or at positions (ADR 0733), and the span of a fraction (ADR 0748).
   - Step-response metrics are built (ADR 0714), with given or end-sample reference levels, and
     metrics of one pulse (ADR 0716): rise, fall, width and the mid-level edges. State levels
     by the histogram mode and mean are built (ADR 0717, ADR 0719). Pulse train metrics
     (edges with hysteresis, period, width, duty cycle) are built (ADR 0718), with each edge's
     rise and fall times (ADR 0722).

## Built

- 2026-11-12: repo, license (MIT), README, this brain (`CLAUDE.md`, `docs/status.md`), CI.
- 2026-11-12: research and architecture docs: conventions, architecture, testing, dependencies with
  license verification, ADRs 0001–0005 (0006 below).
- 2026-11-12: Python package `signalforge` and C# library `SignalForge` (then 0.1.0), each with:
  `Signal` with metadata; units (dB, dBm, Vrms at an impedance); complex and real tones; PRBS
  (O.150 polynomials, orders 7–31); power stats (mean, RMS, peak, PAPR, DC); QPSK Gray map and hard
  demap; bit error count.
- 2026-11-12: NumPy approved as the Python runtime dependency; its bundled GCC Fortran runtime
  (GCC runtime exception) puts no obligation on our code. ADR 0004.
- 2026-11-12: PSF-2.0 approved, MPL-2.0 allowed for dev-only tools (ADR 0005); mypy strict added to
  the Python checks and CI, tests annotated.
- 2026-11-12: shared vectors, 46 cases across units, waveforms, PRBS, measurements and modulation.
  Python 79 passed, 2 skipped (PRBS 23 and 31 full-period checks, too slow); .NET 77 passed.
- 2026-11-13: spectral module in both languages (ADR 0006): FFT (Python `numpy.fft`; C# its own
  radix-2 plus Bluestein, no dependency), frequency axes, seven windows with coherent gain and ENBW,
  Welch PSD (one- and two-sided), occupied bandwidth (β/2), channel power. 59 new vectors (105 in
  all). Python 153 passed, 2 skipped (CI: Python 3.10 and 3.13); .NET 148 passed.
- 2026-11-13: date-based versioning (`YYYY.M.D.N`, docs/versioning.md): `VERSION` at the root is the
  one source; .NET reads it at build time, `build.ps1` bumps it and stamps Python's `__version__`;
  tests in both languages check they agree. Was 0.1.0; first build 2026.11.13.0. Python 155 passed,
  2 skipped; .NET 149 passed.
- 2026-11-13: review and fixes across both languages:
  - **Bugs fixed:** occupied bandwidth could return `inf` at fraction 1 when trailing bins were zero
    (the total and the running sum differed in the last bit); a one-sided PSD undercounted DC and
    Nyquist power. New `span` argument for OBW and channel power, and `SpectralDensity.span`
    `(0, fs/2)` for one-sided PSDs (conventions: Bins as rectangles).
  - **Stricter arguments:** Kaiser β limited to 0…700 (I₀ overflows above 713); Welch takes `beta`;
    sample rates and impedances must be finite; `power_stats` and PSD frequencies reject NaN and
    infinity; QPSK bits must be exactly 0 or 1; Python counts must be integers (`3.0` is
    rejected). New conventions section: Arguments.
  - **Conformance runners:** the C# runner passed some broken cases (an argument it didn't read,
    a decoding error counted as the expected `invalid_argument`, truncated `re`/`im` pairs,
    approximate window names). Both runners now reject unknown arguments and compare types
    strictly. `vectors/selftest/must_fail.json` holds 11 wrong cases both runners must fail; it
    found one more crash in the C# runner.
  - 26 new vectors (131 in all): span cases, the fraction-1 regression, Kaiser and Welch β,
    non-finite inputs, PRBS 11/15/20/23/31 prefixes and a PRBS7 run past its period.
  - Docs and tooling: build.ps1 refuses a missing or malformed `VERSION`; CI actions updated to the
    current node24 majors; NumPy floor raised to 2.2 (the oldest version CI tests); README in the
    REPO-SETUP form; NuGet metadata. Two license questions are open for the user (dependencies.md):
    libquadmath (LGPL) in NumPy's Linux wheels, and NumPy's vendored permissive parts.
  - Python 207 passed, 2 skipped; .NET 189 passed.
- 2026-11-13: QPSK link building blocks in both languages (ADR 0007): modules `dsp` (convolution,
  upsampling, unit-energy RRC taps, pulse shaping) and `channel` (seeded AWGN at Es/N0, frequency
  offset); in `metrics`, EVM (RMS, %, dB, peak) and QPSK BER theory, with C#'s own erfc. 49 new
  vectors (180 in all); RRC expected values come from the inverse Fourier transform of the
  root-raised-cosine spectrum (Gauss–Legendre), not the closed form. Unit tests check AWGN
  statistics, the matched filter's Nyquist property, and a shaped QPSK link's BER against theory
  at 4 dB Eb/N0 in both languages. Python 278 passed, 2 skipped; .NET 259 passed.
- 2026-11-13: review of the link blocks. Python raised `OverflowError` (not `ValueError`) for an
  extreme Es/N0 or Eb/N0, where C# quietly returned infinity: AWGN now rejects an Es/N0 so low the
  noise variance overflows (both languages), and BER theory returns 0 above about 3080 dB. CI's
  Python 3.10 mypy (NumPy 2.2 stubs) failed on two annotations; fixed and checked locally on 3.10.
  2 new vectors (182). Python 283 passed, 2 skipped (also on 3.10); .NET 261 passed.
- 2026-11-13: block synchronization ([ADR 0008](adr/0008-block-synchronization.md)), new module
  `sync` in both languages: Oerder–Meyr symbol timing (`timing_offset`), fourth-power QPSK carrier
  frequency (`qpsk_frequency_offset`) and phase (`qpsk_phase_offset`), each a feed-forward block
  estimate; correction reuses `frequency_offset`. 24 new vectors (206), built from clean signals
  where each estimator is exact. Unit tests run a shaped QPSK link with delay, carrier offset, phase
  and noise, recover it, and check BER against theory at 6 dB. Python 312 passed, 2 skipped; .NET
  290 passed.
- 2026-11-13: review of `sync`. The estimators are scale-invariant, but `z⁴` underflowed to 0 for
  symbols near 1e-90 (estimate 0) and overflowed near 1e80 (NaN). Both languages now scale each block
  by a power of two first, which is exact, so earlier results are bit-identical. 6 new vectors
  (212); five of them fail on the old code. Python 318 passed, 2 skipped; .NET 296 passed.
- 2026-11-13: end-to-end QPSK link ([ADR 0009](adr/0009-qpsk-link-report.md)), new module `link`
  in both languages: `qpsk_link(QpskLinkConfig)` runs PRBS bits through RRC shaping, delay, carrier
  offset and AWGN, recovers timing, frame start (preamble search), frequency and phase, and returns
  `QpskLinkReport` with EVM, bit errors and theory BER, writing the same JSON in both languages.
  The coarse fourth-power frequency estimate alone left BER 200 times theory at 6 dB, so the
  receiver adds `sync.qpsk_block_phases` (new) and a line fit through the block phases for fine
  frequency and phase. 24 new vectors (236): exact block phases, and noiseless links checked against
  the channel's own delay, offset and phase. Unit tests check BER against theory at 6 dB with three
  offsets, and the JSON field names (the same list in both languages). Python 354 passed, 2
  skipped; .NET 327 passed.
- 2026-11-13: review of `link`. In Python a NumPy integer in the config made `to_json` raise
  (`dataclasses.asdict` keeps `np.int64`), and NumPy floats or an integer Eb/N0 were rejected. The
  link now accepts any real number (not bool) and stores the config in the report as plain `int`
  and `float`. Python 355 passed, 2 skipped; .NET 327 passed.
- 2026-11-13: cross-language checks. A C# console tool (`dotnet/tools/SignalForge.Conformance`,
  built from the tests' own runner) writes the same conformance report as Python, and runs a
  `qpsk_link` config. `python -m signalforge.compare` diffs the two reports (every field of every
  result, at the case's tolerance) and compares two link reports (noiseless: every field; noisy:
  bit errors and mean squared EVM by two-sample tests). `vectors/links/` holds one noisy and one
  noiseless config; `build.ps1` and a new CI job run all of it. Vectors may now give `null`. The
  first diff found a real gap: Python's runner ignored properties, so `SpectralDensity.span` was
  never compared. Python 367 passed, 2 skipped; .NET 330 passed; vectors 237/237; reports agree.
- 2026-11-13: review of the compare tool. Both diffs compared only the fields on one side, so a
  field the other side alone had went unseen; they now check both sides' field names first. A
  noisy link compare also checks the theoretical BER (it depends only on the config). The C# tool
  printed a stack trace on a bad config or argument and now exits 2 with a message, as the Python
  one does. Python 369 passed, 2 skipped; .NET 330 passed.
- 2026-11-13: FIR filters in both languages (ADR 0010): windowed-sinc low-pass, high-pass (odd
  length) and band-pass design scaled to unit gain at DC, fs/2 or the band center; Kaiser's
  length and beta formulas; the complex frequency response; and `FirFilter`, the first operation
  with state across chunks (any split of a signal gives the same output as one call). The 38
  vectors come from `vectors/generators/fir.py`, standard library only, which integrates the
  ideal spectrum numerically rather than using the sinc formula; CI checks the file still
  matches it. The Python runner now treats a tuple result as a real array, as C# already did.
  A design whose taps have no gain to scale (a length-2 Hann window) raises instead of returning
  NaN. `link._finite` moved to `_checks.real` for reuse. A unit test caught Python's `FirFilter`
  keeping the caller's array instead of a copy. Python 422 passed, 2 skipped; .NET 376 passed;
  vectors 275/275; reports and links agree.
- 2026-11-13: Resampling in both languages (ADR 0011): `resample(x, up, down, taps)` by a
  rational factor reduced by its gcd, with the filter delay removed so output `m` sits at input
  time `m·down/up`; `interpolate` and `decimate` are its two special cases; default taps
  `resample_taps` are a Hamming low-pass of 20·R + 1 taps. C# runs a polyphase loop that skips the
  zero products; Python convolves the zero-stuffed signal. The 20 vectors come from
  `vectors/generators/resample.py` (standard library, brute-force sum) and hand derivations.
  Review fix: integer arguments now reject bools in Python (`True` used to pass as 1), as reals
  already did.
- 2026-11-13: signal files in both languages (ADR 0012): `encode_samples` / `decode_samples` for
  the 18 SigMF datatypes (real and complex; f64, f32, i32, i16, i8; little and big endian), with
  integers scaled to full scale 1.0, rounded half to even, and out-of-range values rejected; and
  `write_sigmf` / `read_sigmf` for a `.sigmf-meta` + `.sigmf-data` pair carrying every `Signal`
  field (the extras in a `signalforge` extension namespace). Written from the format description;
  nothing copied from the spec or sigmf-python. 81 vectors from `vectors/generators/files.py`
  (standard library `struct`), with 16 recordings in `vectors/files/`, including foreign-written and
  malformed ones. New cross-language check: each language writes a recording per datatype, both
  read all of them, and `compare files` checks the reads match exactly and the two writers agree
  within one quantization step (`build.ps1`, CI). Review fixes found on the way: the runners turned
  a complex value with an infinite part into NaN (Python) or failed to match it (C#); C# read JSON
  integers as doubles (a ternary promoted `long` to `double`).
  Python 585 passed, 2 skipped (3.10 too); .NET 515 passed; conformance 376/376 in both.
- 2026-11-13: spectrogram in both languages (ADR 0013): Welch's segments kept one per row, same
  windowing, scaling and sidedness, rows timed at segment centers; Welch now shares the segment
  code. 13 vectors from `vectors/generators/spectrogram.py` (standard library, DFT summed term by
  term) and a hand-derived tone; both runners now read and compare 2-D results.
  Python 604 passed, 2 skipped (3.10 too); .NET 533 passed; conformance 389/389 in both.
- 2026-11-13: IIR filters in both languages (ADR 0014): second-order sections, Butterworth
  low-pass and high-pass by the prewarped bilinear transform with a fixed section order and unit
  gain per section, `sos_response`, and a streaming `IirFilter` shaped like `FirFilter`. 26 vectors
  from `vectors/generators/iir.py` (real biquad formulas, a different route from the library's
  pole mapping) plus hand cases; unit tests check every design against the closed-form magnitude.
  The runners share one chunked-filter op. Python 713 passed, 2 skipped (3.10 too); .NET 589
  passed; conformance 415/415 in both.
- 2026-11-13: `build.ps1` runs every vector generator's `--check`, as CI already did, so a stale
  vector file fails locally before a push.
- 2026-11-13: more waveforms in both languages: `multitone` (chosen phases, or `newman_phases`),
  linear `chirp` (reaches `stop` at N/fs) and `pulse_train` (whole samples, floored modulo, any
  delay). `tone` now rejects non-finite frequency, amplitude and phase in both. 29 vectors from
  `vectors/generators/stimuli.py` (standard library, formulas sample by sample) plus hand cases.
  Unit tests: Newman phases cut a 32-tone crest factor below 0.4 of √32, chirp instantaneous
  frequency is linear and two chirps join without a jump. Python 779 passed, 2 skipped (3.10
  too); .NET 627 passed; conformance 444/444 in both.
- 2026-11-13: review of the signal files, spectrogram and IIR slices (no wrong numbers found):
  the two languages now apply one set of JSON limits to SigMF meta (int64 integers, finite floats,
  valid Unicode, 64 levels, `null` captures or metadata rejected), and Python checks everything
  before writing either file, as C# did. Python `write_sigmf` accepts NumPy scalars in the signal,
  `decode_samples` counts a memoryview's bytes, and a huge JSON integer or a bool sample rate is a
  `ValueError`. 24 new vectors, 23 of them errors (files, IIR, spectrogram); the C# runner reads an empty `sos`.
  Python 809 passed, 2 skipped (3.10 too); .NET 655 passed; conformance 468/468 in both.
- 2026-11-13: tone metrics in both languages (ADR 0015): `tone_metrics` / `Measurements.ToneMetrics`
  gives SNR, SINAD, THD and ENOB of the strongest (or a named) tone from one windowed spectrum of
  the whole input. Bins are grouped DC, fundamental, aliased harmonics, noise, each bin once, with
  a half-width set by the window; the fundamental's frequency is its group's power centroid.
  18 vectors (`generators/tone_metrics.py`) built from on-bin tones whose group powers are known
  in closed form, including aliased harmonics of a complex tone and the Hann 1/6 : 2/3 : 1/6 split.
  Python 839 passed, 2 skipped (3.10 too); .NET 681 passed; conformance 486/486 in both.
- 2026-11-13: SFDR in both languages: `sfdr` / `Measurements.Sfdr` gives the carrier and up to
  `num_spurs` spurs (group power, power centroid, dBc), strongest peak bin first, DC never a spur,
  from the same groups as the tone metrics; both languages now share one grouping helper. 7 more
  closed-form vectors in `tone_metrics.json`, among them a named carrier below its spur (negative
  SFDR) and a spectrum with no bin left for a spur.
  Python 851 passed, 2 skipped (3.10 too); .NET 689 passed; conformance 493/493 in both.
- 2026-11-13: band-pass and band-stop Butterworth in both languages (`butterworth_bandpass`,
  `butterworth_bandstop`; ADR 0016): the low-pass prototype transformed to the band, one section
  per band pole pair, scaled by the analog factors so the cascade's gain is exactly the closed form.
  16 more `iir.json` cases (two by hand, seven designs the generator checks against the closed-form
  magnitude before writing, responses, a filter run, six errors).
  Python 926 passed, 2 skipped (3.10 too); .NET 716 passed; conformance 511/511 in both.
- 2026-11-13: zero-phase filtering in both languages (`zero_phase_filter` /
  `Dsp.ZeroPhaseFilter`, ADR 0017): forward then backward over an odd extension, each pass from
  the sections' steady state. 12 more `iir.json` cases (two by hand, a constant that must come back
  exactly, five from a direct form I implementation, five errors).
  Python 949 passed, 2 skipped (3.10 too); .NET 732 passed; conformance 523/523 in both.
- 2026-11-13: review fixes for tone metrics, SFDR, band Butterworth and zero-phase filtering.
  Tone metrics: bins at or below 1e-20 of the total power are zeroed (rounding error had picked
  fundamentals and spurs that differed between languages); a non-finite spectrum is an error; the
  C# half-width is clamped (it overflowed near `int.MaxValue`); a complex fundamental of +fs/2
  means the -fs/2 bin. Zero-phase filtering rejects non-finite samples. The band generator now
  checks stability and the denominator product against a polynomial expansion of the analog
  prototype, independent of the pole algorithm. The C# runner rejects `2.0` for an integer
  argument. 26 more vectors (tone 9, iir 17); C# band tests match Python's 40 cases.
  Python 981 passed, 2 skipped (3.10 too); .NET 793 passed; conformance 549/549 in both.
- 2026-11-13: Chebyshev type I low-pass and high-pass in both languages (`chebyshev1_lowpass`,
  `chebyshev1_highpass` / `Dsp.Chebyshev1Lowpass`, `Chebyshev1Highpass`, ADR 0018): pass-band
  ripple in dB, the cutoff the pass-band edge, sections shared with Butterworth's builder (a test
  annotation fixed for NumPy on Python 3.10 in the next build). 20 more
  `iir.json` cases (two designs by hand, eight checked against the closed form, a response, a
  filter run, eight errors).
  Python 1061 passed, 2 skipped (3.10 too); .NET 854 passed; conformance 569/569 in both.
- 2026-11-13: ACPR in both languages (`acpr` / `Spectral.Acpr`, ADR 0019): main channel and lower
  and upper channels at each center-to-center offset, by the channel power rule, in dBc; a channel
  that leaves the spectrum is an error. New `vectors/generators/acpr.py` writes `acpr.json`
  (15 cases, the powers summed from piecewise-constant bins by hand). Tests: on-bin tones through
  Welch (-20 and -40 dBc), flat noise (the bandwidth ratio), bad arguments.
  Python 1086 passed, 2 skipped (3.10 too); .NET 877 passed; conformance 584/584 in both.
- 2026-11-13: Chebyshev type II low-pass and high-pass in both languages (`chebyshev2_lowpass`,
  `chebyshev2_highpass` / `Dsp.Chebyshev2Lowpass`, `Chebyshev2Highpass`, ADR 0020): flat pass
  band, stop-band peaks at `-attenuation_db`, the cutoff the stop-band edge; the shared cascade
  builder now takes zeros on the unit circle. Fix found while designing it: a type I ripple above
  about 3080 dB raised OverflowError in Python, not ValueError, and past ~200 dB the poles sit on
  the unit circle to rounding, so ripple and attenuation are now limited to (0, 200] dB. 20 more
  `iir.json` cases (two designs by hand, eight computed from the analog quadratics and checked
  against the closed form, a response, nine errors incl. two type I ones).
  Python 1176 passed, 2 skipped (3.10 too); .NET 940 passed; conformance 604/604 in both.
- 2026-11-13: review pass over the spectral measurements and the IIR designs, fixes in both
  languages. IIR: a cutoff or band edge within ~1e-8·fs of 0 or fs/2 rounded a pole onto the unit
  circle (Butterworth gain 0, a pole at z = 1; Chebyshev II raised ZeroDivisionError in Python and
  gave NaN in C#); every design now checks its sections are finite and strictly stable and
  rejects the rest. The Chebyshev II reference gain uses the exact denominators. dB values enter
  as `expm1` (C#: a series below 1e-5), so a 1e-17 dB ripple no longer divides by zero. Order is
  capped at 1000. Python `sos_response` rejects complex and bool frequencies. Spectral: an
  overflowing bin power or total gave NaN (Python) or IndexOutOfRangeException (C#); an infinite
  bin spacing passed in Python; bins whose half-width rounds away are rejected; a channel past the
  spectrum by rounding (`0.3 − 0.1 − 0.2`) is accepted within 1e-9 of a bin; dBc is a difference
  of logs, so a 1e-400 ratio is −4000 dBc, not −∞; Python `channel_power` validates its edges
  (no TypeError/OverflowError); C# names `center` when the main channel leaves the spectrum.
  Conventions updated; 8 more `iir.json` and 5 more spectral/ACPR cases.
  Known weakness, not fixed: the band-form vectors come from a generator that follows the same
  pole-pair construction as the code; an independent root-finding check would be stronger.
  Python 1208 passed, 2 skipped (3.10 too); .NET 959 passed; conformance 617/617 in both.
- 2026-11-13: band-pass and band-stop Chebyshev types I and II ([ADR 0021](adr/0021-band-chebyshev.md)):
  `chebyshev1_bandpass`, `chebyshev1_bandstop`, `chebyshev2_bandpass`, `chebyshev2_bandstop`
  (`Chebyshev1Bandpass` ... in C#), on the shared band transform that Butterworth band designs now
  also use. Conventions give the prototype frequency maps, the closed-form |H|², the type II
  zero images and the section gains. 21 new `iir.json` cases: four by-hand order-1 designs, ten
  computed designs (orders 2-5), seven rejections. The generator builds the sections from their
  own analog quadratics and checks them against the closed-form |H|² and edge values, section
  stability, and the product of the denominators against the prototype expanded by polynomial
  substitution (independent of the pole-pair split). Python 1334 passed, 2 skipped; .NET 1046
  passed; conformance 638/638 in both.
- 2026-11-13: review of the band Chebyshevs. A sweep of 1568 designs (orders 1-1000, dB 1e-9 to
  200, bands from 1e-12·fs wide to near Nyquist): each design either raises `ValueError` or
  matches the closed-form |H|² to 1e-6, except where second-order-section coefficients can't hold
  the poles (a 1e-12·fs band; 200 dB ripple). Both languages were run on the same grid and on
  800 random designs (a temporary check, not vectors). They accept and reject the same designs
  and agree to 1e-12 on random designs, 1e-6 at the extremes. No code defects found; the
  conventions now state the bandwidth and dB conditioning limits.
- 2026-11-13: elliptic (Cauer) low-pass and high-pass ([ADR 0022](adr/0022-elliptic.md)):
  `elliptic_lowpass`, `elliptic_highpass` (`EllipticLowpass`, `EllipticHighpass`), with ripple and
  attenuation in dB. Elliptic functions by the descending Landen ladder, the degree equation by
  the nome q-product, `v0` by the ladder; conventions give every step. Designs with `k' < 1e-6`
  are rejected. 17 new `iir.json` cases: three by hand (order 1 and the order-2 design with
  ε = 1 in closed form, low-pass and high-pass), eight computed (orders 3-8), six rejections
  (including the transition limit). The generator is independent of the library: it builds the rational
  function R_N from theta functions and the AGM, finds the poles as roots of D² + ε²N² (polished
  by Newton on the product form), and checks the equiripple bounds, |H|² against the closed form
  to 1e-12, and stability. A temporary sweep of 600 random designs (orders 1-1000) agreed in both
  languages to 1e-10, accepting and rejecting the same ones. Python 1388 passed, 2 skipped; .NET
  1086 passed; conformance 655/655 in both.
- 2026-11-13: review of the elliptic low/high-pass. Against the generator's independent R_N
  (theta series), 2310 designs (orders 1-30, ripple 1e-6 to 199 dB, A − R 1e-3 to 200 dB,
  cutoffs 1e-4 to 0.4999·fs) match the closed-form |H|² to 4e-9 at mid-band cutoffs and 7e-7 at
  the extreme ones. Orders 1 and 2 are never rejected; rejections are the `k' ≥ 1e-6` limit and
  the pole check. Both languages ran a 9204-design grid (orders to 1000, cutoffs to 1e-6·fs):
  they agree to 1e-7 except at cutoffs 1e-6·fs and 0.4999·fs (ill-conditioned rows, agreeing
  to about 1e-5), and accept/reject the same designs except three with 150-200 dB ripple whose
  poles sit one rounding step (2e-16) from the unit circle. No code defects; the conventions'
  conditioning note now names the elliptic ripple limit.
- 2026-11-13: band-pass and band-stop elliptic ([ADR 0023](adr/0023-band-elliptic.md)):
  `elliptic_bandpass`, `elliptic_bandstop` (`EllipticBandpass`, `EllipticBandstop`): the elliptic
  prototype (now a shared helper) through the ADR 0021 band builder unchanged, with the type I
  even-order gain. 14 new `iir.json` cases: two by hand (order 1, ε = 1, W = 1, B = 2), seven
  computed (orders 2-6, narrow and wide bands), five rejections. The generator puts its own
  theta-series prototype through the band transform and checks the closed-form |H|², the edges,
  the band-stop center, stability and the denominator product by polynomial substitution; the
  library matches it to 2e-15. A temporary sweep of 800 random band designs agreed in both
  languages to 1e-10. Python 1437 passed, 2 skipped; .NET 1123 passed; conformance 669/669 in
  both.
- 2026-11-13: review of the band elliptics. Against the generator's theta-series R_N, 1005
  designs (orders 1-30, ripple 1e-6 to 199 dB, bands from 1e-9·fs wide and edges from 1e-6·fs
  to 0.4999·fs) match the closed-form |H|² to 3e-9 for ordinary bands; the worst errors (2e-2,
  3e-2) need two limits at once (100 dB ripple in a 1e-9·fs band, order 30 with edges at
  1e-6·fs), and order 1, which is Chebyshev I, shows the same loss, so it is the band transform's
  conditioning already in the conventions. Both languages ran a 4032-design grid (orders to
  1000, the same bands, ripple from 1e-9 dB): all agree to 1e-7 and accept and reject the same
  designs. No defects found.

- 2026-11-13: equiripple FIR design ([ADR 0024](adr/0024-equiripple-fir.md)):
  `fir_equiripple(num_taps, bands, desired, sample_rate, weights=None, grid_density=16)`
  (`FirEquiripple`), symmetric type I and II, piecewise-constant bands with weights. The grid,
  the Remez exchange's tie rules and the stop rule are in the conventions, so the result is the
  unique discrete optimum on a defined grid. Two numerical traps found and fixed on the way: an
  optimum with an extra ripple makes the exchange swap between two equally good sets forever
  (now also stopped by the gap between the largest error and δ), and rebuilding the taps by
  sampling the interpolant on a uniform grid magnifies rounding in the transition gaps (a 41-tap
  design measured 2e-8 instead of 3e-11; now a direct solve at the final set). The returned taps
  are verified on the grid. Near the precision limit (ripple about 1e-13) the languages may
  differ in whether a design raises, so that is a unit-test property, not a vector. New
  generator `vectors/generators/equiripple.py`: 50-digit Remez by cosine-basis solves and
  Clenshaw evaluation, each result certified by alternation; 33 cases (seven by hand, nine
  certified, 17 rejections). The library matches to 1e-14, except 2e-11 on a design with
  δ = 3e-9 whose taps are ill-determined in double. Python 1480 passed, 2 skipped; .NET 1166
  passed; conformance 702/702 in both.

- 2026-11-13: equiripple review. A random sweep against the generator's 50-digit solver (300
  designs to 70 taps) and Python against C# (481 designs to 400 taps) found two defects, both
  fixed in both languages and the conventions: (1) a first extremal set lying only in bands whose
  desired value is 0 gives `δ = 0` and too few extrema, and rounding at the set's last point
  could flip a sign, which raised on ordinary designs: the old set's points now always count in
  the exchange, with their exact error `±δ`; (2) the final tap check's 1e-6 margin rejected usable
  designs whose coefficients are large (wide gaps between bands), where rounding alone exceeds
  it: now 0.1%, which still catches the failures it is for. False rejections in the sweep fell
  from 205 to 158 of 481 (most of the rest are beyond double precision). Python no longer warns
  on an IEEE division by zero at the precision limit. New vector `zero_delta_start` (34 cases),
  a regression test per language. Python 1482 passed, 2 skipped; .NET 1168 passed; conformance 703/703 in both.
- 2026-11-13: Bessel IIR design, `bessel_lowpass` and `bessel_highpass` (`BesselLowpass`,
  `BesselHighpass`), ADR 0025: maximally flat delay, normalized to −3 dB at the cutoff, order 1 to
  10 (the reverse Bessel polynomial's roots lose digits fast beyond), poles by Aberth's iteration
  on the recurrence, through the existing cascade. Vectors: order 1 and 2 by hand, the rest from
  50-digit roots of the exact integer coefficients and a 50-digit `ω₀`, each checked against the
  closed-form `|H|²`; tests check −3 dB, monotonic magnitude, the flat delay against
  Butterworth's and the order-2 delay at DC (`ω₀/(2K)`).
- 2026-11-13: equiripple start by reference scaling (conventions, ADR 0024): above 16 cosine
  terms the design with half as many is solved first and its final set stretched along the bands
  to start the exchange. On the 481-design random sweep Python's raises fell from 158 to 136
  (C# 147); the rest are at the precision limit (relative ripple near 1e-13 or below, or taps so
  large that their cancellation leaves no digits). Where both languages design, ordinary ripples
  agree to 4 digits or better; taps differ only in designs whose taps reach 1e3 to 1e10, where
  they are determined only to rounding times their size.
- 2026-11-13: Hilbert transformers and differentiators (conventions: Equiripple design,
  ADR 0026): `fir_equiripple(..., kind="hilbert" | "differentiator")`, C# `EquirippleKind`.
  Antisymmetric taps (types III and IV) through the same exchange with `Q = sin(2πν)` or
  `sin(πν)`; `desired` 1 is the ideal (Hilbert `H = −j`, differentiator the derivative per
  sample), a differentiator's error relative to the slope where `desired ≠ 0`; a target that
  cannot be met where `Q = 0` raises. Vectors: three hand designs with `L = 1`, nine certified by
  the 50-digit generator (extended to types III and IV), five errors. Tests: a Hilbert
  transformer turns cos into sin, a differentiator gives the derivative, taps exactly
  antisymmetric.
- 2026-11-13: streaming resampling (conventions: Resampling, ADR 0027): `Resampler(up, down,
  taps=None)` with `process`, `reset` and `taps`, like `FirFilter`. Its causal stream
  `z[m] = L·Σ h[k]·u[mM − k]` is `resample` with the taps delayed by `N − 1`; after `n` inputs
  exactly `⌈nL/M⌉` outputs have come out, however the input was split. Taps of any length (even
  too); the default is `resample_taps`, or `[1]` at 1/1. Polyphase, `⌈N/L⌉` taps per phase.
  Vectors: one by hand, seven from the generator's term-by-term causal sum (cross-checked there
  against its delayed-taps `resample`), three errors. Tests: the identity with `resample` over
  random splits, complex input with even taps, reset, the real/complex kind fixed until reset.
- 2026-11-13: group delay (conventions: FIR filters and IIR filters, Group delay; ADR 0028):
  `fir_group_delay(taps, frequencies, sample_rate)` and `sos_group_delay(sos, ...)`, in samples,
  closed form per polynomial (`Re(R/P)`, sections add as numerator minus denominator), NaN where a
  polynomial is within rounding of 0 (a zero on the unit circle). Vectors: nine by hand (pure
  delay, linear phase, the NaN points, first-order and all-pass sections, `a0` scaling), four from
  a stdlib generator that expands chosen roots into taps and sums each root's own closed-form
  delay, six errors. Tests: both agree with a numerical phase derivative, sections add, linear
  phase taps give `(N − 1)/2`, and the Bessel low-pass delay is flat to 1% up to half the cutoff
  where the Butterworth's varies by 30% and more.
- 2026-11-13: least-squares FIR design (conventions: FIR filters, Least-squares design; ADR 0029):
  `fir_least_squares(num_taps, bands, desired, sample_rate, weights=None)`, symmetric taps (odd
  or even) minimizing the exact weighted integral squared error, `desired` given at both edges of
  each band and linear between. The normal equations are built from closed-form integrals and
  solved directly. Vectors: five by hand (orthogonal cosines over `[0, fs/2]`), seven from a
  stdlib generator that checks the integrals by Simpson quadrature and solves exactly in
  rational arithmetic (up to 101 taps), nine errors. Tests: symmetric perturbations only raise the
  error, lower error energy than the equiripple design, type II zero at `fs/2`, a sloped band
  followed.
- 2026-11-13: Welch options (conventions: Spectra, PSD; ADR 0030): `detrend` ("none",
  "constant", "linear") per segment before the window, in `welch_psd` and `spectrogram`, and
  `average="median"` in `welch_psd`, the per-bin median divided by `b(K)`, the exact expected
  median of `K` unit-mean exponentials (odd and even `K`). C#: `Detrend`, `WelchAverage`. Vectors
  (`welch.json`): five by hand, twelve from a stdlib generator that detrends by the uncentred
  normal equations and checks `b(K)` by integrating the order-statistic densities, three errors.
  Tests: detrending ignores an added constant or line (real and complex), the median is unbiased
  for white noise (odd and even `K`), resists a burst, and reads a steady tone `1/b(K)` high.
- 2026-11-13: zero padding (conventions: Spectra, PSD; ADR 0031): `nfft >= nperseg` on
  `welch_psd` and `spectrogram`, zeros after the windowed segment, the scale `1/(fs·Σw²)`
  unchanged so power sums keep their meaning; `bin_width = fs/nfft`, `enbw_hz` still
  `ENBW·fs/nperseg`; both results gain `nfft` (C#: `Nfft`, the last record member). Vectors in
  `welch.json`: one by hand, six generated, two errors. Tests: every `nfft/nperseg`-th padded bin
  is the unpadded bin (one- and two-sided), total power kept for odd and even `nfft`.
- 2026-11-13: Bessel band-pass and band-stop (conventions: IIR filters; ADR 0032): the Bessel
  prototype's poles through the shared band transform with the type I Chebyshev gains, −3 dB at
  `low` and `high`, `1 ≤ order ≤ 10`. Vectors in `iir.json`: two order-1 cases by hand, eight from
  the 50-digit roots (checked against the closed-form `|H|²` and the substituted denominator),
  four errors; orders 9 and 10 at 1e-11, the roots' double-precision accuracy. Tests: every order
  equals the low-pass at `fs/4` read at `atan(|x|)`, order 1 is the band Butterworth.
- 2026-11-13: all-pass sections (conventions: IIR filters, All-pass sections; ADR 0033):
  `allpass_first_order(cutoff, sample_rate)` (phase `−π/2` at the cutoff) and
  `allpass_second_order(center, bandwidth, sample_rate)` (`−π` at the center, the `−π/2` and
  `−3π/2` points exactly `bandwidth` apart), one section each. Vectors in `iir.json`: four by
  hand, five checked at `H = −j, −1, j` with the edges from their closed form, five errors.
  Tests: unit magnitude, monotone phase, the group delay integrating to the total phase, power
  kept through `IirFilter`. The planned "mixing" slice was dropped: `frequency_offset` already
  is it.
- 2026-11-13: IQ imbalance and DC offset (conventions: Channel; ADR 0034):
  `iq_imbalance(samples, gain_db, phase)` with the error on the Q branch
  (`y = I + j·g·(Q·cos φ + I·sin φ)`), `iq_image_rejection_db(gain_db, phase)` and
  `dc_offset(samples, offset)`. 17 vectors in `channel.json`: by hand, and from the widely
  linear form `μx + νx̄` (independent of the branch form). Tests: a tone's DFT image matches the
  image rejection, the Q branch is `g·sin(θ + φ)`, no other bin is touched.
- 2026-11-13: 8-PSK and 16-QAM (conventions: Bits and symbols; ADR 0035): `psk8_map`,
  `psk8_demap_hard` (point `p` at `e^{jπp/4}`, label `p ⊕ (p >> 1)`), `qam16_map`,
  `qam16_demap_hard` (two Gray 4-PAM axes, first bit 0 positive, over `√10`, thresholds 0 and
  `2/√10`). 12 vectors by hand in `modulation.json`. Tests: round trips, unit energy, every
  nearest-neighbor pair differs in one bit, noise under the decision margin changes nothing. Review: a NaN symbol
  is `invalid_argument` in both demappers (Python cast it to an arbitrary integer sector).
- 2026-11-13: phase noise (conventions: Channel; ADR 0036): `phase_noise(samples, linewidth_hz,
  sample_rate, *, seed)`, a Wiener walk from `φ[0] = 0` with Gaussian steps of variance
  `2π·linewidth/fs`. Five vectors (zero linewidth, one sample, three errors); the random part is
  checked in each language against theory: the step variance, the variance over a lag, and
  `E[e^{jφ[n]}] = e^{−nσ²/2}` over 4000 runs.
- 2026-11-13: error-rate theory (conventions: EVM and BER; ADR 0037): `qam16_ber_theory`,
  `qam16_ser_theory` (closed forms), `psk8_ser_theory` and `psk8_ber_theory` (Pawula's phase-tail
  integral by Simpson, 4096 panels), all exact for our Gray labelings; the 8-PSK BER is
  `⅔·(T(π/8) + T(3π/8))`, not the `Ps/3` approximation the plan named. 36 vectors from
  `vectors/generators/error_rates.py`, which checks the 16-QAM forms against integrating the
  Gaussian over the decision intervals and gets 8-PSK from the phase density instead. Tests:
  limits, monotone, the high-SNR approximations, and Monte-Carlo runs through map, AWGN and
  demap at 8 dB (within 6 %). Python 1895 passed, 2 skipped; .NET 1519 passed.
- 2026-11-13: static multipath (conventions: Channel; ADR 0038): `multipath(samples, delays,
  gains)`, a tapped delay line with integer delays and complex gains, output as long as the input
  (tail dropped), gains not normalized. 12 vectors by hand in `channel.json`; tests against a
  dense convolution. Python 1919 passed, 2 skipped; .NET 1533 passed.
- 2026-11-13: soft demapping (conventions: Bits and symbols; ADR 0039): `qpsk_demap_llr`,
  `psk8_demap_llr`, `qam16_demap_llr` `(symbols, noise_variance)`, max-log LLRs by a search over
  the points, positive for bit 0, `noise_variance = N0`. 22 vectors (4 by hand, the rest empty
  input and errors); tests: the sign is the hard decision, QPSK equals `2√2·Re(y)/N0` exactly,
  within `ln(M/2)` of the exact log-sum LLR, scaling with `N0`. Python 1952 passed, 2 skipped;
  .NET 1563 passed.
- 2026-11-13: fractional delay (conventions: Channel; ADR 0040): `fractional_delay(samples, delay,
  *, half_width=16)`, a Kaiser-windowed sinc (β = 8) evaluated per output sample, exact shifts for
  whole-sample delays, zero outside the input. Fractional multipath is a sum of these, so
  `multipath` keeps integer delays. 15 vectors from `vectors/generators/fractional_delay.py` (the
  sum over every input sample, its own I0 series); tests: tones up to 0.25·fs within 5e-5
  (measured floor about 2e-5), exact integer shifts. Python 1976 passed, 2 skipped; .NET 1583
  passed.
- 2026-11-13: LLR statistics through the receive chain (tests only): QPSK through RRC shaping,
  AWGN, the matched filter and sampling at Es/N0 = 7 dB gives signed LLRs with mean `2·Es/N0`
  and variance twice that, within 1.5 % and 2 % (measured within 0.3 %), in both link suites.
  Python 1977 passed, 2 skipped; .NET 1584 passed.
- 2026-11-13: block fading (conventions: Channel; ADR 0041): `rician_fading(samples, k_factor,
  block_length, *, seed)`, one gain `√(K/(K+1)) + √(1/(K+1))·CN(0, 1)` per block, Rayleigh at
  K = 0, no fading at K = ∞. 6 deterministic vectors in channel.json (K = ∞, empty, bad
  arguments); tests: mean power, mean, per-axis variance for K = 0, 1, 3, 10, the Rayleigh power
  CDF, one gain per block with a short last block, seeding. Python 1998 passed, 2 skipped;
  .NET 1598 passed.
- 2026-11-13: QPSK in Rayleigh fading (conventions: EVM and BER; ADR 0042):
  `qpsk_ber_rayleigh_theory(eb_n0_db)`, `½(1 − √(γ/(1+γ)))` in a form without cancellation. 9
  vectors added to `error_rates.py`, checked there against the AWGN curve averaged over the
  exponential |g|² density; tests: limits, `1/(4γ)` asymptote, above the AWGN curve, and
  Monte-Carlo through `rician_fading` (K = 0) with coherent detection at 0, 5 and 10 dB within
  6 % (measured within 2 %). Python 2011 passed, 2 skipped; .NET 1611 passed.
- 2026-11-13: fractional timing end to end (tests): a shaped QPSK burst delayed by 0.3 … 3.9
  samples through `fractional_delay`; `timing_offset` finds it within 0.05 samples (measured
  within 0.014), undoing the fraction gives the AWGN BER within 10 %, and sampling half a sample
  or more off is over 1.3 times worse. `fractional_delay` now evaluates its kernel once per
  distinct fraction in both languages (same arithmetic, about 9 times faster on long inputs).
  Python 2015 passed, 2 skipped; .NET 1615 passed.
- 2026-11-13: Gardner timing recovery (conventions: Synchronization, Tracking loops; ADR 0043):
  `gardner_timing(samples, samples_per_symbol, kp, ki, *, start, half_width)` returns a
  `TimingRecovery` (symbols, positions, detector output); a PI loop on the step between symbols,
  held within half a symbol of nominal, reading between samples by the `fractional_delay`
  kernel (shared code in both languages). `pi_loop_gains(loop_bandwidth, damping,
  detector_gain)` gives the gains from the standard second-order formulas. 22 vectors from
  `vectors/generators/timing_loop.py` (stdlib, its own kernel and I0). Tests: the open loop
  matches `fractional_delay`; the S-curve is odd and positive when late; locks to a 2.3-sample
  offset at Eb/N0 2 dB (mean error under 0.06 samples, rms under 0.25, BER within 20 % of
  theory); on an analytic raised-cosine burst whose clock is slow by 1e-3, the
  proportional-only lag matches `−sps·δ/(kp·Kd)` within 25 % and the PI loop removes it.
  Python 2050 passed, 2 skipped; .NET 1645 passed.
- 2026-11-13: QPSK carrier tracking (conventions: Synchronization, Tracking loops; ADR 0044):
  `qpsk_carrier_tracking(symbols, kp, ki, *, phase)` returns a `CarrierRecovery` (corrected
  symbols, unwrapped phases, detector output); decision-directed, `Im{conj(d)·r}` with signed
  decisions, PI loop from `pi_loop_gains`. 12 vectors from `vectors/generators/carrier_loop.py`
  (stdlib). Tests: the proportional loop's lag on a rotating constellation is exactly
  `asin(ω/(√2·kp))` (to 1e-9), the PI loop removes it and its phase steps by `ω`; a full link
  (2.3-sample delay, carrier offset 1e-4 cycles per sample, Eb/N0 4 dB) through
  `gardner_timing` then the carrier loop recovers the offset within 5 % and the BER within
  30 % of theory. Python 2072 passed, 2 skipped; .NET 1662 passed.
- 2026-11-13: sample clock offset (conventions: Channel, Sample clock offset; ADR 0045):
  `clock_offset(samples, ppm, *, half_width)` reads the input every `1 + ppm/1e6` samples
  through the `fractional_delay` kernel (Python shares one vectorized reader with
  `fractional_delay`). 13 vectors from `vectors/generators/clock_offset.py` (stdlib). Tests: a
  tone comes out at the new rate within 5e-5 from −1e5 to 1e5 ppm with the expected length;
  `gardner_timing` follows a 200 ppm offset (4.8 samples of drift over 6000 symbols) with no
  growing lag and no bit errors. Python 2096 passed, 2 skipped; .NET 1683 passed.
- 2026-11-13: tracking loops in the QPSK link (conventions: QPSK link; ADR 0046): config fields
  `clock_offset_ppm`, `timing_loop_gains` and `carrier_loop_gains` (pairs `[kp, ki]`, off by
  default, so existing reports are unchanged). The timing loop replaces the fixed-phase
  decimation, starting at the block estimate; the carrier loop runs after the block correction.
  Tests: at 400 ppm over 3000 symbols the fixed sampling loses lock (BER > 0.1) and the loops
  bring it back within 5 sd of theory; without an offset the loops change EVM by under 0.02.
  Link configs `qpsk_tracking` (noisy) and `qpsk_tracking_noiseless` run in both languages and
  compare. Python 2104 passed, 2 skipped; .NET 1687 passed.
- 2026-11-13: phase noise in the QPSK link (ADR 0047): `phase_noise_linewidth_hz`, applied after
  the carrier offset; one generator seeded with `seed` drives the phase noise and then the AWGN,
  so links without phase noise are unchanged. The carrier loop now starts at the preamble's
  data-aided phase (the block line's phase at the frame start can be off by more than π/4 under
  wander, which locked the loop to the wrong quadrant). Tests: at 0.15 Hz (0.03 rad per symbol),
  over 5 seeds, the block receiver makes over 300 errors and the loop under 40 (theory about 6).
  Link config `qpsk_phase_noise`. Python 2107 passed, 2 skipped; .NET 1689 passed.
- 2026-11-13: 8-PSK and 16-QAM carrier loops (conventions: Synchronization, Tracking loops;
  ADR 0048): `psk8_carrier_tracking` and `qam16_carrier_tracking`, the QPSK loop with the
  hard demapper's decision (one shared loop in each language). 13 more vectors in
  `carrier_loop.py`, including by-hand detector values. Tests: the 8-PSK proportional lag is
  exactly `asin(ω/kp)`; the PI loop removes the lag for both; both track a drifting carrier
  through noise at Es/N0 22 dB with no bit errors; 8-PSK locks to a multiple of π/4. Python 2136
  passed, 2 skipped; .NET 1710 passed.
- 2026-11-13: power-spectrum frequency offset (conventions: Synchronization; ADR 0049):
  `power_frequency_offset(symbols, symbol_rate, power)`, the periodogram peak of `zᵖ`
  (zero-padded FFT, at least 4 bins per symbol) refined by 60 bisection steps on the sign of the
  periodogram's slope. The lag-1 `qpsk_frequency_offset` is swamped by 16-QAM's self-noise (9 Hz
  rms on 400 noiseless symbols at 1000 Bd); this is under 0.1 Hz there, under 0.05 Hz on 2000
  symbols at Eb/N0 8 dB, and works on 8-PSK at power 8. 12 new vectors in `sync.json` (tones and
  PSK symbols, where `zᵖ` is one tone and the estimate is exact). Python 2161 passed, 2 skipped;
  .NET 1727 passed.
- 2026-11-13: 16-QAM in the link (conventions: QPSK link; ADR 0050): a `modulation` config field,
  `"qpsk"` (default, reports unchanged) or `"qam16"`, choosing the mapper, the coarse frequency
  estimate (`power_frequency_offset(·, Rs, 4)` for 16-QAM), the carrier loop's decision, the
  demapper and the BER theory; Es/N0 = Eb/N0 + 10·log10 k. The block phases and the preamble's
  π/2 resolution are shared. Link configs `qam16_8db` (20000 symbols: 744 bit errors in Python,
  765 in C#, theory 740) and `qam16_noiseless` (0 errors in both). Python 2169 passed, 2 skipped;
  .NET 1734 passed.
- 2026-11-13: 8-PSK in the link (conventions: Synchronization, QPSK link; ADR 0051):
  `psk8_phase_offset` and `psk8_block_phases` (eighth power, π/4 ambiguity, 10 vectors), and
  `"psk8"` as a `modulation` value: coarse frequency from `power_frequency_offset(·, Rs, 8)`, the
  preamble rounds to π/4. Link configs `psk8_10db` (20000 symbols: 56 bit errors in Python, 62 in
  C#, theory 61) and `psk8_noiseless` (0 errors in both). Python 2200 passed, 2 skipped; .NET
  1759 passed.
- 2026-11-13: 64-QAM (conventions: Bits and symbols, EVM and BER; ADR 0052): `qam64_map`,
  `qam64_demap_hard`, `qam64_demap_llr`, `qam64_ber_theory`, `qam64_ser_theory`. Gray 8-PAM axes
  (`(1 − 2a)·(4 + (1 − 2b)·(3 − 2c))/√42`), threshold ties to bit 0; the BER is Cho and Yoon's
  square-QAM sum written out for 8-PAM, which the error-rate generator checks against an integral
  over the decision intervals (to 1e-10). 10 modulation and 16 error-rate vectors; Monte Carlo at
  12 dB within 5 % in both languages. Python 2237 passed, 2 skipped; .NET 1793 passed.
- 2026-11-13: 64-QAM carrier loop and link (ADR 0053): `qam64_carrier_tracking` (decisions as in
  `qam64_demap_hard`, ties included; 7 carrier-loop vectors) and `"qam64"` as a link
  `modulation` (fourth-power coarse frequency and block phases, π/2 resolution). 32-symbol phase
  blocks are too noisy for 64-QAM at 14 dB (the unwrapping slips; BER 0.43), 64 and longer work,
  so 64-QAM configs set `phase_block_symbols`. Link configs `qam64_14db` (273 bit errors in
  Python, 275 in C#, theory 258) and `qam64_noiseless` (0 in both). Python 2247 passed,
  2 skipped; .NET 1803 passed.
- 2026-11-13: Binary and M-ary FSK (conventions: Bits and symbols, FSK; EVM and BER; ADR 0054):
  `fsk_modulate` (continuous phase, orders 2–16, natural binary labels, the phase from an exact
  integer sum of past levels), `fsk_demod_noncoherent` (square-law correlator bank, ties to the
  smallest label), `fsk_ser_theory` and `fsk_ber_theory` (noncoherent orthogonal closed form).
  New generator `vectors/generators/fsk.py` (76 cases) checks the closed form against the
  detector's Rician/Rayleigh error integral to 1e-9. Monte Carlo within 15 % in both languages
  (about 500 symbol errors each; over 10 seeds C# averages 0.97–1.03 of theory). Python 2345
  passed, 2 skipped; .NET 1895 passed.
- 2026-11-13: WAV files in both languages (ADR 0055): `write_wav(path, channels, sample_format)`
  and `read_wav(path)`, one real `Signal` per channel; PCM `u8`/`i16`/`i24`/`i32` with the SigMF
  integer scaling (nothing clipped) and IEEE `f32`/`f64`. Writing uses one fixed layout (plain PCM
  or float `fmt `, `fact` for float, pad byte); reading also takes `WAVE_FORMAT_EXTENSIBLE`,
  unknown chunks and a wrong RIFF size, and rejects compressed formats, other bit depths, a wrong
  block align and partial frames. New generator `vectors/generators/wav.py` writes
  `cases/wav.json` (67 cases: exact file bytes for writes, 34 fixture files for reads); its PCM
  headers are checked against Python's `wave` module, an independent writer. `files.py --check`
  now only looks at SigMF files in `vectors/files/`. Python 2448 passed, 2 skipped; .NET 1979
  passed; conformance 1241/1241 in both. Version 2026.11.13.77.
- 2026-11-13: NumPy `.npy` files in both languages (ADR 0056): `write_npy(path, x)` and
  `read_npy(path)` (C# `WriteNpy`, `ReadNpy<T>`) for 1-D `'<f8'` and `'<c16'` arrays. Writing uses
  the layout `numpy.save` writes (version 1.0, data at byte 128; the Python tests compare bytes
  with `numpy.save` and read back with `numpy.load`). Reading takes versions 1.0 to 3.0 and
  parses the header with a small grammar, the same in both languages, never evaluating it; other
  dtypes, shapes, keys and data sizes are rejected. New generator `vectors/generators/npy.py`
  writes `cases/npy.json` (45 cases: exact bytes for writes, 37 fixture files for reads, NumPy
  and other writers' headers and broken ones). Found while building it: C#'s `double.NaN` has the
  sign bit set and Python's NaN does not, so a written NaN's bytes differ between the languages;
  shared write vectors use only infinities. Python 2539 passed, 2 skipped; .NET 2055
  passed; conformance 1286/1286 in both. Version 2026.11.13.78.
- 2026-11-13: FSK in the link (ADR 0057): `modulation` `"fsk2"` and `"fsk4"` (index 1) run
  `fsk_modulate` through the same channel (AWGN signal power 1). The receiver finds the sample
  timing from the detector's largest tone energy over the whole stream, then the frame from the
  preamble's known tones at that phase, then runs `fsk_demod_noncoherent`. `ber_theory` is
  `fsk_ber_theory`; `frequency_offset_hz`, `phase_offset` and `evm` are now optional and none for
  FSK (C# `double?`, `Evm?`), and the link compare skips EVM for them. Gains are rejected with
  FSK, `sps` must be at least `M`. Found while building it: a preamble-only search often lands a
  sample early under noise (with continuous phase the energy one sample off is only a few
  percent lower), costing several times the errors, so the timing comes from the whole stream
  as in the PSK chain; offsets `delay` and `delay + 1` decide the same bits, so noisy FSK link
  configs keep `delay mod sps < sps − 1`. New link configs `fsk2_noiseless`, `fsk4_noiseless`,
  `fsk2_8db`, `fsk4_7db`. Python 2566 passed, 2 skipped; .NET 2082 passed; conformance
  1286/1286 in both. Version 2026.11.13.79.
- 2026-11-13: Unsigned SigMF sample types (ADR 0058): `u32`, `u16` (each with an order) and `u8`
  (none), real and complex, as offset binary: code `u` is `(u − 2^(b−1))/2^(b−1)`, so the same
  range and step as the signed type, and writing adds `2^(b−1)` to the signed code. C# flips the
  top bit of the signed code. Vector cases by hand (ends, mid-scale, the range edges, NaN) and a
  `receiver_cu8` recording replace the old "unsigned is rejected" cases; the cross-language file
  exchange now covers 28 datatypes. Python 2607 passed, 2 skipped; .NET 2123 passed; conformance
  1317/1317 in both. Version 2026.11.13.80.
- 2026-11-13: Lomb-Scargle periodogram (ADR 0059): `lomb_scargle(times, values, frequencies,
  center=True, normalization="standard")`, the classic form with Scargle's τ, real values,
  caller-given frequencies; `"power"` is `P`, `"standard"` is `2P/Σy²`. A sum of squared cosines
  or sines below `1e-12·N` drops its term (Nyquist of even samples). New generator
  `lomb_scargle.py` (23 cases): closed forms on even samples and, on uneven times, the
  least-squares sinusoid fit solved from its normal equations with no τ. Python 2641 passed,
  2 skipped; .NET 2155 passed; conformance 1340/1340 in both. Version 2026.11.13.82.
- 2026-11-13: OFDM modulate and demodulate (ADR 0060): `ofdm_modulate(symbols, nfft, cp_len,
  subcarriers=None)` and `ofdm_demodulate`, unitary DFT both ways, signed subcarrier indices
  (`−⌊N/2⌋ … N − 1 − ⌊N/2⌋`, filled in the order listed, default all ascending), cyclic prefix
  from the block's tail, whole blocks only. New generator `ofdm.py` (30 cases): blocks by hand,
  the definition as direct sums with cmath (no FFT), round trips, and the prefix dropped on
  samples that are not OFDM. Tests show a multipath channel within the prefix demodulates as one
  gain per subcarrier. Also from review: `lomb_scargle` now rejects strings of digits instead of
  converting them. Python 2685 passed, 2 skipped; .NET 2193 passed; conformance 1370/1370
  in both. Version 2026.11.13.83.
- 2026-11-13: SigMF annotations (ADR 0061): the metadata key `core:annotations`, a list of JSON
  objects, is written to the top-level `annotations` array and read back from it in file order;
  each needs an integer `core:sample_start` ≥ 0 and may have an integer `core:sample_count` ≥ 0,
  other fields kept as they are; the list must be sorted by start (rejected, not sorted, both
  ways); an empty or missing array gives no key. `annotations: null` and a global
  `core:annotations` are rejected on reading. The cross-language file exchange now carries two
  annotations. Both conformance runners compare a JSON list (an array holding a record, a string,
  a bool or null) element by element; the `files` generator gained 12 annotation cases and
  `foreign_ci16` now expects its annotation. Python 2711 passed, 2 skipped; .NET 2221
  passed; conformance 1382/1382 in both. Version 2026.11.13.85. (The first build of this, .84, failed: the C# report writer could not encode a list; fixed.)
- 2026-11-13: Lomb-Scargle false-alarm probability and frequency grid in both languages
  ([ADR 0062](adr/0062-lomb-scargle-significance.md)). `lomb_scargle_false_alarm` /
  `Spectral.LombScargleFalseAlarm` gives, for the standard normalization, the Beta survival
  `(1 − z)^((N − d)/2)` of white Gaussian noise (`d` 3 centered, 2 not; Scargle's exponential form
  is for a known noise variance, so not used) and `1 − (1 − P₁)^M` over `M` frequencies through
  log1p/expm1 (C# has its own Kahan forms). `lomb_scargle_frequencies` /
  `Spectral.LombScargleFrequencies` gives `k/(oversampling·T)` up to `N/(2T)` or a given maximum.
  New generator `lomb_scargle_fap.py` (30 cases, exact fractions); Monte Carlo tests check the
  survival on noise in both languages. Python 2760 passed, 2 skipped; .NET 2269 passed;
  conformance 1412/1412 in both. Version 2026.11.13.86.
- 2026-11-13: OFDM in the link ([ADR 0063](adr/0063-ofdm-link.md)): `modulation = "ofdm"`, Gray
  QPSK on `ofdm_subcarriers` [all but DC] of an `ofdm_nfft` [64] DFT with an `ofdm_cp_len` [16]
  prefix, `P` known preamble blocks. Receiver: van de Beek's prefix metric `|γ| − Φ` for timing
  within a block and the carrier offset, the known preamble samples for the block (the prefix
  ties one block early when the delay exceeds a block, found in testing), per-subcarrier least
  squares over the preamble, decision-directed common phase per block. Noise is defined per data
  subcarrier, so `ber_theory` is QPSK theory (exact channel knowledge; the estimate's loss,
  about `10·log10(1 + 1/P)` dB, bounds the tests). Phase noise, clock offset, loop gains and
  offsets of half a subcarrier or more are rejected. New link configs `ofdm_noiseless`
  (52 subcarriers) and `ofdm_6db`. Python 2785 passed, 2 skipped; .NET 2292 passed;
  conformance 1412/1412 in both. Version 2026.11.13.88 (.87 failed: the noiseless OFDM EVM is rounding error, about −299 dB, so its dB value and peak index differ between languages; the link compare now skips those two when both rms are ≤ 1e-9, docs/testing.md).
- 2026-11-13: Multipath in the OFDM link ([ADR 0064](adr/0064-link-multipath.md)):
  `multipath_delays` and `multipath_gains` (`[re, im]` pairs) run `multipath` first in the
  channel, with room after the frame for every echo; `"ofdm"` only, delays at most `⌊cp/2⌋`. The
  receiver backs its DFT windows off half a prefix from the timing estimate and takes the
  window shift's phase ramp out of `phase_offset`. `ber_theory` is the mean over subcarriers of
  QPSK theory at `|H_k|²·Eb/N₀`. Found in testing: the timing search stopped at the direct
  path's start until the echo room was added, and a BER bracket with 8 preamble blocks failed in
  C# because each run's channel estimate is shared by all its blocks (the tests use 64), and for
  the same reason the flat `ofdm_6db` EVM compare failed at 5.9 sd once the back-off moved the
  windows (its preamble is now 64 blocks too). The
  prefix's frequency estimate is slightly biased by the echo (noiseless: about 0.012 Hz of a
  62.5 Hz spacing). New link configs `ofdm_multipath_noiseless` and `ofdm_multipath_8db`.
  Python 2809 passed, 2 skipped; .NET 2311 passed; conformance 1412/1412 in both.
  Version 2026.11.13.92 (.89 to .91 failed on the lint and the two compares above).
- 2026-11-13: Phase noise and clock offset in the OFDM link
  ([ADR 0065](adr/0065-ofdm-phase-noise-clock.md)): `phase_noise_linewidth_hz`,
  `clock_offset_ppm` and `timing_loop_gains` are accepted for `"ofdm"` (`carrier_loop_gains` stay
  rejected: the block phase is its carrier loop). Every frame is followed by `⌊cp/2⌋` zeros, and
  the clock drift over the frame must fit in what is left of half the prefix after the delay
  spread. The receiver turns each preamble block's estimate to block 0's common phase before the
  average, then runs a per-block loop on the known preamble and then on decisions: the common
  phase `θ` every block and, with `timing_loop_gains`, a second-order loop on the window offset
  `τ` from the phase slope across subcarriers. `ber_theory` is unchanged. Found in testing: with
  a long preamble the prefix's small frequency error turned the averaged estimate more than π/4
  and the link locked a quadrant off (EVM² 2.5 instead of 0.05), and 0.5 Hz of phase noise did
  the same; the band-edge subcarrier `−N/2` cannot survive resampling, so clock-offset runs
  use guard subcarriers. New link configs `ofdm_clock_noiseless`, `ofdm_clock_6db` and
  `ofdm_phase_noise_6db` (52 subcarriers). Python 2817 passed, 2 skipped; .NET 2320 passed;
  conformance 1412/1412 in both. Version 2026.11.13.93.
- 2026-11-13: LMS equalizer ([ADR 0066](adr/0066-lms-equalizer.md)): `lms_equalizer(samples,
  training, num_taps, step, *, samples_per_symbol=1, center=None, decision=None)` in `sync`
  (C# `Sync.LmsEqualizer`), normalized LMS with fractionally spaced taps that start as a unit
  impulse at `center`, trained on the given symbols and then, with `decision`, on the hard
  decisions of QPSK, 8-PSK, 16-QAM or 64-QAM; the result `Equalization` has the symbols, the
  errors and the final taps. New generator `equalizer.py` (18 cases: pass-through at step 0,
  one-tap inversion of a gain at step 1, zero input, the recurrence for each decision and
  spacing, rejects). Python 2854 passed, 2 skipped; .NET 2346 passed; conformance
  1430/1430 in both. Version 2026.11.13.94.
- 2026-11-13: the LMS equalizer in the single-carrier link ([ADR
  0067](adr/0067-link-equalizer.md)): `equalizer_taps` and `equalizer_step` [0.1] in the config;
  with them QPSK, 8-PSK, 16-QAM and 64-QAM take `multipath_delays`. The equalizer replaces the
  final derotation, fractionally spaced at 2 samples per symbol on the matched-filter output from
  the frame start, trained on the preamble and then decision-directed; the preamble no longer
  counts in the EVM and BER. `ber_theory` over multipath is the matched-filter bound (the energy
  the paths give one raised-cosine pulse). Measured 0.1–0.5 dB from the bound on a three-path
  channel; tests allow 1 dB. New link configs `qpsk_equalizer_noiseless`, `qpsk_multipath_6db`,
  `qam16_multipath_12db`. Python 2884 passed, 2 skipped; .NET 2376 passed; conformance
  1430/1430 in both. Version 2026.11.13.96.
- 2026-11-13: frame search in blocks ([ADR 0068](adr/0068-block-frame-search.md)): step 3 of the
  single-carrier receiver adds the magnitudes of the preamble correlation over blocks of
  `phase_block_symbols`, so a residual frequency error no longer turns a long preamble's sum
  through a cycle; with the default `P = B` it is the old search. On a strong-ISI channel at
  6 dB with a 1000-symbol preamble, 10 of 10 seeds now find the frame (4 of 10 missed). Review
  fix: with the equalizer, `preamble_symbols` must be below `num_symbols` (it raised from the
  EVM on an empty span). Python 2889 passed, 2 skipped; .NET 2381 passed; conformance
  1430/1430 in both. Version 2026.11.13.98.
- 2026-11-13: decision-feedback equalizer ([ADR
  0069](adr/0069-decision-feedback-equalizer.md)): `dfe_equalizer` / `Sync.DfeEqualizer`, the LMS
  equalizer plus feedback taps on the past references, one normalized update over both; with no
  feedback taps it is `lms_equalizer` exactly (the two share one implementation). Vectors in
  `vectors/cases/dfe.json` (14 cases, `generators/dfe.py`). On `1 + 0.95 z⁻¹` at N₀ = 0.01 its
  MSE is within 15% of the MMSE-DFE bound (closed form), a fifth of the MMSE linear bound. Python
  2910 passed, 2 skipped; .NET 2402 passed; conformance 1444/1444 in both. Version 2026.11.13.99.
- 2026-11-13: decision feedback and a preamble frequency in the link ([ADR
  0070](adr/0070-link-dfe-preamble-frequency.md)): `equalizer_feedback` runs step 7 as
  `dfe_equalizer`; with the equalizer the frequency is a least-squares line through the
  preamble's full blocks' phases (data-aided), as the blind estimators are about 1 Hz off through
  strong interference. Through an echo of 0.9 one symbol late, at QPSK 8 dB the BER falls from
  0.015 (linear) to 0.0002–0.0007 with two feedback taps, and at 16-QAM 14 dB from 0.34 to under
  0.0002; noiseless, all four modulations decode (64-QAM with a 2000-symbol preamble). Three link
  configs. 8-PSK through it at 12 dB still fails (Next). Python 2925 passed, 2 skipped; .NET
  2417 passed; conformance 1444/1444 in both. Version 2026.11.13.100.
- 2026-11-13: a data-aided coarse frequency with the link equalizer ([ADR
  0071](adr/0071-link-data-aided-coarse-frequency.md)): with `equalizer_taps` and a preamble of 2
  or more, step 2's `f₁` is the angle of the preamble's lag-1 symbol-step correlation at its
  peak over the start, which does not depend on the frequency (range ±R/2). Through the 0.9 echo
  8-PSK at 12 dB now decodes at offsets of 5, 37 and −120 Hz (BER 0.0001–0.001; before, half the
  runs failed with the estimate 31.25 Hz off). One more link config. Python 2927 passed, 2
  skipped; .NET 2421 passed; conformance 1444/1444 in both. Version 2026.11.13.101.
- 2026-11-13: a least-squares equalizer start ([ADR
  0072](adr/0072-least-squares-equalizer-start.md)): `dfe_least_squares` solves the forward and
  feedback taps on the training by elimination with partial pivoting on the normal equations
  (written out in the conventions); `lms_equalizer` and `dfe_equalizer` take `initial_taps` (and
  `initial_feedback`); the link's `equalizer_start = "least_squares"` starts step 7 there.
  Through the 0.9 echo with a 100-symbol preamble 16-QAM at 14 dB falls from a BER of 0.37–0.46
  to 0.002–0.007; QPSK at 8 dB still fails in two of three runs from the frequency (Next). New
  vector suite `dfe_least_squares` (12 cases, by-hand closed forms), initial-start cases in
  `equalizer` and `dfe`, one more link config. Python 2963 passed, 2 skipped; .NET 2448
  passed; conformance 1464/1464 in both. Version 2026.11.13.103.
- 2026-11-13: a phase loop inside the equalizer ([ADR 0073](adr/0073-equalizer-phase-loop.md)):
  `dfe_equalizer`'s `phase_loop_gains = (kp, ki)` turns the forward part by a second-order
  decision-directed loop, the forward taps adapting in their own frame and the feedback unturned;
  the link's `equalizer_loop_gains` passes it through. Through the 0.9 echo with the
  least-squares start and a 100-symbol preamble, at `(0.02, 0.0001)` QPSK at 8 dB, 16-QAM at
  14 dB and 8-PSK at 12 dB all decode (BER ≤ 0.0013, from up to 0.55); noiseless 16-QAM goes
  from 4574 bit errors to none. Loop cases in the `dfe` vectors, one more link config. Python
  2983 passed, 2 skipped; .NET 2463 passed; conformance 1470/1470 in both. Version 2026.11.13.104.
- 2026-11-13: a blind equalizer ([ADR 0074](adr/0074-constant-modulus-equalizer.md)):
  `cma_equalizer(samples, num_taps, step, *, samples_per_symbol=1, center=None, modulus=1.0,
  initial_taps=None)` (C# `Sync.CmaEqualizer`), the normalized constant-modulus algorithm with
  the LMS equalizer's regressor, start and spacing, and no training. Through a mild three-tap
  channel turned 0.7 rad it opens the eye with no known symbols (QPSK 0.006, 16-QAM 0.013 after
  the best rotation), and its taps, turned by the π/2 the known symbols give, start a
  decision-directed LMS that does as well as one trained on every symbol. The link does not use
  it. Vector suite `cma` (20 cases, 3 by hand). Python 3011 passed, 2 skipped; .NET 2488
  passed; conformance 1490/1490 in both. Version 2026.11.13.105.
- 2026-11-13: pilots that correct the phase loop's cycle slips ([ADR
  0075](adr/0075-pilot-slip-correction.md)): `dfe_equalizer` gains `pilots`, `pilot_interval`
  and `slip_window=2` (C# the same, PascalCase). Every `K`-th output after the training is a known
  symbol: the reference there, and every `slip_window` pilots the loop's phase steps by the
  multiple of π/2 (π/4 for 8-PSK) nearest their summed rotation. The link gains
  `pilot_interval` (only with `equalizer_loop_gains`); pilots do not count in the errors. 8-PSK
  at 12 dB with a 100-symbol preamble, seeds 80–89: six of ten slip to 0.32–0.63 without
  pilots, all under 0.01 with one in 20 (the good runs unchanged). The same holds with C#'s
  noise. ADR 0073's "every run" claim corrected (seed 84 slips at its gains). Pilot cases in the
  `dfe` vectors (one by hand), one more link config. Python 3036 passed, 2 skipped; .NET
  2505 passed; conformance 1501/1501 in both. Version 2026.11.13.106.
- 2026-11-13: an RLS equalizer ([ADR 0076](adr/0076-rls-equalizer.md)):
  `rls_equalizer(samples, training, num_taps, forgetting, *, delta=0.01, samples_per_symbol=1,
  center=None, decision=None, initial_taps=None)` (C# `Sync.RlsEqualizer`), exponentially
  weighted recursive least squares with the LMS equalizer's regressor, start, spacing, training
  and decisions. On a zero at radius 0.9 (QPSK, 15 taps) it is at 0.06 mean square error by
  symbols 25–49, where normalized LMS is at 0.32, and at 0.03 after 400, where LMS is at 0.11.
  Its taps are the weighted, regularized least-squares solution, checked against a direct solve
  in the generator and both test suites. The link does not use it yet. Vector suite `rls` (21
  cases, 3 by hand). The architecture's Sync row now lists ADRs 0072–0076. Python 3069
  passed, 2 skipped; .NET 2532 passed; conformance 1522/1522 in both. Version 2026.11.13.107.
- 2026-11-13: RLS training for the decision-feedback equalizer and the link ([ADR
  0077](adr/0077-rls-decision-feedback.md)): `dfe_equalizer(..., forgetting=None, delta=0.01)`
  (C# `forgetting`, `delta`) trains the forward and feedback taps by RLS over the rotated forward
  samples and the past references, with the phase loop, pilots, training and starts unchanged;
  the link's `equalizer_forgetting` passes it. On the two-path echo with a 100-symbol preamble and
  a 5 Hz offset, LMS from the impulse fails on every seed for 16-QAM (0.24–0.45) and 8-PSK (0.32),
  RLS (λ 0.999) gets 0.0001–0.0027; for 8-PSK it also beats the least-squares start, which fails
  on 4 of 6 seeds. Forward-only RLS (ADR 0076) barely helps the link. Vector suite `dfe` now 45
  cases (two checked against the direct least-squares solve); link config `qpsk_dfe_rls_8db`.
  Python 3085 passed, 2 skipped; .NET 2549 passed; conformance 1532/1532 in both. Version
  2026.11.13.108.
- 2026-11-13: multitaper spectra ([ADR 0078](adr/0078-multitaper.md)):
  `dpss_tapers(length, half_bandwidth, num_tapers=None)` (C# `Spectral.DpssTapers`) returns a
  `TaperSet` of the Slepian tapers and their concentrations, by Sturm bisection and inverse
  iteration on the commuting tridiagonal matrix (no dense eigen-solver, so no dependency);
  `multitaper_psd(samples, sample_rate, half_bandwidth, *, num_tapers=None, one_sided=None,
  nfft=None)` (C# `Spectral.MultitaperPsd`) averages the tapered periodograms of the whole input
  in the Welch scaling and folding. The tapers meet the sinc eigen-equation to 1e-11 up to N = 512;
  4096 samples take about 0.5 s in Python. Measured: the first taper at NW 4 leaks 4e-11 of the
  peak from 6 bins out where Hann leaks 1e-6, but all seven tapers leak near the rectangular
  window, which is what the adaptive weights (Next) are for. Vector suite `multitaper` (22 cases:
  tapers by cyclic Jacobi in the generator, each checked against the sinc eigen-equation, two by
  hand). The result type is `TaperSet`, not `Tapers`: a C# record cannot have a property of its
  own name. Python 3118 passed, 2 skipped; .NET 2582 passed; conformance 1554/1554 in both.
  Version 2026.11.13.109.
- 2026-11-13: Thomson's adaptive weights for the multitaper PSD ([ADR
  0079](adr/0079-adaptive-multitaper.md)): `multitaper_psd(..., adaptive=True)` (C# `adaptive:
  true`) combines the eigenspectra bin by bin with the weights
  `λ_j / (λ_j S + (1 − λ_j) σ²/fs)²`, iterated from the mean of the first two to a per-bin fixed
  point (`1e-10`, at most 1000 repeats). On a tone at N 1024, NW 4 with seven tapers the leakage
  6 bins out falls from 3.6e-3 of the peak to 5.8e-7, and 50 bins out from 4.2e-5 to 2.9e-12;
  white noise keeps its level. ADR 0078's context now says the plain average leaks near the
  rectangular window rather than claiming less leakage than any window. Vector suite
  `multitaper` now 28 cases (3 by hand). Python 3127 passed, 2 skipped; .NET 2591 passed;
  conformance 1560/1560 in both. Version 2026.11.13.110.
- 2026-11-13: review of the multitaper code for size: the concentrations were an `O(N²)`
  autocorrelation per taper (93 s at N 65536 in Python, `np.correlate` not using an FFT), and
  adaptive mode always needs them. Both languages now take each autocorrelation by an FFT of
  length `2N`, within 2e-15 of the direct sum; N 65536 with seven tapers now takes about 6 s in
  Python, nearly all in the pure-Python taper solve (linear in N). Python 3127 passed, 2
  skipped; .NET 2591 passed; conformance 1560/1560 in both. Version 2026.11.13.111.
- 2026-11-13: Thomson's harmonic F-test ([ADR 0080](adr/0080-harmonic-f-test.md)):
  `harmonic_f_test(samples, sample_rate, half_bandwidth, *, num_tapers, nfft)` → `HarmonicFTest`
  (C# `Spectral.HarmonicFTest` → `HarmonicFTestResult`) regresses each bin's tapered DFTs on the
  tapers' sums. The result has the line amplitude `μ`, an F statistic with 2 and `2K − 2` degrees
  of freedom, and its exact p-value `(1 + F/(K − 1))^−(K−1)`. Real input gives bins 0 … fs/2;
  complex input gives the two-sided axis. `K ≥ 2`. Under white noise the p-values are uniform
  (5.2% below 0.05 over 20 × 1024 bins), and a 0.3 cosine in unit noise at N 4096 is the smallest
  p-value at about 1e-7. Vector suite `multitaper` now 39 cases (2 more by hand: N = 2 and all
  zeros). Python 3143 passed, 2 skipped; .NET 2607 passed; conformance 1571/1571 in both.
  Version 2026.11.13.112.
- 2026-11-13: generalized Lomb-Scargle ([ADR 0081](adr/0081-generalized-lomb-scargle.md)):
  `generalized_lomb_scargle(times, values, frequencies, *, uncertainties, normalization)` (C#
  `Spectral.GeneralizedLombScargle`) is Zechmeister & Kürster's weighted fit of
  `a cos ωt + b sin ωt + c` with weights `1/σ²`. It uses their τ, so the centered cross term
  vanishes. Standard gives `(χ²₀ − χ²)/χ²₀`; power gives `½(χ²₀ − χ²)`. On samples bunched at a
  cosine's peaks it gives 1 where the classic centered form gives 0.96. With unit σ on even
  samples at bins it equals the classic form within 1e-12. New vector suite
  `generalized_lomb_scargle` (23 cases, 7 by hand), from a stdlib generator solving the weighted
  3×3 normal equations with no τ. Python 3171 passed, 2 skipped; .NET 2635 passed;
  conformance 1594/1594 in both. Version 2026.11.13.113.
- 2026-11-13: Lomb-Scargle false-alarm level
  ([ADR 0082](adr/0082-lomb-scargle-false-alarm-level.md)):
  `lomb_scargle_false_alarm_level(probability, num_samples, *, num_frequencies, center)` (C#
  `Spectral.LombScargleFalseAlarmLevel`) inverts the false-alarm probability in closed form,
  using `log1p`/`expm1` so tiny `p` and large `M` keep full precision. With `center` it also
  serves the generalized form: in a Monte Carlo of weighted Gaussian noise at one frequency, the
  10% level is exceeded at the stated rate in both languages. `lomb_scargle_fap` gains 22 cases:
  6 by hand, 10 round trips through the exact-fraction table, 6 errors (52 in all). Lesson: a
  round trip near `z = 1` is only as good as `1 − z` after rounding `z`, so those cases get a
  looser tolerance. Python 3197 passed, 2 skipped; .NET 2661 passed; conformance
  1616/1616 in both. Version 2026.11.13.114.
- 2026-11-13: multitaper line removal ([ADR 0083](adr/0083-multitaper-line-removal.md)):
  `multitaper_line_removal(samples, sample_rate, half_bandwidth, *, probability, num_tapers,
  one_sided, nfft, adaptive)` (C# `Spectral.MultitaperLineRemoval`, real and complex, returning
  `LineRemovalResult<T>`) is Thomson's reshaping. A bin is a line when its F-test `p` is below
  `probability` (default `1/N`) and its `F` peaks within the half-bandwidth. Each line comes off
  the samples, which is the same as subtracting `μ·V_k(f − f₀)` from every eigencoefficient
  (tested against the DPSS DFTs directly). The PSD is then recomputed with every
  `multitaper_psd` option. The F-test's peak rule keeps one line per peak when padding puts
  several bins over the threshold. `multitaper` gains 12 cases (7 removal, 3 of them by hand:
  pure complex tone, DC, Nyquist; 5 errors), all at least 1.7× from their thresholds. Lesson: at
  the default `1/N` a spectrum expects about one noise line, so tests that count lines set a
  strict probability. The vectors README now states the generator naming rule instead of a list that had fallen behind. Python 3214 passed, 2 skipped; .NET 2678 passed; conformance
  1628/1628 in both. Version 2026.11.13.115.
- 2026-11-14: frequency-sampling FIR design ([ADR 0084](adr/0084-frequency-sampling-fir.md)):
  `fir_frequency_sampling(num_taps, frequencies, gains, sample_rate, window, beta, num_points)`
  (C# `Dsp.FirFrequencySampling`) samples a piecewise-linear gain on `K` points from 0 to fs/2.
  It gives the samples a symmetric filter's linear phase, takes the inverse `2(K − 1)`-point DFT,
  windows the result, and averages the taps with their reverse so they are exactly symmetric.
  There is no rescaling, so a flat gain gives the unit impulse. Even `num_taps` needs zero gain
  at fs/2. New `frequency_sampling` suite of 25 cases: 4 by hand, 7 from the generator's direct
  cosine sums, 14 errors. Lesson: averaging the taps with their reverse before the window did
  not give exact symmetry, because a computed window is only symmetric to round-off. The tests
  caught it, and the averaging now comes last. Python 3244 passed, 2 skipped; .NET 2708
  passed; conformance 1653/1653 in both. Version 2026.11.14.0.
- 2026-11-14: antisymmetric frequency sampling ([ADR 0085](adr/0085-antisymmetric-frequency-sampling.md)):
  `kind` on `fir_frequency_sampling` (`"filter"`, `"hilbert"`, `"differentiator"`), with
  equiripple design's amplitude convention. The grid samples get an extra `−j`, so the taps are a
  sine sum, and they are made exactly antisymmetric after the window. A Hilbert design needs zero
  gain at 0, and an odd length needs zero gain at fs/2 for both kinds. C# `EquirippleKind` is
  renamed `FirKind`, shared by both designs. 11 new cases: 3 by hand (the 3-tap and 2-tap
  differentiators, the 2-tap Hilbert), 4 from the generator's direct sine sums, 4 errors.
  Python 3259 passed, 2 skipped; .NET 2723 passed; conformance 1664/1664 in both.
  Version 2026.11.14.1.
- 2026-11-14: antisymmetric least-squares design ([ADR 0086](adr/0086-antisymmetric-least-squares.md)):
  `kind` on `fir_least_squares` (`"filter"`, `"hilbert"`, `"differentiator"`), so all three
  band-target FIR designs share it. Sine bases replace the cosines, and the normal equations use
  closed-form sine moments up to `ν²`, because the differentiator's target `−2πν·D(ν)` is
  quadratic. The weight is plain, unlike equiripple's relative differentiator weight, whose
  integrals have no closed form. Targets the type cannot meet (at 0, and at fs/2 for odd `N`) are
  part of the error, as for type II filters. 9 new cases: 2 by hand (the 2-tap Hilbert
  `[−2/π, 2/π]`, the 3-tap differentiator `[1, 0, −1]`), 5 from the generator's Simpson-checked
  integrals solved exactly, 2 errors. Python 3274 passed, 2 skipped; .NET 2738 passed;
  conformance 1673/1673 in both. Version 2026.11.14.2.
- 2026-11-14: half-precision SigMF samples ([ADR 0087](adr/0087-half-float-samples.md)):
  `rf16_le`, `rf16_be`, `cf16_le` and `cf16_be` in `encode_samples`, `decode_samples`,
  `write_sigmf` and `read_sigmf`, as IEEE binary16 (NumPy `float16`, C# `Half`). Writing rounds
  once from the double, never through binary32, which could land on a different value. Beyond
  65504 is ±inf, as for `f32`, and subnormals are kept. The files generator packs binary16 by hand
  with exact rational rounding and checks each value against `struct`'s `e` format. 14 new cases:
  the round-trip set for the four types, by-hand cases for the limits, ties, overflow,
  subnormals and a double-rounding trap, and a big-endian `cf16` recording. The `half_float`
  rejection recording became `wide_int` (`ri64_le`). A new test round-trips every non-NaN binary16
  pattern in both languages. Lesson: the Python round-trip test measured the complex error as
  `|y − x|` and C# measured each part, so `f16`'s coarser step failed only in Python. Both now
  measure each part. Python 3294 passed, 2 skipped; .NET 2758 passed; conformance
  1687/1687 in both. Version 2026.11.14.3.
- 2026-11-14: more `.npy` dtypes on read ([ADR 0088](adr/0088-npy-read-dtypes.md)): `read_npy`
  takes `'<f8'`, `'>f8'`, `'<f4'`, `'>f4'`, `'<f2'`, `'>f2'`, `'<c16'`, `'>c16'`, `'<c8'` and
  `'>c8'`, widened exactly to `float64` / `complex128`. `=` and `|` byte orders, long doubles
  (`'<f16'`) and integers are still rejected, and `write_npy` is unchanged. The npy generator packs
  the data with `struct` (`d`, `f`, `e`, both byte orders) from values each type holds exactly. 13
  new cases: 9 files to read, and 7 rejections that replace the old `big_endian` and `float32`
  rejections. The C# runner now picks `Complex` for any `c8` or `c16` descr. New tests read
  `numpy.save` output of every dtype in Python, and hand-packed files in C#. Lesson: a
  test value has to be exact in the narrowest type. 1000.25 is not exact in binary16, and only
  C#, which compares with the original value, caught it. Python 3322 passed, 2 skipped;
  .NET 2779 passed; conformance 1700/1700 in both. Version 2026.11.14.4.
- 2026-11-14: NumPy `.npz` archives (ADR 0089): `write_npz(path, arrays)` and `read_npz(path)`
  (C# `WriteNpz`, `ReadNpz`, the latter returning an `OrderedDictionary<string, Array>`). Each member
  is a `.npy` file as `write_npy` writes and `read_npy` reads, keyed by its name without `.npy`, in
  archive order. Writing stores members uncompressed with a fixed 1980-01-01 timestamp, so the bytes
  are the same in both languages and `numpy.load` reads them. Reading takes stored and deflated
  members, ZIP64 extra fields (which `numpy.savez` always writes), data descriptors, UTF-8 names and
  archive comments. It rejects encryption, other methods (bzip2, LZMA, Deflate64), multi-disk and
  ZIP64-end archives, a bad CRC-32, a wrong size, non-`.npy` members and duplicate keys. Both
  languages parse the ZIP by hand (CRC-32 and inflate from `zlib` and `System.IO.Compression`)
  rather than through `zipfile` or `ZipArchive`, because the two accept different methods. New
  generator `npz.py` (43 cases, 33 archives, stdlib `struct` and `zlib` only); its good archives
  were also checked with `numpy.load`. Lesson: an archive comment that holds the end signature is
  ambiguous, and `zipfile` takes the wrong record, so it was not kept as a good case.
  Python 3382 passed, 2 skipped; .NET 2837 passed; conformance 1743/1743 in both. Version
  2026.11.14.5.
- 2026-11-14: integer `.npy` dtypes on read (ADR 0090): `read_npy`, and so `read_npz`, also
  read `'|i1'`, `'|u1'` and `<`/`>` `i2`, `u2`, `i4`, `u4`, `i8`, `u8` as `float64` values with
  no scaling. 64-bit values beyond 2^53 round to the nearest double, ties to even. A one-byte
  integer must use `|`, as NumPy writes it. Booleans and `=` stay rejected. Generator `npy.py`
  gained 16 good integer cases (each width and byte order, from `struct`, plus two cases rounded
  by hand) and 6 bad ones, all checked against `numpy.load`; `npz.py`'s bad member is now a
  boolean array. Lesson: a NumPy test that concatenates a `uint64` maximum with an `int64` array
  silently goes through `float64`; build the array in its own dtype.
  Python 3422 passed, 2 skipped; .NET 2873 passed; conformance 1764/1764 in both. Version
  2026.11.14.6.
- 2026-11-14: WAV `LIST`/`INFO` text tags (ADR 0091): `read_wav_info(path)` (C# `ReadWavInfo`)
  returns the tags of every `LIST`/`INFO` chunk in file order as an ordered mapping of ID to text,
  decoded byte for byte as Latin-1, each text up to its first NUL; `write_wav` (both C# overloads)
  takes an optional `info` and writes a `LIST`/`INFO` chunk after `data`, with IDs of four `A`–`Z`
  or `0`–`9` characters and printable ASCII texts. No or empty `info` writes the same bytes as
  before, and `read_wav` still ignores the tags. Duplicate IDs and chunks running past their
  container are rejected; a walk ends when fewer than 8 bytes are left, so missing final pad
  bytes are fine. Generator `wav.py` gained 7 good and 9 bad write cases and 15 good and 8 bad
  read files, the tagged PCM files checked with the `wave` module.
  Python 3491 passed, 2 skipped; .NET 2938 passed; conformance 1803/1803 in both. Version
  2026.11.14.7.
- 2026-11-14: 2-D `.npy` arrays (ADR 0092): `read_npy_2d(path)` (C# `ReadNpy2D<T>`, a `T[,]`)
  reads a `.npy` of shape `(rows, columns)` in either `fortran_order`, with every dtype
  `read_npy` reads, and returns it in C order; `write_npy` (C# `WriteNpy(path, double[,])` and
  `WriteNpy(path, Complex[,])`) writes a 2-D array in C order, byte for byte what `numpy.save`
  writes. Zero rows or columns are allowed; each dimension is at most 2147483591, the largest
  .NET allocates for a rectangular array (2^31 − 1 throws there, found by the C# tests).
  `read_npy` and `read_npy_2d` each reject the other's files; `.npz` stays 1-D. Generator
  `npy.py` gained 6 write cases and 11 good and 8 bad `m2_*.npy` read files, all cross-checked
  with `numpy.save` and `numpy.load`.
  Python 3566 passed, 2 skipped; .NET 2979 passed; conformance 1828/1828 in both. Version
  2026.11.14.8.
- 2026-11-14: 2-D `.npz` members (ADR 0093): `read_npz` returns each member at its own
  dimensions, a 2-D member read as `read_npy_2d` reads a file (C#: a `double[,]` or `Complex[,]`
  in the `OrderedDictionary<string, Array>`), so one archive may mix 1-D and 2-D members; 0-D
  and 3-D members are still rejected. `write_npz` takes 2-D values too (C# `double[,]` and
  `Complex[,]`), each member the bytes `write_npy` writes. No separate `read_npz_2d`: the C#
  values already carry their rank. Generator `npz.py` gained 3 write cases and 4 good and 4 bad
  read archives, cross-checked with `numpy.load`.
  Python 3587 passed, 2 skipped; .NET 2993 passed; conformance 1839/1839 in both. Version
  2026.11.14.9.
- 2026-11-14: WAV cue points (ADR 0094): `read_wav_cues(path)` (C# `ReadWavCues`) returns each
  point of the `cue ` chunk in its order as (position in frames, label), the labels from `labl`
  subchunks of every `LIST`/`adtl` chunk matched by cue ID, `""` for none. `write_wav` takes an
  optional `cues` of (position, label) pairs, positions 0 to the length, labels printable ASCII,
  and writes a `cue ` chunk (IDs 1, 2, …, play order = sample offset) and a `LIST`/`adtl` for
  the non-empty labels after `data`, before `LIST`/`INFO`. Rejected on read: two `cue ` chunks,
  a size that is not 4 + 24 × count, a point outside the `data` chunk (`wavl` lists), a
  duplicate ID, a position past the frames, a label with no point or a second label. Cue IDs
  are not exposed. Generator `wav.py` gained 12 write cases and 34 read files, the PCM ones
  cross-checked with the `wave` module.
  Python 3658 passed, 2 skipped; .NET 3053 passed; conformance 1885/1885 in both. Version
  2026.11.14.10.
- 2026-11-14: WAV cue regions (ADR 0095): a cue is now (position, length, label), length 0 for a
  plain point, in `read_wav_cues` and `write_wav` (C# `(long Position, long Length, string
  Label)`), replacing ADR 0094's pairs. A non-zero length is written as a 20-byte `ltxt`
  (purpose `rgn `, locale fields 0, no text) after the cue's `labl`; on read an `ltxt` gives the
  length, its purpose, locale and text ignored. Rejected: an `ltxt` under 20 bytes, one with no
  cue point or a second for one ID, and a region running past the frames (on write too). The
  generator's `note_ltxt_skipped` file became `note_skipped`, since `ltxt` is now read; it
  gained 6 write cases and 11 read files.
  Python 3681 passed, 2 skipped; .NET 3075 passed; conformance 1902/1902 in both. Version
  2026.11.14.11.
- 2026-11-14: Multi-channel SigMF recordings (ADR 0096): `read_sigmf_channels` /
  `write_sigmf_channels` (C# `ReadSigmfChannels`, `WriteSigmfChannels`) read and write one signal
  per channel, samples interleaved frame by frame; `core:num_channels` an integer from 1 to
  65535 (`MAX_CHANNELS` / `MaxChannels`). Every channel shares the rate, frequency, time origin,
  units, impedance and metadata (each its own copy); writing builds each channel's metadata file
  and rejects channels whose files differ, or of mixed kind or length. `read_sigmf` still takes
  one channel and now names `read_sigmf_channels` when refusing more; one channel gives the
  `write_sigmf` files byte for byte. The files generator gained 11 recordings (3 multi-channel,
  7 bad channel counts or frames, an explicit `core:num_channels: 1`) and 16 cases.
  Python 3717 passed, 2 skipped; .NET 3113 passed; conformance 1918/1918 in both. Version
  2026.11.14.12.
- 2026-11-14: Multi-capture SigMF recordings (ADR 0097): `read_sigmf_captures` (C#
  `ReadSigmfCaptures`) reads a one-channel recording as one signal per capture, from its
  `core:sample_start` to the next capture's, each with its capture's `core:frequency` and the
  recording's time origin plus start over rate. Each annotation goes to the last segment starting
  at or before it, its start rebased; a segment with none has no annotations key. Starts must be
  integers (not bools or floats), the first 0, strictly increasing and not past the samples (one
  at the end is an empty segment); no captures is one segment at frequency 0. `read_sigmf` still
  rejects differing frequencies and now names the new reader. Writing captures is not built. The
  files generator gained 11 recordings (2 good, 9 bad) and 16 cases.
  Python 3750 passed, 2 skipped; .NET 3147 passed; conformance 1934/1934 in both. Version
  2026.11.15.0.
- 2026-11-15: Baluev false-alarm probability (ADR 0098): `lomb_scargle_false_alarm_baluev(power,
  times, max_frequency, center=True)` (C# `Spectral.LombScargleFalseAlarmBaluev`) estimates, for
  the standard normalization, the chance that white noise exceeds `z` anywhere up to `f_max`. It
  uses Baluev's (2008) alias-free form `1 − (1 − P₁)·e^(−τ)`, where `τ` comes from the variance of
  the times, so no count of independent frequencies is needed. The gamma ratio uses an exact
  recurrence, so neither language needs a log-gamma. It is within a few ε of the exact rational
  product at `N = 2·10⁴`, where `math.lgamma` is off by 1.5e-11. The `lomb_scargle_fap.py`
  generator gained 18 cases (one by hand at `N = 4`, the rest from `math.lgamma`). Monte Carlo
  tests in both languages check a 100-frequency grid search on uneven times.
  Python 3792 passed, 2 skipped; .NET 3180 passed; conformance 1952/1952 in both. Version
  2026.11.15.1.
- 2026-11-15: Baluev false-alarm level (ADR 0099): `lomb_scargle_false_alarm_level_baluev(
  probability, times, max_frequency, center=True)` (C# `Spectral.LombScargleFalseAlarmLevelBaluev`)
  inverts the Baluev probability by bisection on `[0, 1]` until the midpoint stops moving, with the
  same steps in both languages. Both functions now share one checked setup and one core. `F` is
  not quite monotone near 1 and at `N = d + 1`, so the level is defined as the crossing bisection
  finds; `p = 1` gives 0 directly. The generator gained 14 cases (round trips through its own
  `math.lgamma` route, the ends, an `N = 4` case by hand, and rejects).
  Python 3820 passed, 2 skipped; .NET 3207 passed; conformance 1966/1966 in both. Version
  2026.11.15.2.
- 2026-11-15: writing multi-capture SigMF recordings (ADR 0100): `write_sigmf_captures(path,
  segments, datatype=None)` (C# `SignalFiles.WriteSigmfCaptures`) joins signals of one kind into
  one recording, one capture per segment, each with its own center frequency. Each later time
  origin must be exactly the first's plus `start / sample_rate`, the expression the reader uses,
  so a `read_sigmf_captures` result writes back to the same bytes; anything else is rejected
  rather than rounded. Everything else must be identical, only the last segment may be empty, and
  annotations move up by the segment's start (in every segment but the last, each must start
  inside it). One segment gives the `write_sigmf` files. The expected metadata is written out by
  hand in the tests of both languages.
  Python 3837 passed, 2 skipped; .NET 3222 passed; conformance 1966/1966 in both. Version
  2026.11.15.3.
- 2026-11-15: Lomb-Scargle bootstrap (ADR 0101): `lomb_scargle_bootstrap(times, values,
  frequencies, draws, *, seed, center=True)` (C# `Spectral.LombScargleBootstrap`, with an `int` or
  `Random` seed) returns each draw's highest standard periodogram value. A draw resamples the
  values with replacement at the original times. A draw that cannot be normalized gives 0. The
  random streams differ between languages. So the generator has only seed-independent cases (a
  constant uncentered series, from its own least-squares fit) and rejects, 7 in all. Tests in
  both languages check the peaks on Gaussian noise against the Baluev estimate, and that a strong
  tone is above every draw.
  Python 3856 passed, 2 skipped; .NET 3242 passed; conformance 1973/1973 in both. Version
  2026.11.15.4.
- 2026-11-16: sample clock drift (ADR 0102): `clock_drift(samples, ppm_start, ppm_end, *,
  half_width=16)` (C# `Channel.ClockDrift`), a clock offset linear in input time from `ppm_start`
  at the first sample to `ppm_end` at the last. The read positions follow the recurrence
  `t_{n+1} = r + (1 + d)·t_n`, computed in closed form as `r·expm1(n·log1p(d))/d` so a small `d`
  keeps its digits. Equal offsets give `clock_offset` bit for bit. The generator runs the
  recurrence in exact rationals and reads with its own kernel; the output length of one case is
  worked by hand. 15 vectors.
  Python 3886 passed, 2 skipped; .NET 3269 passed; conformance 1988/1988 in both. Version
  2026.11.16.0.
- 2026-11-16: multiterm Lomb-Scargle (ADR 0103): `lomb_scargle_multiterm(times, values,
  frequencies, terms, *, uncertainties=None, normalization="standard")` (C#
  `Spectral.LombScargleMultiterm`) fits a constant and `terms` harmonics at each frequency, with
  weights. It is solved by modified Gram-Schmidt on weighted, centered columns in a fixed order,
  dropping a column the earlier ones already span, below the ADR 0081 threshold. `terms = 1` is
  the generalized form to rounding. The generator solves the uncentered normal equations in
  exact rationals. A square wave on eight samples is worked by hand from its DFT: one term
  explains `(1 + √2/2)/2`, three explain all of it. The standard form rejects equal values
  outright, because weights that do not sum to exactly 1 could leave a tiny scatter. 22 vectors.
  Python 3929 passed, 2 skipped; .NET 3305 passed; conformance 2010/2010 in both. Version
  2026.11.16.1.
- 2026-11-16: sample clock jitter (ADR 0104): `clock_jitter(samples, rms, *, seed,
  half_width=16)` (C# `Channel.ClockJitter`, with an `int` or `Random` seed) reads each sample at
  `n + rms·gₙ` through the fractional delay kernel, white Gaussian jitter of up to half a sample.
  The streams differ between languages, so the 8 vectors are the seed-independent ones
  (`rms = 0`, empty input, rejects). Tests in both languages check a tone's error power against
  `2(1 − e^{−(2πf·rms)²/2})` and that the recovered offsets are white with the given spread.
  Python 3949 passed, 2 skipped; .NET 3324 passed; conformance 2018/2018 in both. Version
  2026.11.16.2.
- 2026-11-16: noise figure by the Y-factor method (ADR 0105): `noise_figure_y_factor(hot_power,
  cold_power, enr_db, *, cold_temperature=290.0)` (C# `Measurements.NoiseFigureYFactor`) returns
  a `NoiseFigure` with Y, F, the noise figure in dB and the noise temperature, from
  `F = (ENR − Y·(T_c/T₀ − 1))/(Y − 1)`, `T₀ = 290 K`, so a cold load away from `T₀` is handled.
  A non-positive F is rejected; `0 < F < 1` is returned. The vectors are hand derivations; the
  tests also measure a simulated device of known noise temperature.
  Python 4028 passed, 2 skipped; .NET 3402 passed; conformance 2040/2040 in both. Version
  2026.11.16.3.
- 2026-11-16: cascaded noise figure (ADR 0106): `noise_figure_cascade(noise_figures_db,
  gains_db)` (C# `Measurements.NoiseFigureCascade`) applies Friis' formula to matched stages in
  chain order and returns a `CascadeNoiseFigure`: F, NF, noise temperature, total gain and each
  stage's term. Losses are stages with negative gain; a noise figure below 0 dB is rejected. The
  vectors are hand derivations, including a 6 dB loss before a 2 dB amplifier giving 8 dB.
  Python 4052 passed, 2 skipped; .NET 3427 passed; conformance 2053/2053 in both. Version
  2026.11.16.4.
- 2026-11-16: two-tone intermodulation (ADR 0107): `two_tone_imd(samples, sample_rate, f1, f2,
  *, window, beta, width)` (C# `Measurements.TwoToneImd`, real and complex) groups DC, the two
  tones and the products `2f₁ − f₂` and `2f₂ − f₁` (aliased) on the tone metrics' spectrum and
  returns their powers, each product's dBc to the mean tone power, and the intercept from the
  worse product, `ip3_db = 10·log10 P_t − worst/2`. A group landing on one already claimed is
  rejected. The vectors are a cubic nonlinearity expanded by hand, real and complex, on coherent
  tones; the tests check the small-drive intercept `A² = 4/(3|a₃|)`.
  Python 4076 passed, 2 skipped; .NET 3451 passed; conformance 2066/2066 in both. Version
  2026.11.16.5.
- 2026-11-16: single-sideband phase noise (ADR 0108): `phase_noise_ssb(samples, sample_rate,
  offsets, *, carrier, nperseg, window, beta, width)` (C# `Measurements.PhaseNoiseSsb`, real and
  complex) reads `L(f)` in dBc/Hz from a Welch PSD: the carrier is the strongest bin (or the one
  at `carrier`) with the tone metrics' group, and `L` is the mean PSD of the two sidebands over
  the group's power. Offsets inside the group or past the spectrum are rejected; the complex
  spectrum's upper edge `fs/2` is excluded. The vectors are pure phase modulation expanded by
  Jacobi–Anger, `L = J_k²/(J_0²·ENBW)`, real and complex, one segment and several; the tests
  check Wiener phase noise against its discrete Lorentzian as a statistic.
  Python 4098 passed, 2 skipped; .NET 3472 passed; conformance 2082/2082 in both. Version
  2026.11.16.6.
- 2026-11-16: integrated phase noise (ADR 0109): `integrated_phase_noise(samples, sample_rate,
  f_lo, f_hi, *, carrier, nperseg, window, beta, width)` (C# `Measurements.IntegratedPhaseNoise`,
  real and complex) sums the PSD's whole bins with `f_lo ≤ |f − f_c| ≤ f_hi` on both sides over
  the carrier group's power (the carrier as for `phase_noise_ssb`, now shared code), and returns
  it in dBc, as the RMS phase `φ_rms` in radians and as the RMS jitter `φ_rms/(2π|f_c|)`. The
  vectors are pure phase modulation, `ratio = Σ J_k²/J_0²` over the lines in the band, real and
  complex; the tests check a small sine's `m/√2` and Wiener phase noise against the Lorentzian's
  arctan integral as a statistic.
  Python 4115 passed, 2 skipped; .NET 3489 passed; conformance 2092/2092 in both. Version
  2026.11.16.7.
- 2026-11-16: second-order intermodulation (ADR 0110): `two_tone_ip2(samples, sample_rate, f1,
  f2, *, window, beta, width)` (C# `Measurements.TwoToneIp2`, real and complex) groups the
  products `f₂ − f₁` and `f₁ + f₂` after DC and the tones, sharing `two_tone_imd`'s code, and
  returns `ip2_db = 10·log10 P_t − worst_imd_dbc`. The vectors are a square law expanded by hand
  on real tones (one sum folded) and `x + a₂|x|²` on complex tones, whose sum product is empty;
  the tests check the intercept `A_IP2 = 1/|a₂|` and that it does not move with drive.
  Python 4130 passed, 2 skipped; .NET 3504 passed; conformance 2101/2101 in both. Version
  2026.11.16.8.
- 2026-11-16: ACPR through an RRC channel filter (ADR 0111): `acpr_rrc(frequencies, psd, center,
  symbol_rate, alpha, offsets, *, span)` (C# `Spectral.AcprRrc`) weights each bin's power at its
  centre by the RRC's `|H|²`, peak 1, instead of a rectangle, and returns `acpr`'s result. Bins
  need no partial edges: the raised cosine's bin sum of a flat PSD is exactly the symbol rate
  whenever `R/Δ` is whole. The vectors work flat, stepped and single-line PSDs by hand (the
  taper's cosines cancelling in pairs); the tests check an RRC QPSK keeps `1 − α/4` of its power
  and white noise reads the same in every channel.
  Python 4175 passed, 2 skipped; .NET 3531 passed; conformance 2116/2116 in both. Version
  2026.11.16.9.
- 2026-11-16: gain compression (ADR 0112): `gain_compression(input_db, output_db, *,
  compression_db=1.0, linear_points=1)` (C# `Measurements.GainCompression`) takes a drive sweep's
  levels, takes the small-signal gain from the lowest steps and interpolates the compression
  point linearly in dB between steps (NaN when the sweep never gets there), with the output point
  and the saturated output. The vectors are piecewise sweeps with round points and the cubic's
  fundamental `a₁A + ¾a₃A³`; the tests find the textbook `A² = (4/3)(1 − 10^(−1/20))|a₁/a₃|`.
  Python 4204 passed, 2 skipped; .NET 3552 passed; conformance 2130/2130 in both. Version
  2026.11.16.10.
- 2026-11-16: AM/AM and AM/PM (ADR 0113): `am_am_pm(input, output, edges_db)` (C#
  `Measurements.AmAmPm`) bins paired complex samples by input level `20·log10|x|` and gives each
  bin's gain and phase from the mean complex ratio `y/x` (so a bin across the ±180° wrap
  averages correctly), with its centre level and count; empty bins are NaN. The vectors run the
  Saleh model on samples set to one amplitude per bin, by hand; the tests read a Rapp limiter's
  curve through `gain_compression` to its analytic 1 dB point. The C# conformance runner now
  compares integer arrays.
  Python 4224 passed, 2 skipped; .NET 3566 passed; conformance 2139/2139 in both. Version
  2026.11.16.11.
- 2026-11-16: Saleh and Rapp amplifier models (ADR 0114): `saleh_amplifier(samples, alpha_a,
  beta_a, alpha_phi, beta_phi)` and `rapp_amplifier(samples, gain, saturation, smoothness)` (C#
  `Channel.SalehAmplifier`, `Channel.RappAmplifier`) on the complex envelope,
  `y = (x/r)·A(r)·e^{jΦ(r)}`, zero to zero; Rapp switches to `A_sat/(1 + u^{−2p})^{1/(2p)}` above
  the knee so a huge drive reads `A_sat`. Vectors are the formulas by hand at chosen samples;
  the tests read the curves back through `am_am_pm`, find Rapp's analytic 1 dB point through
  `gain_compression`, and Saleh's output peak at `1/√β_a`.
  Python 4260 passed, 2 skipped; .NET 3600 passed; conformance 2157/2157 in both. Version
  2026.11.16.12.
- 2026-11-16: phase noise with spurs removed (ADR 0115): `phase_noise_ssb` and
  `integrated_phase_noise` take `spur_offsets` (C# `spurOffsets`), the spurs' offsets in Hz.
  On a copy of the Welch PSD, each side of each offset, in order, has the spur's group (the
  carrier group's width) replaced by a straight line in linear PSD between the bins just outside
  it; a side past the spectrum is skipped, an edge past it takes the other edge's value, and a
  spur whose group would touch the carrier group is `invalid_argument`. Vectors are Jacobi-Anger
  spectra plus spur tones, worked by hand; the tests take a -20 dBc spur off Wiener phase noise
  and get the integral without it back.
  Python 4287 passed, 2 skipped; .NET 3625 passed; conformance 2174/2174 in both. Version
  2026.11.16.13.
- 2026-11-16: phase noise spur finder (ADR 0116): `phase_noise_spurs(samples, sample_rate,
  f_lo, f_hi, *, threshold_db=10.0, ...)` (C# `Measurements.PhaseNoiseSpurs`) reports each bin in
  the offset band that is the peak of its group and whose group power stands `threshold_db` above
  the straight line between its edge bins, the line ADR 0115 would put there. Its offset is signed
  and its level is the power above the line, in dBc; `abs(offsets)` feeds `spur_offsets`. The
  band may not come within 2w + 1 bins of the carrier. Vectors are Jacobi-Anger spectra plus
  spur tones, by hand; the tests find a -20 dBc spur on Wiener phase noise, find none on the
  noise alone, and remove what they find.
  Python 4315 passed, 2 skipped; .NET 3651 passed; conformance 2186/2186 in both. Version
  2026.11.16.14.
- 2026-11-16: fifth-order intermodulation and IP5 (ADR 0117): `two_tone_ip5(samples,
  sample_rate, f1, f2, ...)` (C# `Measurements.TwoToneIp5`) claims DC, the tones, then
  `3f1 - 2f2` and `3f2 - 2f1` as `two_tone_ip2` does, and reports `ip5_db = 10 log10 P_t -
  worst_imd_dbc/4`. Vectors expand `x + a5 x^5` on two cosines and `x + a5 |x|^4 x` on two
  exponentials exactly, by hand, including a folded product; the tests check the expansion at two
  drives and the textbook limit `A_IP5^4 = 8/(5|a5|)`.
  Python 4334 passed, 2 skipped; .NET 3669 passed; conformance 2195/2195 in both. Version
  2026.11.16.15.
- 2026-11-16: noise power ratio (ADR 0118): `noise_power_ratio(frequencies, psd, band, notch, *,
  span=None)` (C# `Spectral.NoisePowerRatio`) is the mean PSD of the band outside the notch over
  the mean PSD in the notch, by the channel power rule, in dB; `+inf` for an empty notch. Vectors
  are short PSDs worked by hand; the tests fill a notched multitone's notch with a cubic and check
  the result against the cubic expanded by convolution, and the 2 dB-per-dB slope.
  Python 4353 passed, 2 skipped; .NET 3689 passed; conformance 2206/2206 in both. Version
  2026.11.16.16.
- 2026-11-16: power CCDF (ADR 0119): `power_ccdf(samples, levels_db)` (C#
  `Measurements.PowerCcdf`) is the fraction of samples whose `|x|²` is strictly above the mean
  power by each level; `power_ccdf_level(samples, probability)` (C# `Measurements.PowerCcdfLevel`)
  reads it the other way, the `(⌊pN⌋ + 1)`-th largest power over the mean in dB, the PAPR for
  `p < 1/N`. Vectors are integer-power sets counted by hand, with ties; the tests check complex
  Gaussian noise against `exp(−g)` and real Gaussian noise against `erfc(√(g/2))`.
  Python 4378 passed, 2 skipped; .NET 3714 passed; conformance 2222/2222 in both. Version
  2026.11.16.17.
- 2026-11-16: spectral flatness (ADR 0120): `spectral_flatness(frequencies, psd, *, band=None,
  span=None)` (C# `Spectral.SpectralFlatness`) is the geometric mean of the PSD over its arithmetic
  mean, each bin weighted by its overlap with the band, by the channel power rule's bins; 0 and
  `−∞` dB when a weighted bin is zero. Vectors are short PSDs worked by hand; the tests check the
  two-level closed form, a tone, white noise against `exp(−γ)`, and scale invariance.
  Python 4398 passed, 2 skipped; .NET 3734 passed; conformance 2235/2235 in both. Version
  2026.11.16.18.
- 2026-11-16: spectral centroid and RMS bandwidth (ADR 0121): `spectral_moments(frequencies, psd, *,
  band=None, span=None)` (C# `Spectral.SpectralMoments`) integrates the PSD as a step density
  over the band exactly: power, centroid, and the RMS spread about the centroid, so a flat band
  of width `B` gives `B/√12`. Vectors are worked in exact fractions from `E f²`; the tests check
  rectangles, a cut band, a Gaussian PSD, an axis shift and agreement with channel power.
  Python 4417 passed, 2 skipped; .NET 3753 passed; conformance 2247/2247 in both. Version
  2026.11.16.19.
- 2026-11-16: x dB bandwidth (ADR 0122): `db_bandwidth(frequencies, psd, drop_db, *, band=None)`
  (C# `Spectral.DbBandwidth`) walks out from the peak (the first on ties) to the first bin at or
  below `drop_db` under it on each side and interpolates the edge linearly in power; no crossing
  is an error. Vectors are short PSDs worked by hand with Fractions; the tests check a Gaussian
  PSD's `2σ·sqrt(x·ln 10 / 5)`, a rectangle, scaling, and a dip that ends the walk.
  Python 4435 passed, 2 skipped; .NET 3771 passed; conformance 2259/2259 in both. Version
  2026.11.16.20.
- 2026-11-16: single-tone frequency (ADR 0123): `kay_frequency(samples, sample_rate)` (C#
  `Measurements.KayFrequency`) is Kay's weighted phase-difference estimator, with the phase step
  as `atan2` of `x[n+1]·conj x[n]` written out, and parabolic weights that sum to 1. Zero samples
  are an error, because their phase depends on the zero's sign bits. The vectors use samples on
  the axes and noiseless tones. The tests sweep exact tones and check that the variance at 30 dB
  SNR is within 15 % of the CRLB.
  Python 4459 passed, 2 skipped; .NET 3797 passed; conformance 2272/2272 in both. Version
  2026.11.16.21.
- 2026-11-16: spectral rolloff (ADR 0124): `spectral_rolloff(frequencies, psd, fraction, *,
  band=None, span=None)` (C# `Spectral.SpectralRolloff`) walks the step density of the spectral
  moments to where the running power reaches `fraction` of the band's, interpolating linearly in
  that bin. Empty bins before the answer are passed over. Fraction 1 gives the top of the last
  bin with power. The vectors are worked by hand with Fractions, and the generator asserts that
  its walk agrees with each hand value. The tests cover a flat PSD, scaling, rising with the
  fraction, symmetry and a cut band.
  Python 4485 passed, 2 skipped; .NET 3823 passed; conformance 2287/2287 in both. Version
  2026.11.16.22.
- 2026-11-16: spectral crest factor (ADR 0125): `spectral_crest(frequencies, psd, *, band=None,
  span=None)` (C# `Spectral.SpectralCrest`) gives `SpectralCrest(peak, mean, crest, crest_db)`.
  The peak is over every bin that overlaps the band, and the mean is weighted by overlap, as for
  the flatness. The vectors are worked by hand with Fractions, including a bin that only touches
  the band. The tests cover scaling, a tone over an exponential noise floor, crest ≥ 1, and a
  flat PSD.
  Python 4499 passed, 2 skipped; .NET 3837 passed; conformance 2297/2297 in both. Version
  2026.11.16.23.
- 2026-11-16: spectral skewness and kurtosis (ADR 0126): `spectral_shape(frequencies, psd, *,
  band=None, span=None)` (C# `Spectral.SpectralShape`) integrates the step density of the
  spectral moments exactly about the centroid. The result is `SpectralShape(skewness, kurtosis)`,
  not excess, so a flat band gives 0 and 9/5. The vectors use Fraction raw moments expanded
  binomially, a different route from the libraries'. The tests cover mirroring, axis shift and
  stretch, scaling, a Gaussian with the step's own spread, and a flat cut band.
  Python 4515 passed, 2 skipped; .NET 3854 passed; conformance 2308/2308 in both. Version
  2026.11.16.24.
- 2026-11-16: spectral slope (ADR 0127): `spectral_slope(frequencies, psd, *, band=None,
  span=None, db=False)` (C# `Spectral.SpectralSlope`) is the continuous least-squares line
  through the PSD's step function over the band (in dB with `db`). It gives `SpectralSlope(center,
  level, slope)`, with the level at the band's centre. A line sampled into `M` bins gives
  `β(1 − 1/M²)`, the staircase effect, which is documented. With `db`, zero bins are an error.
  The vectors are Fraction solutions of the uncentered normal equations, with dB on powers of ten.
  The tests cover sampled lines, level × width = power, mirroring, axis shift, and an exponential
  PSD in dB.
  Python 4536 passed, 2 skipped; .NET 3875 passed; conformance 2320/2320 in both. Version
  2026.11.16.25.
- 2026-11-16: spectral entropy (ADR 0128): `spectral_entropy(frequencies, psd, *, band=None,
  span=None)` (C# `Spectral.SpectralEntropy`) is the differential entropy of the band's step
  density normalized to unit power. It gives `SpectralEntropy(entropy, entropy_bandwidth,
  normalized)`, with the bandwidth `exp(entropy)` in Hz and `normalized` that over the band's
  width. The bandwidth was chosen over `entropy / ln W` because the entropy depends on the axis
  units. The vectors assert hand bandwidths in Fractions and compute the rest as `ln power −
  Σ q ln d`. The tests cover scaling, axis stretch, a tone, and white noise against `exp(γ − 1)`.
  Python 4550 passed, 2 skipped; .NET 3889 passed; conformance 2330/2330 in both. Version
  2026.11.16.26.
- 2026-11-16: spectral flux (ADR 0129): `spectral_flux(frequencies, previous, current, *,
  band=None, span=None, normalize=True, rectify=True)` (C# `Spectral.SpectralFlux`) is the L2
  distance `sqrt(∫ Δ² df)` between two frames' step densities over a band. With `normalize`
  each frame is first scaled to unit band power, and with `rectify` only rises count. The
  vectors assert the squared flux as an exact Fraction. The tests cover symmetry without
  rectifying, rises and falls adding in squares, and level changes when normalized.
  Python 4567 passed, 2 skipped; .NET 3906 passed; conformance 2343/2343 in both. Version
  2026.11.16.27.
- 2026-11-16: spectral decrease (ADR 0130): `spectral_decrease(frequencies, psd, *,
  band=None, span=None)` (C# `Spectral.SpectralDecrease`) weighs each later piece's change in
  density from the band's first piece by its width times `δ/(m_k − m_0)`, over the later
  pieces' power. On uncut bins it is exactly the library form `Σ (P_k − P_0)/k / Σ P_k`, and a
  cut band has a defined meaning. The vectors are exact Fractions with hand values. The tests
  cover scaling, axis stretch and the library form.
  Python 4579 passed, 2 skipped; .NET 3918 passed; conformance 2352/2352 in both. Version
  2026.11.16.28.
- 2026-11-16: spectral variation (ADR 0131): `spectral_variation(frequencies, previous,
  current, *, band=None, span=None)` (C# `Spectral.SpectralVariation`) is `1 − ∫ d₀d₁ df /
  (‖d₀‖ ‖d₁‖)` on two frames' step densities over a band, in [0, 1]. The vectors assert the
  correlation squared as an exact Fraction. The tests cover swapping the frames, scaling, and
  the range on random frames.
  Python 4592 passed, 2 skipped; .NET 3931 passed; conformance 2362/2362 in both. Version
  2026.11.16.29.
- 2026-11-16: spectral irregularity (ADR 0132): `spectral_irregularity(frequencies, psd, *,
  band=None, span=None)` (C# `Spectral.SpectralIrregularity`) gives the squared jumps between
  neighbouring pieces of the step density, each weighted by the two pieces' mean width, over
  the squared norm. On uncut bins this is exactly Jensen's form, and a sliver at a band edge
  counts for little. The vectors are exact Fractions with hand values. The tests cover scaling,
  axis stretch, reversal and Jensen's form.
  Python 4606 passed, 2 skipped; .NET 3945 passed; conformance 2372/2372 in both. Version
  2026.11.16.30.
- 2026-11-16: spectral contrast (ADR 0133): `spectral_contrast(frequencies, psd, *,
  band=None, span=None, fraction=0.2)` (C# `Spectral.SpectralContrast`) sorts the band's pieces
  by density. `peak` is the mean over the top `fraction` of the band's width and `valley` the
  mean over the bottom; a straddling piece counts only for the width needed. It gives
  `SpectralContrast(peak, valley, contrast_db)`, with +∞ for a zero valley. The vectors assert
  the peak and valley exactly in Fractions. The tests cover scaling, the half split's mean, a
  zero valley, and a tone over a floor at 40 dB.
  Python 4622 passed, 2 skipped; .NET 3961 passed; conformance 2384/2384 in both. Version
  2026.11.16.31.
- 2026-11-16: band energy ratio (ADR 0134): `band_energy_ratio(frequencies, psd, split, *,
  band=None, span=None)` (C# `Spectral.BandEnergyRatio`) integrates the band's step density
  below and above `split`, sharing a straddling bin by width. It gives `BandEnergyRatio(low,
  high, ratio, ratio_db)`. The ratio is +∞ for zero `low`, and 0 (−∞ dB) for zero `high`. The
  vectors assert both powers exactly in Fractions. The tests check the sum against
  `channel_power`, mirroring, and both infinite cases.
  Python 4636 passed, 2 skipped; .NET 3975 passed; conformance 2394/2394 in both. Version
  2026.11.16.32.
- 2026-11-16: spectral peaks (ADR 0135): `spectral_peaks(frequencies, psd, *,
  min_prominence=0.0)` (C# `Spectral.SpectralPeaks`) lists each maximal run of equal values with
  both neighbours strictly lower, as `SpectralPeak(index, frequency, height, prominence)` in order
  of frequency. The edge bins are never peaks, a plateau's frequency is its middle, and each base
  stops at the first strictly higher bin. The vectors are worked by hand: nested peaks, odd and
  even plateaus, edges, a shoulder, equal neighbours, thresholds. The tests cover scaling, the
  threshold and two tones in noise. ADRs 0133 and 0134 no longer say ∞ can't be a vector; their
  zero-valley and zero-power cases are vectors now, written `"inf"` and `"-inf"`.
  Python 4661 passed, 2 skipped; .NET 4000 passed; conformance 2412/2412 in both. Version
  2026.11.16.33.
- 2026-11-16: peak interpolation (ADR 0136): `interpolate_peak(frequencies, psd, index, *,
  scale="db")` (C# `Spectral.InterpolatePeak` with `PeakScale`) fits a parabola through the peak
  bin and its neighbours, on the dB scale (exact for a Gaussian) or the linear one (exact for a
  parabola). It gives `PeakEstimate(frequency, height, offset)`, with `|offset| ≤ 1/2`; two equal
  top bins give their middle. The vectors are parabolas and Gaussians at known vertices, worked
  analytically. The tests cover Gaussians shifted across a bin, scaling, and a Hann-windowed
  tone between bins.
  Python 4685 passed, 2 skipped; .NET 4023 passed; conformance 2427/2427 in both. Version
  2026.11.16.34.
- 2026-11-16: find tones (ADR 0137): `find_tones(frequencies, psd, count, *,
  min_prominence=0.0, scale="db")` (C# `Spectral.FindTones`) ranks the `spectral_peaks` by
  prominence, highest first with ties to the lower frequency, and keeps `count`. It refines each
  with `interpolate_peak` into `Tone(index, frequency, height, prominence)`. A peak whose fit is
  undefined (a flat plateau, or a zero bin on the dB scale) keeps its grid values. The fit now
  lives in one helper that both functions use. The vectors are Gaussians sampled on three bins,
  so their vertices are known analytically, plus hand-worked plateaus, a zero neighbour and a
  tie. The tests compare against the two functions it composes, and find two Hann-windowed
  tones in noise.
  Python 4701 passed, 2 skipped; .NET 4038 passed; conformance 2439/2439 in both. Version
  2026.11.16.35.
- 2026-11-16: peak widths (ADR 0138): `peak_widths(frequencies, psd, *, rel_height=0.5,
  min_prominence=0.0)` (C# `Spectral.PeakWidths`) measures each `spectral_peaks` peak where the
  PSD crosses `height − rel_height·prominence`, interpolating linearly between bins. It gives
  `PeakWidth(index, level, left, right, width)`. The vectors are triangles, an asymmetric peak,
  nested peaks and a plateau, with crossings worked by hand in Fractions. The tests cover
  scaling and a zero-padded Hann lobe's half-power width of 1.44 bins.
  Python 4718 passed, 2 skipped; .NET 4055 passed; conformance 2451/2451 in both. Version
  2026.11.16.36.
- 2026-11-16: harmonic series (ADR 0139): `harmonic_series(frequencies, tolerance, *,
  max_order=10)` (C# `Spectral.HarmonicSeries`) tries every `t_i/m` as the fundamental and keeps
  the candidate matching the most tones within `tolerance` Hz, ties to the highest. It refines
  the winner by least squares over its matched tones. It gives `HarmonicSeries(fundamental,
  orders, matched)`, with order 0 for an unmatched tone. The vectors are worked by hand: exact
  and detuned harmonics, a stray tone at two `max_order`s, a missing fundamental. The tests cover
  permuting and scaling the tones, and a clipped sine through `find_tones`.
  Python 4731 passed, 2 skipped; .NET 4068 passed; conformance 2461/2461 in both. Version
  2026.11.16.37.
- 2026-11-16: inharmonicity (ADR 0140): `inharmonicity(frequencies, heights, fundamental,
  orders)` (C# `Spectral.Inharmonicity`) is `(2/f0)·Σ h|t − m·f0| / Σ h` over the tones with
  order at least 1. It takes `harmonic_series` output and `find_tones` heights. It is
  dimensionless: 0 for exact harmonics, 1 for partials half a fundamental away. The vectors are
  worked by hand in Fractions. The tests cover scaling the frequencies and the heights, and a
  stiff-string series that grows with stiffness.
  Python 4746 passed, 2 skipped; .NET 4083 passed; conformance 2473/2473 in both. Version
  2026.11.16.38.
- 2026-11-16: odd-to-even ratio (ADR 0141): `odd_even_ratio(heights, orders)` (C#
  `Spectral.OddEvenRatio`) is the power in odd harmonic orders, with the fundamental counted as
  odd, over the power in even ones. Order 0 is left out. No even power gives `+inf`, and no power
  at all is `invalid_argument`. The vectors are worked by hand in Fractions. The tests cover
  scaling and permuting, and a clipped sine through `find_tones` and `harmonic_series`, which is
  odd only.
  Python 4760 passed, 2 skipped; .NET 4097 passed; conformance 2484/2484 in both. Version
  2026.11.16.39.
- 2026-11-16: tristimulus (ADR 0142): `tristimulus(heights, orders)` (C# `Spectral.Tristimulus`)
  gives the shares of harmonic amplitude, `sqrt` of the power heights, in the fundamental, in
  orders 2–4 and in orders 5 and up. Order 0 is left out. The vectors use perfect-square heights,
  worked in Fractions. The tests cover scaling, the shares summing to 1, and a sawtooth's `1/m`
  amplitudes.
  Python 4772 passed, 2 skipped; .NET 4109 passed; conformance 2493/2493 in both. Version
  2026.11.16.40.
- 2026-11-16: harmonic-to-noise ratio (ADR 0143): `harmonic_to_noise(frequencies, psd,
  fundamental, half_width)` (C# `Spectral.HarmonicToNoise`) sorts whole bins. A bin within
  `half_width` Hz of some `m·f0`, `m ≥ 1`, is harmonic; every other bin, DC included, is noise.
  It gives `HarmonicToNoise(harmonic, noise, ratio, ratio_db)`, with infinities as for the band
  energy ratio. The vectors list the harmonic bins by hand and check them against the rule, with
  the sums worked in Fractions. The tests cover scaling the PSD, and a sine in white noise
  (ratio about 50) as a statistic.
  Python 4786 passed, 2 skipped; .NET 4123 passed; conformance 2505/2505 in both. Version
  2026.11.16.41.
- 2026-11-16: harmonic spectral deviation (ADR 0144): `harmonic_deviation(heights, orders)` (C#
  `Spectral.HarmonicDeviation`) is `Σ|a_m − e_m| / Σ a_m` over orders 1 to the highest. The
  amplitudes are `a_m = sqrt` of each order's summed power, 0 for a missing order, and the
  envelope `e_m` is the mean of the amplitude and its neighbours. The vectors use perfect-square
  powers, worked in Fractions and checked against the definition. The tests cover scaling, and a
  linear fall that deviates only at its two ends.
  Python 4800 passed, 2 skipped; .NET 4137 passed; conformance 2517/2517 in both. Version
  2026.11.16.42.
- 2026-11-16: harmonic centroid and spread (ADR 0145): `harmonic_centroid(frequencies, heights,
  orders)` (C# `Spectral.HarmonicCentroid`) is the mean of the matched tones' measured
  frequencies, weighted by amplitude `sqrt(height)`, with their weighted standard deviation
  about it. Both are in Hz, and order 0 is left out. The vectors use perfect-square heights,
  worked in Fractions and checked against the definition. The tests cover scaling the heights
  and the frequencies.
  Python 4813 passed, 2 skipped; .NET 4150 passed; conformance 2528/2528 in both. Version
  2026.11.16.43.
- 2026-11-16: zero-crossing rate (ADR 0146): `zero_crossing_rate(samples)` (C#
  `Measurements.ZeroCrossingRate`) is the share of adjacent sample pairs whose signs differ. A
  sample is positive when `x >= 0`, so 0 and -0.0 count as positive. Real samples only (Python
  rejects complex). Not framed. The vectors are counted by hand. The tests cover a sine (twice
  per cycle), positive scaling and complex input.
  Python 4827 passed, 2 skipped; .NET 4163 passed; conformance 2539/2539 in both. Version
  2026.11.16.44.
- 2026-11-16: temporal centroid (ADR 0147): `temporal_centroid(samples, sample_rate)` (C#
  `Measurements.TemporalCentroid`, real and complex) is the mean of the sample times `n / fs`,
  weighted by energy `|x|²`, with its weighted standard deviation. Both are in seconds, with
  sample 0 at t = 0. The vectors are worked in Fractions and checked against the definition.
  The tests cover a delay (only the centroid moves) and complex scaling.
  Python 4840 passed, 2 skipped; .NET 4176 passed; conformance 2550/2550 in both. Version
  2026.11.16.45.
- 2026-11-16: autocorrelation (ADR 0148): `autocorrelation(samples, max_lag=None, *,
  scaling="biased")` (C# `Dsp.Autocorrelation`, real and complex, with `CorrelationScaling`).
  It is `r[k] = Σ x[n+k]·conj x[n]` for lags 0 to `max_lag`, NumPy's `correlate` side. It is
  scaled by `1/N` (the default), `1/(N − k)` or not at all, and the mean is kept. The vectors are
  worked in exact (Gaussian) integers. The tests cover a direct two-sided sum (and the conjugate
  symmetry), the energy at lag 0, and a periodic signal peaking at its period.
  Python 4855 passed, 2 skipped; .NET 4191 passed; conformance 2562/2562 in both. Version
  2026.11.16.46.
- 2026-11-16: linear prediction by Levinson-Durbin (ADR 0149): `levinson(r, order)` (C#
  `Dsp.Levinson`, giving `Levinson` for real `r` and `ComplexLevinson` for complex `r`). It
  gives the prediction-error filter `a` (`a[0] = 1`, `e[n] = Σ a[j] x[n−j]`), the reflection
  coefficients and the final error. `r[0]` must be real and positive, and every `|k| < 1`. The
  vectors are checked by exact Gaussian elimination of each order's normal equations, over
  complex Fractions. The tests cover a dense Toeplitz solve, AR(2) recovery, and the error
  equal to the full residual's energy over `N`. The Python autocorrelation now computes lag 0
  from `re² + im²` so it is exactly real.
  Python 4872 passed, 2 skipped; .NET 4207 passed; conformance 2576/2576 in both. Version
  2026.11.16.47.
- 2026-11-16: autocorrelation pitch (ADR 0150): `autocorrelation_pitch(samples, sample_rate,
  min_frequency, max_frequency)` (C# `Measurements.AutocorrelationPitch`). It finds the highest
  biased autocorrelation peak among lags `ceil(fs/max)` to `floor(fs/min)` (ties go to the
  shorter lag). A parabola refines it only at a true local maximum. It returns
  `AutocorrelationPitch(frequency, lag, voicing = r[L]/r[0])`. The vectors are worked from the
  definition in Fractions, with hand values for the symmetric, edge and tie cases. The tests
  cover a period of 36.6 samples recovered to 0.5% and scaling.
  Python 4887 passed, 2 skipped; .NET 4221 passed; conformance 2588/2588 in both. Version
  2026.11.16.48.
- 2026-11-16: real cepstrum (ADR 0151): `real_cepstrum(samples, nfft=None)` (C#
  `Spectral.RealCepstrum`) is `Re IFFT(ln|FFT(x, nfft)|)`, with a natural log and all `nfft`
  values. A zero bin is `invalid_argument`. The vectors come from the series of
  `ln|1 + a e^(−jω)|`, aliased at `nfft` bins and summed in Fractions. They cover a
  minimum-phase pair, its time reverse, a delay, a negative `a` with odd `nfft`, a gain, the
  default `nfft` and an impulse. The tests cover a pulse train peaking at its period, evenness
  and complex rejection.
  Python 4901 passed, 2 skipped; .NET 4234 passed; conformance 2599/2599 in both. Version
  2026.11.16.49.
- 2026-11-16: cepstrum pitch (ADR 0152): `cepstrum_pitch(samples, sample_rate, min_frequency,
  max_frequency, nfft=None)` (C# `Measurements.CepstrumPitch`). It finds the highest real-cepstrum
  peak among the quefrencies `ceil(fs/max)` to `floor(fs/min)`, with `2·hi < nfft`. The peak and
  the parabola follow ADR 0150, through a private helper the two pitch functions now share. It
  returns `CepstrumPitch(frequency, quefrency, strength = c[L])`. The vectors come from the
  Fractions series of an echo `δ + a·δ[n−P]`, aliased at `nfft`. They cover an echo, an
  adjacent two-tap with a moved peak, a rising edge, an impulse tie, and the errors.
  Python 4915 passed, 2 skipped; .NET 4247 passed; conformance 2610/2610 in both. Version
  2026.11.16.50.
- 2026-11-16: minimum phase from the cepstrum (ADR 0153): `minimum_phase(samples, nfft=None)`
  (C# `Spectral.MinimumPhase`) folds the real cepstrum and returns `Re IFFT(exp(FFT(ĉ)))`, all
  `nfft` values. The fold keeps `c[0]` and the even-`M` middle, and doubles `1 … ⌈M/2⌉−1`. The
  default `nfft` is the smallest power of two `≥ max(64, 8N)`, because the cepstrum aliases.
  The vectors are analytic: zeros outside the circle reflect to `1/z` with gain `|z|`, multiplied
  out in Fractions, with the aliasing bound checked. The tests cover the magnitude being kept,
  the partial energies, and (in Python) the zeros lying inside.
  Python 4930 passed, 2 skipped; .NET 4260 passed; conformance 2621/2621 in both. Version
  2026.11.16.51.
- 2026-11-16: mel scale (ADR 0154): `hz_to_mel(hz, *, scale="htk")` and `mel_to_hz` in `units`
  (C# `Units.HzToMel`, `Units.MelToHz`, `MelScale { Htk, Slaney }`), elementwise in Python. HTK
  is `2595·log10(1 + f/700)`. Slaney is linear at 200/3 Hz per mel to 1 kHz, then 27 mel per
  factor of 6.4. Values are finite and `≥ 0`. The vectors are exact points (`6300 ↦ 2595`,
  `6400 ↦ 42` Slaney) and 50-digit `decimal` values, both ways. The tests cover the round trip,
  monotonicity, and arrays.
  Python 4962 passed, 2 skipped; .NET 4288 passed; conformance 2647/2647 in both. Version
  2026.11.16.52.
- 2026-11-16: mel filterbank (ADR 0155): `mel_filterbank(n_filters, nfft, sample_rate,
  min_frequency=0.0, max_frequency=None, *, scale="htk", area_normalized=False)` (C#
  `Spectral.MelFilterbank`, `double[][]`). It builds triangles on `n_filters + 2` edges equally
  spaced in mel, evaluated at the bin frequencies `k·fs/nfft`, with optional Slaney area
  normalization. All-zero rows are allowed. The vectors are worked in 50-digit `decimal`, with
  hand rows on the linear part of the Slaney scale (edges every 200 Hz). The tests cover
  adjacent filters summing to 1 and unit area.
  Python 4981 passed, 2 skipped; .NET 4306 passed; conformance 2662/2662 in both. Version
  2026.11.16.53.
- 2026-11-16: DCT-II (ADR 0156): `dct(samples, *, orthonormal=True)` and `idct(coefficients, *,
  orthonormal=True)` (C# `Spectral.Dct`, `Spectral.Idct`). Orthonormal by default, or `2Σ` as
  SciPy's default; `idct` is always the exact inverse. Computed directly from one cosine table
  indexed `k(2n+1) mod 4N`, so both languages use the same cosines. The vectors use exact
  cosines for `N = 1, 2, 4` in 50-digit `decimal`; the tests cover round trips, orthogonality and
  energy.
  Python 5020 passed, 2 skipped; .NET 4339 passed; conformance 2687/2687 in both. Version
  2026.11.16.54.
- 2026-11-16: MFCC (ADR 0157): `mfcc(power_spectrum, filterbank, n_coefficients, *,
  floor=1e-10)` (C# `Spectral.Mfcc`). It takes one frame and any filterbank: `ln(max(W @ P,
  floor))`, then the orthonormal `dct`, keeping the first `n_coefficients` with `c_0`. There is
  no liftering. The vectors use exact cosines for `N = 2, 3, 4` and logs in 50-digit
  `decimal`. The tests check that scaling the power moves only `c_0`, by `√N·ln a`.
  Python 5038 passed, 2 skipped; .NET 4357 passed; conformance 2703/2703 in both. Version
  2026.11.16.55.
- 2026-11-16: delta coefficients (ADR 0158): `delta(frames, width=2)` (C# `Spectral.Delta`,
  `double[][]`). It uses the HTK regression `Σ n (c_{t+n} − c_{t−n}) / (2 Σ n²)` per column,
  with indices clamped to the first and last frames, so the output has `T` rows. The vectors
  are exact fractions. A ragged-frames case is a unit test in both languages, not a vector,
  because the Python vector decoder can't build a ragged array.
  Python 5052 passed, 2 skipped; .NET 4371 passed; conformance 2712/2712 in both. Version
  2026.11.16.56.
- 2026-11-16: cepstral liftering (ADR 0159): `cepstral_lifter(coefficients, length=22)` (C#
  `Spectral.CepstralLifter`), the HTK sinusoidal lifter `(1 + (L/2)·sin(π n/L))·c_n` on one
  frame. `L ≥ 1`, with no inverse, since the weight can be 0 past `n = L`. The vectors use exact
  sines of 15° steps for `L = 12`, plus `L = 1`, `2` and the default 22.
  Python 5063 passed, 2 skipped; .NET 4381 passed; conformance 2721/2721 in both. Version
  2026.11.16.57.
- 2026-11-16: ERB scale (ADR 0160): `hz_to_erb_rate`, `erb_rate_to_hz` and `erb_bandwidth` in
  `units` (C# `Units.HzToErbRate`, `ErbRateToHz`, `ErbBandwidth`). They use the published
  Glasberg & Moore constants: `24.7·(4.37 f/1000 + 1)` and `21.4·log10(4.37 f/1000 + 1)`. A
  first draft of the ADR said the rounding was 0.14 %; the slope test showed `≈ 0.32 %`
  (`21.4·24.7·4.37/(1000 ln 10) ≈ 1.0032`), and the ADR was corrected before it was committed.
  Python 5087 passed, 2 skipped; .NET 4410 passed; conformance 2743/2743 in both. Version
  2026.11.16.58.
- 2026-11-16: gammatone (ADR 0161): `gammatone(center_frequency, sample_rate, length, *, order=4,
  bandwidth_factor=1.019)` in `dsp` (C# `Dsp.Gammatone`). It gives sampled taps `t^(N−1)·exp(−2π
  b ERB t)·cos(2π f_c t)`, scaled to exactly unit gain at `f_c`. A zero response, such as one
  tap of order ≥ 2, is an error. The vectors use the closed form in 60-digit `decimal`, with π
  from Machin's formula and Taylor cos and sin. The tests check the order-4 −3 dB width
  `2√(2^(1/4) − 1)·b·ERB` to 2 %.
  Python 5102 passed, 2 skipped; .NET 4424 passed; conformance 2756/2756 in both. Version
  2026.11.16.59.
- 2026-11-16: ERB-spaced frequencies (ADR 0162): `erb_space(min_frequency, max_frequency,
  n_frequencies)` in `units` (C# `Units.ErbSpace`). It gives equal ERB-rate steps, ascending,
  with the endpoints returned exactly. `n = 1` gives `[min]`. The vectors are in 50-digit
  `decimal`, with a point placed at `E = 21.4` by construction.
  Python 5113 passed, 2 skipped; .NET 4435 passed; conformance 2766/2766 in both. Version
  2026.11.16.60.
- 2026-11-16: Bark scale (ADR 0163): `hz_to_bark` and `bark_to_hz` in `units` (C#
  `Units.HzToBark`, `Units.BarkToHz`), after Traunmüller (1990) with both end corrections always
  applied. The inverse is closed form by branch and clamped at 0. Its domain runs from
  `hz_to_bark(0)` to the limit 27.6396. The vectors are exact in `fractions`, with points on
  both sides of each branch edge.
  Python 5138 passed, 2 skipped; .NET 4460 passed; conformance 2788/2788 in both. Version
  2026.11.16.61.
- 2026-11-16: frequency weightings (ADR 0164): `a_weighting` and `c_weighting` in `units` (C#
  `Units.AWeighting`, `Units.CWeighting`), the IEC 61672-1 curves in dB from the four pole
  frequencies. Each is normalized by its own computed value at 1 kHz, so it is exactly 0 there.
  The result is `−inf` at 0 Hz. The code works in logs with `hypot`, so large frequencies do
  not overflow. The vectors are in 50-digit `decimal`. The generator asserts the standard's
  rounded `A1000 = −2.000` and `C1000 = −0.062`, and its 0.1 dB nominal table at 14 base-10
  frequencies.
  Python 5163 passed, 2 skipped; .NET 4487 passed; conformance 2810/2810 in both. Version
  2026.11.16.62.
- 2026-11-16: weighting filters (ADR 0165): `a_weighting_sos(sample_rate)` and
  `c_weighting_sos(sample_rate)` in `dsp` (C# `Dsp.AWeightingSos`, `Dsp.CWeightingSos`). Each
  section is the product of two bilinear-transformed first-order factors, without prewarping.
  The first section is scaled so the gain at 1 kHz is exactly 1, from the analog magnitude at
  `2fs·tan(π·1000/fs)`. `fs > 2000`. The vectors are in 60-digit `decimal`. The tests check
  the exact bilinear identity: the response in dB at `f` equals the ADR 0164 curve at
  `(fs/π)·tan(πf/fs)`, relative to 1 kHz, to 1e-9.
  Python 5185 passed, 2 skipped; .NET 4509 passed; conformance 2826/2826 in both. Version
  2026.11.16.63.
- 2026-11-16: time weighting (ADR 0166): `time_weighting(samples, sample_rate, time_constant)`
  in `measurements` (C# `Measurements.TimeWeighting`, real and complex). It is the exponential
  average `y[n] = α y[n−1] + (1 − α)|x[n]|²`, with `α = exp(−1/(τ fs))` and `1 − α` from
  `expm1`. It starts from 0 and gives one power per sample; the caller takes dB. `L_eq` is the
  existing `power_stats(...).mean_power`. The vectors come from the closed-form sum in 50-digit
  `decimal`, including a unit step at `τ·fs = 1`, which gives `1 − e^(−(n+1))`. The C#
  `Measurements` class is now `partial`.
  Python 5199 passed, 2 skipped; .NET 4523 passed; conformance 2838/2838 in both. Version
  2026.11.16.64.
- 2026-11-16: fractional-octave bands (ADR 0167): `octave_bands(fraction, min_frequency,
  max_frequency)` in `units` (C# `Units.OctaveBands`). It gives the IEC 61260-1 base-10 exact
  mid-band frequencies, for odd and even `b`, as rows `[lower, center, upper]`, for every band
  whose center lies in the range. An empty range gives 0 rows. The vectors use powers of
  `10^(3/10)` in 50-digit `decimal`. The generator asserts that the octave and third-octave
  centers lie within 1.5 % of the standard's nominal names.
  Python 5211 passed, 2 skipped; .NET 4535 passed; conformance 2848/2848 in both. Version
  2026.11.16.65.
- 2026-11-16: octave-band levels (ADR 0168): `octave_band_levels(samples, sample_rate, fraction,
  min_frequency, max_frequency, *, order=3)` in `measurements` (C# `Measurements.OctaveBandLevels`,
  real and complex). It gives one mean power per band of `octave_bands`. Each band runs
  `butterworth_bandpass(order, lower, upper, fs)` from rest over the whole input, transient
  included. A band whose upper edge reaches Nyquist is `invalid_argument`. The vectors come from
  an independent float design (the analog band poles through the bilinear transform), run as a
  plain-Python direct-form-I cascade, at relative `1e-9`. The tests check a tone at a band center
  and the white-noise power sum.
  Python 5224 passed, 2 skipped; .NET 4547 passed; conformance 2859/2859 in both. Version
  2026.11.16.66.
- 2026-11-16: exceedance levels (ADR 0169): `exceedance_levels(powers, percents)` in
  `measurements` (C# `Measurements.ExceedanceLevels`). `L_N` is the `1 − N/100` quantile of the
  powers by linear interpolation between order statistics (Hyndman–Fan type 7, NumPy's default),
  in power. `L_0` is the maximum and `L_100` the minimum. The vectors are hand-sorted series in
  exact fractions. A Python test checks the result against `np.quantile`.
  Python 5240 passed, 2 skipped; .NET 4562 passed; conformance 2873/2873 in both. Version
  2026.11.16.67.
- 2026-11-16: short Leq series and sound exposure (ADR 0170): `block_leq(samples, sample_rate,
  duration)` and `sound_exposure(samples, sample_rate)` in `measurements` (C#
  `Measurements.BlockLeq`, `Measurements.SoundExposure`, real and complex). `block_leq` gives
  the mean `|x|²` over blocks of `⌊duration·fs + 1/2⌋` samples, dropping a partial last block.
  `sound_exposure` gives `Σ|x|²/fs`. The vectors are exact hand sums in fractions.
  Python 5259 passed, 2 skipped; .NET 4580 passed; conformance 2890/2890 in both. Version
  2026.11.16.68.
- 2026-11-16: reverberation time (ADR 0171): `schroeder_decay(impulse_response)` and
  `reverberation_time(impulse_response, sample_rate, *, start_db=-5.0, stop_db=-25.0)` in
  `measurements` (C# `Measurements.SchroederDecay`, `Measurements.ReverberationTime`, real and
  complex). The first is the backward-integrated decay in dB. The second fits an ordinary
  least-squares line to the samples between the first crossings of the two levels and returns
  `T = −60/m`. A decay that never reaches `stop_db` is `invalid_argument`. The vectors come from
  the exact geometric tails of `r^n` decays, and their cross terms for two slopes, in 50-digit
  `decimal`. Long decays are checked against `60/(−20 log10 r·fs)`.
  Python 5278 passed, 2 skipped; .NET 4598 passed; conformance 2907/2907 in both. Version
  2026.11.16.69.
- 2026-11-16: clarity and definition (ADR 0172): `clarity(impulse_response, sample_rate, *,
  time=0.08)` and `definition(impulse_response, sample_rate, *, time=0.05)` in `measurements`
  (C# `Measurements.Clarity`, `Measurements.Definition`, real and complex). The response starts
  at index 0. The boundary is `N = ⌊time·fs + 1/2⌋`, and sample `N` counts as late. With no late
  energy, clarity is `+inf`; with no early energy, `−inf`. The vectors are exact hand sums and
  the geometric sums of `r^n` decays in 50-digit `decimal`.
  Python 5298 passed, 2 skipped; .NET 4617 passed; conformance 2925/2925 in both. Version
  2026.11.16.70.
- 2026-11-16: centre time (ADR 0173): `centre_time(impulse_response, sample_rate)` in
  `measurements` (C# `Measurements.CentreTime`, real and complex). It is the energy centroid
  `Σ (n/fs)|h|²/Σ|h|²` from index 0. The early decay time needs no new function: it is
  `reverberation_time(h, fs, start_db=0, stop_db=-10)`, and the tests pin it to
  `60/(−20 log10 r·fs)`. The vectors are exact hand sums, plus the closed-form geometric moments
  in 50-digit `decimal`, checked against the direct sums.
  Python 5311 passed, 2 skipped; .NET 4630 passed; conformance 2936/2936 in both. Version
  2026.11.16.71.
- 2026-11-16: interaural cross-correlation (ADR 0174): `iacc(left, right, sample_rate, *,
  max_lag=0.001)` in `measurements` (C# `Measurements.Iacc`). It is
  `max |Σ l[n]r[n+τ]|/√(E_l E_r)` over integer lags `|τ| ≤ ⌊max_lag·fs + 1/2⌋`, clipped to the
  length, over the whole real responses, and returns the value only. The windowed forms
  (`IACC_E`, `IACC_L`) are the caller's slices. The vectors are exact hand sums in fractions:
  - delayed and inverted copies give 1;
  - impulses that don't overlap give 0;
  - one case tests the rounding of the lag range.

  Python 5328 passed, 2 skipped; .NET 4646 passed; conformance 2951/2951 in both. Version
  2026.11.16.72.
- 2026-11-16: lateral energy fraction (ADR 0175): `lateral_fraction(omni, figure_eight,
  sample_rate, *, start=0.005, stop=0.08)` in `measurements` (C# `Measurements.LateralFraction`).
  - The formula is `Σ_{N_a ≤ n < N_b} h_8² / Σ_{n < N_b} h_o²`, with `N = ⌊t·fs + 1/2⌋`.
  - Both sums are clipped to the length.
  - The result is not clamped, so it can exceed 1.

  The vectors are exact hand sums and geometric window sums in 50-digit `decimal`.
  Python 5345 passed, 2 skipped; .NET 4663 passed; conformance 2966/2966 in both. Version
  2026.11.16.73.
- 2026-11-16: modulation transfer function (ADR 0176): `modulation_transfer(impulse_response,
  sample_rate, frequencies)` in `measurements` (C# `Measurements.ModulationTransfer`, real and
  complex). It is Schroeder's `|Σ |h|² e^{−j2πF n/fs}|/Σ |h|²` from index 0, one value per
  frequency. The vectors use the geometric closed form evaluated with `cmath`, plus exact hand
  pairs. A test checks `1/√(1 + (2πF T/(6 ln 10))²)` at 0.1 %. The textbook 13.8 is 6 ln 10
  rounded, and that rounding alone gave a 0.1 % miss.
  Python 5359 passed, 2 skipped; .NET 4677 passed; conformance 2979/2979 in both. Version
  2026.11.16.74.
- 2026-11-16: speech transmission index (ADR 0177): `speech_transmission_index(mtf)` in
  `measurements` (C# `Measurements.SpeechTransmissionIndex`). The input is a 7-band MTF matrix of
  any column count (14 for the full method, 2 for STIPA).
  - Each `m` becomes `SNR = 10 log10(m/(1 − m))`, clipped to ±15 dB, then `TI = (SNR + 15)/30`.
  - The TIs are averaged over each band.
  - The bands are combined with the IEC 60268-16:2020 male weights. The weights were checked
    against two independent published restatements of that edition.

  No level, masking or threshold corrections are applied. `Σα − Σβ = 1`, so a uniform MTF gives
  its TI. The vectors are worked in 50-digit `decimal`. The Python vector loader can't decode a
  ragged matrix, so the unequal-rows case is a unit test in both languages.
  Python 5374 passed, 2 skipped; .NET 4691 passed; conformance 2991/2991 in both. Version
  2026.11.16.75.
- 2026-11-16: sound strength (ADR 0178): `sound_strength(impulse_response, reference)` in
  `measurements` (C# `Measurements.SoundStrength`, real and complex). It is
  `G = 10 log10(Σ|h|²/Σ|h_ref|²)` against the free-field response at 10 m.
  - It takes no sample rate, and the two lengths may differ.
  - G80 and G_late are the caller's slices.
  - A silent response gives `−inf`, and a silent reference is invalid.

  The vectors are exact hand sums.
  Python 5386 passed, 2 skipped; .NET 4704 passed; conformance 3002/3002 in both. Version
  2026.11.16.76.
- 2026-11-16: stage support (ADR 0179): `stage_support(impulse_response, sample_rate, *,
  late=False)` in `measurements` (C# `Measurements.StageSupport`, real and complex). It is ISO
  3382-1 Annex C, `ST_early` and `ST_late` against the direct 0–10 ms.
  - The windows are half-open, with bounds `⌊t·fs + 1/2⌋`, clipped to the length.
  - A silent window gives `−inf`.
  - A silent direct window, or `fs < 50`, is invalid.

  The vectors are hand sums at 100 Hz and geometric window sums at 1 kHz.
  Python 5398 passed, 2 skipped; .NET 4716 passed; conformance 3013/3013 in both. Version
  2026.11.16.77.
- 2026-11-16: bass and treble ratio (ADR 0180): `bass_ratio(times)` and `treble_ratio(times)` in
  `measurements` (C# `Measurements.BassRatio`, `Measurements.TrebleRatio`).
  - Each takes six octave-band reverberation times, 125 Hz to 4 kHz, all finite and positive.
  - `BR = (T125 + T250)/(T500 + T1000)` and `TR = (T2000 + T4000)/(T500 + T1000)`.

  The vectors are exact fractions.
  Python 5418 passed, 2 skipped; .NET 4735 passed; conformance 3031/3031 in both. Version
  2026.11.16.78.
- 2026-11-16: early decay time (ADR 0181): `early_decay_time(impulse_response, sample_rate)` in
  `measurements` (C# `Measurements.EarlyDecayTime`, real and complex). It is exactly
  `reverberation_time` with `start_db=0, stop_db=-10`.

  The vectors use the exact geometric Schroeder tails, including a two-slope decay.
  Python 5429 passed, 2 skipped; .NET 4746 passed; conformance 3041/3041 in both. Version
  2026.11.16.79.
- 2026-11-16: decay curvature (ADR 0182): `decay_curvature(impulse_response, sample_rate)` in
  `measurements` (C# `Measurements.DecayCurvature`, real and complex). It is ISO 3382-2 Annex B,
  `C = 100·(T30/T20 − 1)` percent, from two `reverberation_time` fits with the same errors.

  The vectors use the exact geometric tails: about 0 for a single exponential, and positive for
  two slopes.
  Python 5437 passed, 2 skipped; .NET 4754 passed; conformance 3048/3048 in both. Version
  2026.11.16.80.
- 2026-11-16: noise-compensated decay (ADR 0183): `noise_compensated_decay(impulse_response, *,
  tail=0.1)` in `measurements` (C# `Measurements.NoiseCompensatedDecay`, real and complex). It
  is ISO 3382-1 §5.3.3 b.
  - The noise power `ν` is the mean `|h|²` of the last `⌊tail·N + 1/2⌋` samples.
  - `E[n] = Σ (|h|² − ν)` runs up to the noise window, so the result has `N − M` values.
  - `E ≤ 0` gives `−inf`.

  The vectors are exact rational sums of the stored samples.
  Python 5450 passed, 2 skipped; .NET 4766 passed; conformance 3059/3059 in both. Version
  2026.11.16.81.
- 2026-11-16: decay time from a curve (ADR 0184): `decay_time(decay, sample_rate, *, start_db=-5,
  stop_db=-25)` in `measurements` (C# `Measurements.DecayTime`). It is the ADR 0171 fit on a
  supplied dB curve, such as a noise-compensated decay.
  - `−inf` is allowed in the curve; NaN and `+inf` are not.
  - Python's `reverberation_time` now goes through it.

  The vectors are exact least-squares slopes in fractions.
  Python 5467 passed, 2 skipped; .NET 4782 passed; conformance 3074/3074 in both. Version
  2026.11.16.82.
- 2026-11-16: analytic signal (ADR 0185): `analytic_signal(samples)` in `spectral` (C#
  `Spectral.AnalyticSignal`, in a new `AnalyticSignal.cs`; `Spectral` is now partial).
  - It computes `ifft(fft(x)·W)` with Marple's weights: 1 at DC and at `N/2`, 2 for the positive
    bins and 0 for the negative bins.
  - The input must be real; complex input is invalid.

  The vectors are the closed forms `cos → e^{jθ}` and `sin → −j e^{jθ}` at bin frequencies, plus
  hand DFT sums of impulses.
  Python 5484 passed, 2 skipped; .NET 4793 passed; conformance 3084/3084 in both. Version
  2026.11.16.83.
- 2026-11-16: energy-time curve (ADR 0186): `energy_time_curve(impulse_response)` in
  `measurements` (C# `Measurements.EnergyTimeCurve`, in a new `EnergyTimeCurve.cs`).
  - It is `10·log10(|z|²/max|z|²)`, where `z` is the analytic signal.
  - The peak is 0 dB, and a zero envelope gives `−inf`.

  The vectors are hand impulse sums, an AM tone at bin frequencies and a constant.
  Python 5494 passed, 2 skipped; .NET 4802 passed; conformance 3092/3092 in both. Version
  2026.11.16.84.
- 2026-11-16: instantaneous frequency (ADR 0187): `instantaneous_frequency(samples,
  sample_rate)` in `spectral` (C# `Spectral.InstantaneousFrequency`).
  - It computes `fs/(2π)·arg(z[n+1]·conj z[n])` from the analytic signal.
  - It returns `N − 1` values in Hz, with no unwrapping.

  The vectors are closed-form analytic signals at bin frequencies: single tones, DC plus a tone,
  and two tones.
  Python 5506 passed, 2 skipped; .NET 4813 passed; conformance 3102/3102 in both. Version
  2026.11.16.85.
- 2026-11-16: Teager-Kaiser energy (ADR 0188): `teager_energy(samples)` in `measurements` (C#
  `Measurements.TeagerEnergy`, in a new `TeagerEnergy.cs`).
  - It computes `|x[n]|² − Re(x[n−1]·conj x[n+1])`.
  - It returns `N − 2` values, with no padding.
  - It takes real and complex input.

  The vectors come from trigonometric identities and hand sums.
  Python 5516 passed, 2 skipped; .NET 4823 passed; conformance 3111/3111 in both. Version
  2026.11.16.86.
- 2026-11-16: energy separation (ADR 0189): `energy_separation(samples, sample_rate)` in
  `measurements` (C# `Measurements.EnergySeparation`, with the `EnergySeparation` record).
  - It is DESA-2 on the Teager energies of `x` and of `x[n+1] − x[n−1]`.
  - The arccos argument is clamped to `[−1, 1]`, so frequencies lie in `[0, fs/4]`.
  - Where an energy is not positive, both values are NaN.

  The vectors come from the cosine identity and five-sample hand sums.
  Python 5528 passed, 2 skipped; .NET 4834 passed; conformance 3121/3121 in both. Version
  2026.11.16.87.
- 2026-11-16: cross-correlation (ADR 0190): `cross_correlation(x, y)` in `dsp` (C#
  `Dsp.CrossCorrelation`, in a new `CrossCorrelation.cs`).
  - It computes `r[k] = Σ x[n+k]·conj y[n]` for `k = −(M−1) … N−1`, with lag 0 at index `M − 1`.
  - It is unscaled, and matches NumPy's `correlate(x, y, "full")`.

  The vectors are hand sums, each checked against a direct loop.
  Python 5539 passed, 2 skipped; .NET 4844 passed; conformance 3130/3130 in both. Version
  2026.11.16.88.
- 2026-11-16: GCC-PHAT delay (ADR 0191): `gcc_phat(x, y, sample_rate, *, max_delay=None)` in
  `measurements` (C# `Measurements.GccPhat`, in a new `GccPhat.cs`), returning `GccPhat(delay,
  lag, peak)`.
  - Both inputs are zero-padded to `N + M − 1`, so the correlation does not wrap.
  - The weighting is `W = G/|G|`, with 0 where `G = 0`.
  - The lag sign matches `cross_correlation`.
  - A tie goes to the smallest lag. The parabolic refinement is used only inside the searched
    range.

  The vectors are delayed impulses, which give an exact unit peak, plus a zero-bin tie.
  Python 5555 passed, 2 skipped; .NET 4858 passed; conformance 3143/3143 in both. Version
  2026.11.16.89.
- 2026-11-16: magnitude-squared coherence (ADR 0192): `coherence(x, y, sample_rate, ...)` in
  `spectral` (C# `Spectral.Coherence`, in a new `Coherence.cs`), returning `Coherence(frequencies,
  values, num_segments)`.
  - It uses the `welch_psd` segments and arguments: `min(1, |Σ X·conj Y|²/(Σ|X|²·Σ|Y|²))` on
    one-sided bins.
  - It is NaN where an auto-spectrum is 0.
  - The Welch segment helper now also returns each segment's complex spectrum, in both languages.

  The vectors are hand-worked short segments, each checked against a direct DFT.
  Python 5567 passed, 2 skipped; .NET 4869 passed; conformance 3153/3153 in both. Version
  2026.11.16.90.
- 2026-11-16: transfer-function estimate H1 (ADR 0193): `transfer_function(x, y, sample_rate,
  ...)` in `spectral` (C# `Spectral.TransferFunction`), returning `TransferFunction(frequencies,
  response, num_segments)`.
  - It computes `H = Σ conj X·Y / Σ|X|²` over the `coherence` segments, giving a complex NaN
    where the input has no power.
  - `coherence` and `transfer_function` now share one cross-segment helper in each language.

  The vectors are hand DFTs, each checked against a direct DFT.
  Python 5576 passed, 2 skipped; .NET 4878 passed; conformance 3161/3161 in both. Version
  2026.11.16.91.
- 2026-11-16: cross-spectral density (ADR 0194): `cross_spectral_density(x, y, sample_rate, ...)`
  in `spectral` (C# `Spectral.CrossSpectralDensity`), returning `CrossSpectralDensity(frequencies,
  csd, num_segments)`.
  - It computes `Pxy = d·Σ conj X·Y/(K·fs·Σw²)` over the `coherence` segments, with the
    `welch_psd` doubling.
  - For `y = x` it is `welch_psd`, and `Pxy/Pxx` is H1.
  - Real input only.

  The vectors are hand DFTs, each checked against a direct DFT.
  Python 5585 passed, 2 skipped; .NET 4886 passed; conformance 3168/3168 in both. Version
  2026.11.16.92.
- 2026-11-16: transfer-function estimate H2 (ADR 0195): `transfer_function_h2(x, y, sample_rate,
  ...)` in `spectral` (C# `Spectral.TransferFunctionH2`), returning the `TransferFunction`
  result.
  - It computes `H2 = Σ|Y|²/Σ conj Y·X` over the H1 segments, giving a complex NaN where the
    cross-spectrum is 0.
  - `H1/H2` is the coherence, and a unit test checks this.

  The vectors include a case where segments disagree: H1 = 1/3 and H2 = 3.
  Python 5594 passed, 2 skipped; .NET 4895 passed; conformance 3176/3176 in both. Version
  2026.11.16.93.
- 2026-11-16: two-sided cross-spectral density for complex input (ADR 0196).
  - `cross_spectral_density` takes `one_sided`, as `welch_psd` does. Complex `x` or `y` (or
    `one_sided=False`) gives the undoubled `Σ conj X·Y/(K·fs·Σw²)` over all bins, in
    `fftshift` order.
  - C# has a `Complex` overload, and the real overload gains `oneSided`.
  - For `y = x` complex, the result equals the complex `welch_psd`.

  There are 4 new hand-DFT vectors and 1 error vector.
  Python 5601 passed, 2 skipped; .NET 4901 passed; conformance 3181/3181 in both. Version
  2026.11.16.94.
- 2026-11-16: complex input for coherence, H1 and H2 (ADR 0197).
  - Complex `x` or `y` gives all `M` bins in `fftshift` order, with the rules unchanged.
  - C# has `Complex` overloads.
  - The four cross-spectral functions now share one helper per language, and it handles both
    bin layouts.

  The new suite `complex_cross_spectra` has hand DFTs of length-2 complex segments.
  Python 5615 passed, 2 skipped; .NET 4914 passed; conformance 3193/3193 in both. Version
  2026.11.16.95.
- 2026-11-16: coherent output power (ADR 0198): `coherent_output_power(x, y, sample_rate,
  ...)` in `spectral` (C# `Spectral.CoherentOutputPower`, with real and complex overloads).
  - It splits `welch_psd(y)` into `γ²·Pyy` and the rest, which sum exactly to `Pyy`.
  - There are no NaN bins: `γ²` is taken as 0 where an auto-spectrum is 0.
  - A unit test recovers the noise PSD.

  Python 5625 passed, 2 skipped; .NET 4924 passed; conformance 3202/3202 in both. Version
  2026.11.16.96.
- 2026-11-16: coherence significance threshold (ADR 0199): `coherence_threshold(num_segments,
  alpha=0.05)` in `spectral` (C# `Spectral.CoherenceThreshold`).
  - It computes `1 − alpha^(1/(K−1))`.
  - Overlap is not corrected for; the docs say so.
  - A Python test checks the false-alarm rate on independent noise.

  Python 5636 passed, 2 skipped; .NET 4935 passed; conformance 3212/3212 in both. Version
  2026.11.16.97.
- 2026-11-16: Welch equivalent degrees of freedom (ADR 0200): `welch_dof(nperseg, noverlap,
  num_segments, *, window="hann", beta=None)` in `spectral` (C# `Spectral.WelchDof`).
  - It computes Welch's `2K / (1 + 2 Σ (1 − l/K)·ρ(l)²)` from the window's overlap
    correlation.
  - The hand vectors use exact fractions; periodic Hann at 50 % gives `ρ(1) = 1/6`.

  Lesson: a length-1 window is `[1]` in both languages, not the formula's `[0]`.
  Python 5647 passed, 2 skipped; .NET 4946 passed; conformance 3222/3222 in both. Version
  2026.11.16.98.
- 2026-11-16: PSD confidence interval (ADR 0201): `psd_confidence_interval(psd, dof,
  confidence=0.95)` in `spectral` (C# `Spectral.PsdConfidenceInterval`).
  - The limits are `ν·P/q_ν((1±c)/2)`.
  - The chi-squared quantile is private. It uses the regularized incomplete gamma (a series, or
    a Lentz continued fraction), inverted by safeguarded Newton steps.
  - C# gets a Stirling log-gamma.
  - The vectors' quantiles come from bisection on closed-form CDFs.

  Lesson: at large `ν` the CDF is steep, so a round-trip test must turn the CDF residual into a
  relative error in the quantile.
  Python 5661 passed, 2 skipped; .NET 4960 passed; conformance 3234/3234 in both. Version
  2026.11.16.99.
- 2026-11-17: Coherence confidence interval (ADR 0202): `coherence_confidence_interval(coherence,
  num_segments, confidence=0.95)` in `spectral` (C# `Spectral.CoherenceConfidenceInterval`).
  - It uses the Fisher transform `tanh(atanh γ ∓ z/√(2K − 2))²`, with the lower limit clipped at
    0.
  - `z = √q₁(c)` comes from the ADR 0201 chi-squared quantile, so no inverse-normal routine was
    added.
  - The vectors use stdlib `NormalDist`.
  Python 5672 passed, 2 skipped; .NET 4971 passed; conformance 3244/3244 in both. Version
  2026.11.17.0.
- 2026-11-17: Yule-Walker AR PSD (ADR 0203): `yule_walker_psd(samples, sample_rate, order, *,
  nfft=None, one_sided=None)` in `spectral` (C# `Spectral.YuleWalkerPsd`, with real and complex
  overloads).
  - The biased autocorrelation is solved by Levinson-Durbin, giving `σ²/(fs·|A_k|²)` folded as
    Welch, so the area under the density equals the record's mean power.
  - The vectors solve the normal equations by Cramer's rule and evaluate `|A|²` with `cmath`.
  Python 5687 passed, 2 skipped; .NET 4985 passed; conformance 3257/3257 in both. Version
  2026.11.17.1.
- 2026-11-17: Burg AR PSD (ADR 0204): `burg_psd(samples, sample_rate, order, *, nfft=None,
  one_sided=None)` in `spectral` (C# `Spectral.BurgPsd`, with real and complex overloads).
  - The reflection coefficients come from the forward and backward prediction errors,
    `k = −2 Σ F·B*/Σ(|F|² + |B|²)`, with Levinson's step on the filter and `σ²(1 − |k|²)`.
  - `|k| ≥ 1` or a zero error energy is `invalid_argument`.
  - The vectors use a stdlib error recursion, pinned to the exact fractions of `x = [1, 2, 3]`
    and to the order-1 closed form.
  Python 5702 passed, 2 skipped; .NET 4999 passed; conformance 3270/3270 in both. Version
  2026.11.17.2.
- 2026-11-17: Burg AR fit (ADR 0205): `burg(samples, order)` in `dsp` (C# `Dsp.Burg`, real and
  complex), returning `Levinson(coefficients, reflection, error)`.
  - `burg_psd` now calls it, so the recursion has one copy in each language.
  - The vectors are pinned to the exact fractions of `x = [1, 2, 3]` and to the order-1 closed form,
    real and complex.
  Python 5715 passed, 2 skipped; .NET 5010 passed; conformance 3280/3280 in both. Version
  2026.11.17.3.
- 2026-11-17: AR order selection (ADR 0206): `ar_order_selection(samples, max_order)` in `dsp`
  (C# `Dsp.ArOrderSelection`, real and complex), returning
  `ArOrderSelection(errors, fpe, aic, fpe_order, aic_order)`.
  - It computes the Burg errors `σ²_0 … σ²_P`, Akaike's
    `FPE_p = σ²_p (N + p + 1)/(N − p − 1)` and `AIC_p = N ln σ²_p + 2p`, and the order that
    minimizes each, the lowest on a tie.
  - The vectors are exact for `x = [1, 2, 3]` and for an impulse (every `k = 0`, so order 0 wins).
    The rest come from a stdlib recursion.
  Python 5726 passed, 2 skipped; .NET 5020 passed; conformance 3289/3289 in both. Version
  2026.11.17.4.
- 2026-11-17: LPC cepstrum (ADR 0207): `lpc_cepstrum(coefficients, error, num_coefficients)` in
  `dsp` (C# `Dsp.LpcCepstrum`, real and complex).
  - It returns the series of `ln(σ/A(z))` by the standard recursion, with `c_0 = ½ ln error`.
  - The vectors choose the roots of `A`, so `c_n = (Σ rᵢⁿ)/n` exactly.
  - The tests check that `2 Re Σ c_n e^−iωn` reproduces the model's log-spectrum.
  Python 5740 passed, 2 skipped; .NET 5033 passed; conformance 3301/3301 in both. Version
  2026.11.17.5.
- 2026-11-17: Line spectral frequencies (ADR 0208): `line_spectral_frequencies(coefficients)` in
  `dsp` (C# `Dsp.LineSpectralFrequencies`, real filters).
  - It forms `P = a + reverse` and `Q = a − reverse`, evaluates both as real trigonometric sums on
    a `256(p + 1)` grid, and bisects each sign change.
  - It returns the `p` angles in ascending order. Any other count is `invalid_argument`.
  - The vectors use the closed forms for orders 1 to 3, as quadratics in `cos ω`.
  Python 5754 passed, 2 skipped; .NET 5045 passed; conformance 3312/3312 in both. Version
  2026.11.17.6.
- 2026-11-17: LSF to prediction filter (ADR 0209): `lsf_to_lpc(frequencies)` in `dsp` (C#
  `Dsp.LsfToLpc`), the inverse of ADR 0208.
  - The frequencies alternate between `P` and `Q` as `1 − 2 cos ω z^−1 + z^−2` factors on top of
    the trivial factors, and `a = (P + Q)/2`.
  - The vectors invert the order 1 to 3 closed forms, plus a stdlib order-4 product.
  - The tests round-trip Burg fits up to order 12.
  Python 5768 passed, 2 skipped; .NET 5058 passed; conformance 3324/3324 in both. Version
  2026.11.17.7.
- 2026-11-17: Reflection coefficients and prediction filters (ADR 0210):
  `reflection_to_lpc(reflection)` and `lpc_to_reflection(coefficients)` in `dsp` (C#
  `Dsp.ReflectionToLpc` and `Dsp.LpcToReflection`, real and complex).
  - They use the step-up and step-down recursions. Every `|k|` must be below 1.
  - The vectors are hand expansions for orders 2 and 3, in exact fractions and complex, used in
    both directions.
  Python 5789 passed, 2 skipped; .NET 5078 passed; conformance 3343/3343 in both. Version
  2026.11.17.8.
- 2026-11-17: Lattice analysis filter (ADR 0211): `lattice_filter(samples, reflection)` in `dsp`
  (C# `Dsp.LatticeFilter`, real and complex).
  - It is the FIR lattice from zero state. The forward error equals direct-form filtering by
    `reflection_to_lpc(k)`.
  - The vectors use a stdlib recursion, cross-checked in the generator against the
    direct-form convolution.
  Python 5802 passed, 2 skipped; .NET 5090 passed; conformance 3354/3354 in both. Version
  2026.11.17.9.
- 2026-11-17: Lattice synthesis filter (ADR 0212): `lattice_synthesis(excitation, reflection)` in
  `dsp` (C# `Dsp.LatticeSynthesis`, real and complex).
  - It is the all-pole lattice `1/A(z)` from zero state, and inverts `lattice_filter`.
  - The vectors use a stdlib recursion, cross-checked in the generator against the direct
    all-pole recursion and the analysis lattice.
  Python 5815 passed, 2 skipped; .NET 5102 passed; conformance 3365/3365 in both. Version
  2026.11.17.10.
- 2026-11-17: Spectral flatness of an AR model (ADR 0213): `ar_spectral_flatness(reflection)` in
  `dsp` (C# `Dsp.ArSpectralFlatness`, real and complex).
  - It is the closed form `Π(1 − |k|²)`.
  - The vectors are exact fraction products, cross-checked in the generator by numerically
    integrating the model spectrum.
  Python 5827 passed, 2 skipped; .NET 5113 passed; conformance 3375/3375 in both. Version
  2026.11.17.11.
- 2026-11-17: Autocorrelation of an AR model (ADR 0214):
  `reflection_to_autocorrelation(reflection, power, lags)` in `dsp` (C#
  `Dsp.ReflectionToAutocorrelation`, real and complex).
  - It is the Levinson recursion solved for `r`, with the AR extension past the order.
  - The vectors are exact fractions, cross-checked in the generator by a stdlib Levinson that
    recovers `k`.
  Python 5843 passed, 2 skipped; .NET 5128 passed; conformance 3389/3389 in both. Version
  2026.11.17.12.
- 2026-11-17: Log-area ratios (ADR 0215): `reflection_to_lar(reflection)` and
  `lar_to_reflection(lar)` in `dsp` (C# `Dsp.ReflectionToLar` and `Dsp.LarToReflection`, real
  only).
  - The forward map is `2 atanh k` and the inverse is `tanh(g/2)`.
  - The vectors are closed forms such as `ln 2`, `ln 4`, `ln 9` and `ln 19`.
  Python 5854 passed, 2 skipped; .NET 5138 passed; conformance 3398/3398 in both. Version
  2026.11.17.13.
- 2026-11-17: Inverse sine coefficients (ADR 0216): `reflection_to_arcsine(reflection)` and
  `arcsine_to_reflection(arcsine)` in `dsp` (C# `Dsp.ReflectionToArcsine` and
  `Dsp.ArcsineToReflection`, real only).
  - The forward map is `arcsin k` and the inverse is `sin θ`, with `|θ| < π/2`.
  - The vectors are the closed forms `π/6`, `π/4` and `π/3`.
  Python 5864 passed, 2 skipped; .NET 5147 passed; conformance 3406/3406 in both. Version
  2026.11.17.14.
- 2026-11-17: Itakura-Saito distance between AR models (ADR 0217):
  `itakura_saito(reference, reference_error, test, test_error)` in `dsp` (C# `Dsp.ItakuraSaito`,
  real and complex).
  - It is the closed form `q/σ_t² − ln(σ_r²/σ_t²) − 1`, using the reference model's
    autocorrelation.
  - The vectors are exact fractions, cross-checked in the generator by numerically integrating
    the spectra.
  Python 5880 passed, 2 skipped; .NET 5162 passed; conformance 3420/3420 in both. Version
  2026.11.17.15.
- 2026-11-17: Cepstral distance between AR models (ADR 0218):
  `cepstral_distance(reference, test, num_coefficients)` in `dsp` (C# `Dsp.CepstralDistance`, real
  and complex).
  - It is the truncated Euclidean distance between LPC cepstra, without `c_0`, so it ignores
    gain. The queued error arguments were dropped because the value never uses them.
  - The vectors are the closed-form pole cepstra `Σ pⁿ/n`.
  Python 5895 passed, 2 skipped; .NET 5176 passed; conformance 3433/3433 in both. Version
  2026.11.17.16.
- 2026-11-17: Bandwidth expansion (ADR 0219): `bandwidth_expansion(coefficients, factor)` in
  `dsp` (C# `Dsp.BandwidthExpansion`, real and complex).
  - It computes `a_j γʲ`, i.e. `A(z/γ)`, with `0 < γ ≤ 1`.
  - The vectors are exact fraction powers.
  Python 5908 passed, 2 skipped; .NET 5188 passed; conformance 3444/3444 in both. Version
  2026.11.17.17.
- 2026-11-17: Autocorrelation of a prediction-error filter (ADR 0220):
  `lpc_to_autocorrelation(coefficients, error, lags)` in `dsp` (C# `Dsp.LpcToAutocorrelation`,
  real and complex).
  - It is the step-down followed by ADR 0214. Itakura-Saito now calls it.
  - The vectors are exact fractions, cross-checked in the generator against the normal
    equations.
  Python 5923 passed, 2 skipped; .NET 5202 passed; conformance 3457/3457 in both. Version
  2026.11.17.18.
- 2026-11-17: Schur recursion (ADR 0221): `schur(r, order)` in `dsp` (C# `Dsp.Schur`, real and
  complex).
  - It returns the reflection coefficients and the error, equal to `levinson`'s, without forming
    `a`.
  - The vectors are exact fractions from an independent fraction Levinson, checked against the
    normal equations.
  Python 5937 passed, 2 skipped; .NET 5215 passed; conformance 3469/3469 in both. Version
  2026.11.17.19.
- 2026-11-17: Cepstrum to prediction filter (ADR 0222): `cepstrum_to_lpc(cepstrum, order)` in
  `dsp` (C# `Dsp.CepstrumToLpc`, real and complex).
  - It inverts ADR 0207's recursion. `c_0` is not used, and the error is `exp(2c_0)`.
  - The vectors are exact fractions from chosen roots.
  - The stale Next item (LSFs, already built as ADR 0208/0209) was replaced.
  Python 5950 passed, 2 skipped; .NET 5227 passed; conformance 3480/3480 in both. Version
  2026.11.17.20.
- 2026-11-17: AR model PSD (ADR 0223): `ar_psd(coefficients, error, sample_rate, nfft, *,
  one_sided=None)` in `spectral` (C# `Spectral.ArPsd`, real and complex).
  - It gives `σ²/(fs|A|²)` of a given model, folded as Yule-Walker and Burg fold theirs, as a
    `SpectralDensity` with `nperseg = nfft`.
  - The vectors sum `|A_k|²` directly, with no FFT.
  Python 5966 passed, 2 skipped; .NET 5241 passed; conformance 3493/3493 in both. Version
  2026.11.17.21.
- 2026-11-17: Goertzel (ADR 0224): `goertzel(samples, sample_rate, frequencies)` in `spectral`
  (C# `Spectral.Goertzel`, real and complex samples).
  - It gives the unscaled DTFT at any frequency, equal to the FFT on bins.
  - The vectors are direct DTFT sums, checked against closed forms.
  - It also fixes `ar_psd` raising IndexError, not ValueError, on empty coefficients.
    `spectral._vector`, unlike `dsp._vector`, accepts empty arrays. A vector case was added.
  Python 5980 passed, 2 skipped; .NET 5254 passed; conformance 3505/3505 in both. Version
  2026.11.17.22.
- 2026-11-17: Lagrange fractional-delay FIR (ADR 0225): `lagrange_fir(delay, order)` in `dsp`
  (C# `Dsp.LagrangeFir`). It gives the `order + 1` Lagrange taps with the delay measured from tap
  0. The vectors are exact fractions, each checked against the moment identity.
  Python 5992 passed, 2 skipped; .NET 5265 passed; conformance 3515/3515 in both. Version
  2026.11.17.23.
- 2026-11-17: Farrow variable delay (ADR 0226): `farrow_delay(samples, delays, *, order=3)` in
  `channel` (C# `Channel.FarrowDelay`).
  - Each sample has its own delay, read through the order-`N` Lagrange interpolator. It is
    computed in Farrow form, with polynomials in `μ ∈ [0, 1)` and Horner's rule.
  - The vectors are exact rationals from the product form. Polynomial inputs come out exact
    inside.
  - The tests check it against `lagrange_fir` sample by sample in both languages.
  Python 6006 passed, 2 skipped; .NET 5278 passed; conformance 3527/3527 in both. Version
  2026.11.17.24.
- 2026-11-17: Thiran allpass (ADR 0227): `thiran_allpass(delay, order)` in `dsp` (C#
  `Dsp.ThiranAllpass`).
  - It returns the closed-form denominator, with the numerator reversed. The DC group delay is
    exactly `D` and maximally flat, and `D > N − 1` is required.
  - `a_0 = 1` is set directly, because the product form is `0/0` at `D = N`.
  - The vectors are exact fractions, each checked against the DC group-delay identity.
  Python 6019 passed, 2 skipped; .NET 5290 passed; conformance 3538/3538 in both. Version
  2026.11.17.25.
- 2026-11-17: Farrow resampler (ADR 0228): `farrow_resample(samples, ratio, *, order=3)` in
  `channel` (C# `Channel.FarrowResample`).
  - It reads the input at `k / ratio` through ADR 0226's interpolator, which is now one shared
    helper in each language.
  - It does no anti-alias filtering, and the ratio must be within `[1e-6, 1e6]`.
  - The vectors are exact rationals at the double positions. They include identity, decimation,
    interpolation, and polynomial inputs that come out exact inside.
  Python 6036 passed, 2 skipped; .NET 5306 passed; conformance 3553/3553 in both. Version
  2026.11.17.26.
- 2026-11-17: CIC decimator (ADR 0229): `cic_taps(factor, stages, *, delay=1)` and
  `cic_decimate(samples, factor, stages, *, delay=1)` in `dsp` (C# `Dsp.CicTaps`,
  `Dsp.CicDecimate`).
  - The response is unnormalized, with gain `(RM)^N ≤ 2^53`. The output is causal and keeps every
    `R`th sample from 0.
  - It is computed as the equivalent FIR, because floating-point integrators grow without bound.
  - The vectors run the integrator–comb structure in exact arithmetic, cross-checked against the
    FIR form.
  Python 6060 passed, 2 skipped; .NET 5330 passed; conformance 3575/3575 in both. Version
  2026.11.17.27.
- 2026-11-17: CIC interpolator (ADR 0230): `cic_interpolate(samples, factor, stages, *,
  delay=1)` in `dsp` (C# `Dsp.CicInterpolate`).
  - It runs the zero-stuffed input through `cic_taps`. The output is causal, `L·R` samples long
    and unnormalized.
  - It is computed in polyphase FIR form.
  - The vectors run the comb–zero-stuff–integrator structure in exact arithmetic.
  Python 6073 passed, 2 skipped; .NET 5342 passed; conformance 3586/3586 in both. Version
  2026.11.17.29.
- 2026-11-17: Sliding DFT (ADR 0231): `sliding_dft(samples, length, k)` in `spectral` (C#
  `Spectral.SlidingDft`).
  - It returns DFT bin `k` of the `length` samples ending at each sample, with zeros before the
    start, using the recursion `S_n = ((S_{n−1} + x[n]) − x[n−N])·w`.
  - The vectors are direct DFT sums over each window.
  Python 6085 passed, 2 skipped; .NET 5354 passed; conformance 3597/3597 in both. Version
  2026.11.17.30.
- 2026-11-17: CIC droop compensator (ADR 0232): `cic_compensator(factor, stages, num_taps,
  cutoff, sample_rate, *, delay=1)` in `dsp` (C# `Dsp.CicCompensator`).
  - It is a type-1 frequency-sampling FIR at the low rate, with no window. Its gain is the
    inverse of the CIC droop `|sin(πMf)/(RM sin(πf/R))|^N` up to the cutoff.
  - The vectors are cross-checked against the DTFT of the integer CIC taps and the designed
    response on the grid.
  Python 6098 passed, 2 skipped; .NET 5366 passed; conformance 3608/3608 in both. Version
  2026.11.17.31.
- 2026-11-17: Savitzky–Golay (ADR 0233): `savgol_coefficients(length, order, *, derivative=0,
  position=0)` and `savgol_filter(samples, length, order, *, derivative=0)` in `dsp` (C#
  `Dsp.SavgolCoefficients`, `Dsp.SavgolFilter`).
  - The least-squares fit uses modified Gram–Schmidt on scaled offsets. The filter's edge
    outputs come from the fit to the first or the last window.
  - The vectors use exact rational normal equations, checked against the classic tables.
  Python 6119 passed, 2 skipped; .NET 5386 passed; conformance 3627/3627 in both. Version
  2026.11.17.32.
- 2026-11-17: Running median filter (ADR 0234): `median_filter(samples, length)` in `dsp` (C#
  `Dsp.MedianFilter`).
  - The window is symmetric and shrinks at the ends, so the end samples are kept.
  - The vectors are the middle elements of the sorted windows, so they are exact.
  Python 6131 passed, 2 skipped; .NET 5398 passed; conformance 3638/3638 in both. Version
  2026.11.17.33.
- 2026-11-17: Hampel filter (ADR 0235): `hampel_filter(samples, length, threshold=3.0)` in
  `dsp` (C# `Dsp.HampelFilter`).
  - It replaces a sample by its window median when the sample is further than
    `threshold·1.4826·MAD` from that median.
  - It uses the windows of ADR 0234. The vectors are exact.
  Python 6143 passed, 2 skipped; .NET 5409 passed; conformance 3648/3648 in both. Version
  2026.11.17.34.
- 2026-11-17: DC blocker (ADR 0236): `dc_blocker(samples, pole)` in `dsp` (C# `Dsp.DcBlocker`,
  real and complex).
  - It computes `y[n] = (x[n] − x[n−1]) + p·y[n−1]`, starting from rest.
  - The vectors are the exact rational convolution with the impulse response.
  Python 6155 passed, 2 skipped; .NET 5420 passed; conformance 3658/3658 in both. Version
  2026.11.17.35.
- 2026-11-17: Comb filter (ADR 0237): `comb_filter(samples, delay, gain, *, feedback=False)` in
  `dsp` (C# `Dsp.CombFilter`, real and complex).
  - It is feedforward `x[n] + g·x[n−D]` or feedback `x[n] + g·y[n−D]`.
  - The vectors are exact rationals. The feedback ones come from the impulse response.
  Python 6168 passed, 2 skipped; .NET 5432 passed; conformance 3669/3669 in both. Version
  2026.11.17.36.
- 2026-11-17: Envelope follower (ADR 0238): `envelope_follower(samples, attack, release)` in
  `dsp` (C# `Dsp.EnvelopeFollower`, real and complex).
  - It is a peak detector on `|x|`, with one-pole attack and release coefficients per sample,
    starting from rest.
  - The vectors are exact rationals, checked against closed forms.
  Python 6178 passed, 2 skipped; .NET 5442 passed; conformance 3678/3678 in both. Version
  2026.11.17.37.
- 2026-11-17: Moving RMS (ADR 0239): `moving_rms(samples, length)` in `dsp` (C#
  `Dsp.MovingRms`, real and complex).
  - It is the RMS of each trailing window, starting from rest and always divided by `N`.
  - Each window is summed directly, so there is no running-sum drift.
  - The vectors are exact rational means.
  Python 6188 passed, 2 skipped; .NET 5451 passed; conformance 3686/3686 in both. Version
  2026.11.17.38.
- 2026-11-17: Schroeder allpass section (ADR 0240): `allpass_comb(samples, delay, gain)` in
  `dsp` (C# `Dsp.AllpassComb`, real and complex).
  - It computes `y[n] = −g x[n] + x[n−D] + g y[n−D]` and has a flat magnitude response.
  - The vectors convolve the input with the closed-form impulse response, in exact rationals.
  Python 6201 passed, 2 skipped; .NET 5464 passed; conformance 3697/3697 in both. Version
  2026.11.17.39.
- 2026-11-17: Moving average (ADR 0241): `moving_average(samples, length)` in `dsp` (C#
  `Dsp.MovingAverage`, real and complex).
  - It is the trailing boxcar mean, starting from rest and always divided by `N`.
  - Each window is summed directly.
  - The vectors are exact rational means.
  Python 6212 passed, 2 skipped; .NET 5474 passed; conformance 3706/3706 in both. Version
  2026.11.17.40.
- 2026-11-17: Slew-rate limiter (ADR 0242): `slew_limiter(samples, rise, fall)` in `dsp` (C#
  `Dsp.SlewLimiter`, real only).
  - Each step from the previous output is clamped to `[-fall, rise]`, starting from rest.
  - Within the limits the output is `x[n]` exactly.
  - The vectors are exact rationals, checked against the closed form for a step.
  Python 6223 passed, 2 skipped; .NET 5484 passed; conformance 3715/3715 in both. Version
  2026.11.17.41.
- 2026-11-17: Peak hold (ADR 0243): `peak_hold(samples, hold, release)` in `dsp` (C#
  `Dsp.PeakHold`, real and complex).
  - Each peak of `|x|` is held for `hold` samples, then decays by `release` per sample, never
    below the input.
  - The vectors are exact rationals.
  Python 6235 passed, 2 skipped; .NET 5495 passed; conformance 3725/3725 in both. Version
  2026.11.17.42.
- 2026-11-17: Schmitt trigger (ADR 0244): `schmitt_trigger(samples, low, high)` in `dsp` (C#
  `Dsp.SchmittTrigger`, real samples, `uint8` / `byte` states).
  - It is a comparator with hysteresis, starting from 0, with strict thresholds.
  - The vectors include samples exactly on each threshold.
  Python 6245 passed, 2 skipped; .NET 5505 passed; conformance 3733/3733 in both. Version
  2026.11.17.43.
- 2026-11-17: Sample-and-hold (ADR 0245): `sample_and_hold(samples, period, *, offset=0)` in
  `dsp` (C# `Dsp.SampleAndHold`, real and complex).
  - It holds every `period`-th sample, starting at `offset`, at the same rate, with zeros before
    the first.
  - The vectors are exact copies, compared with zero tolerance.
  Python 6257 passed, 2 skipped; .NET 5517 passed; conformance 3743/3743 in both. Version
  2026.11.17.44.
- 2026-11-17: Dead zone (ADR 0246): `dead_zone(samples, width)` in `dsp` (C# `Dsp.DeadZone`,
  real only).
  - It is the soft threshold: 0 inside `±width`, shifted toward 0 outside.
  - The vectors are exact, compared with zero tolerance, and include samples exactly on the edges.
  Python 6267 passed, 2 skipped; .NET 5527 passed; conformance 3751/3751 in both. Version
  2026.11.17.45.
- 2026-11-17: Uniform quantizer (ADR 0247): `quantize(samples, step, *, levels=None)` in `dsp`
  (C# `Dsp.Quantize`, real and complex part by part).
  - It is mid-tread, rounds half to even, and can saturate at an odd number of levels.
  - The vectors are exact, including ties.
  Python 6279 passed, 2 skipped; .NET 5539 passed; conformance 3761/3761 in both. Version
  2026.11.17.46.
- 2026-11-17: μ-law companding (ADR 0248): `mu_law_compress(samples, mu=255.0)` and
  `mu_law_expand` in `dsp` (C# `Dsp.MuLawCompress`, `Dsp.MuLawExpand`, real on `[−1, 1]`).
  - It is the continuous curve, computed with `log1p` and `expm1`.
  - The vectors have exact anchors at `1 + μx = 2, 4, 16, 256`.
  Python 6292 passed, 2 skipped; .NET 5551 passed; conformance 3771/3771 in both. Version
  2026.11.17.47.
- 2026-11-17: A-law companding (ADR 0249): `a_law_compress(samples, a=87.6)` and
  `a_law_expand` in `dsp` (C# `Dsp.ALawCompress`, `Dsp.ALawExpand`, real on `[−1, 1]`).
  - It is the continuous two-branch curve, and the knee goes to the log branch.
  - `A = 1` is the identity.
  Python 6306 passed, 2 skipped; .NET 5564 passed; conformance 3782/3782 in both. Version
  2026.11.17.48.
- 2026-11-17: Cubic soft clipper (ADR 0250): `soft_clip(samples)` in `dsp` (C# `Dsp.SoftClip`,
  real only).
  - It is `x − x³/3` inside `(−1, 1)` and `±2/3` from `±1` on.
  - Lesson: evaluated at `±1`, the cubic rounds one ulp past the double nearest `2/3`, so the
    curve steps backwards by one ulp entering the held region. `±1` is in the held branch, so
    `±1` gives the clamp value exactly.
  Python 6315 passed, 2 skipped; .NET 5572 passed; conformance 3788/3788 in both. Version
  2026.11.17.49.
- 2026-11-17: Hard clipper (ADR 0251): `hard_clip(samples, limit)` in `dsp` (C# `Dsp.HardClip`).
  - Real samples are clamped.
  - Complex samples are scaled back onto the `limit` circle, keeping the phase.
  - The vectors use exact 3-4-5 triangles.
  Python 6325 passed, 2 skipped; .NET 5582 passed; conformance 3796/3796 in both. Version
  2026.11.17.50.
- 2026-11-17: Wavefolder (ADR 0252): `wavefold(samples, limit)` in `dsp` (C# `Dsp.Wavefold`, real
  only).
  - It is the closed-form triangle of period `4L`.
  - The vectors come from repeated reflection in exact rationals.
  Python 6335 passed, 2 skipped; .NET 5591 passed; conformance 3803/3803 in both. Version
  2026.11.17.51.
- 2026-11-17: Rectifier (ADR 0253): `rectify(samples, *, full=True)` in `dsp` (C# `Dsp.Rectify`, real
  only).
  - Full wave gives `|x|`. Half wave gives `x` if `x > 0`, else `0`.
  - `−0` gives `+0`.
  Python 6343 passed, 2 skipped; .NET 5598 passed; conformance 3808/3808 in both. Version
  2026.11.17.52.
- 2026-11-17: Compressor gain computer (ADR 0254): `compressor_gain(level_db, threshold_db, ratio, *,
  knee_db=0.0)` in `dsp` (C# `Dsp.CompressorGain`).
  - It is the static dB curve: a hard knee, or a quadratic soft knee with its edges in the knee.
  - The knee squares by multiplication, not `pow`, so both languages give the same bits.
  Python 6355 passed, 2 skipped; .NET 5611 passed; conformance 3818/3818 in both. Version
  2026.11.17.53.
- 2026-11-17: Noise gate (ADR 0255): `noise_gate(samples, threshold, *, hold=0)` in `dsp`
  (C# `Dsp.NoiseGate`, real and complex by magnitude).
  - It is a hard gate with a hold counter and starts closed.
  - Lesson: complex vectors that compare a magnitude with a threshold use binary-fraction
    3-4-5 triangles kept away from the threshold. `np.abs` and `Complex.Abs` are not
    guaranteed to round `|0.6 + 0.8i|` to exactly 1.
  Python 6366 passed, 2 skipped; .NET 5622 passed; conformance 3827/3827 in both. Version
  2026.11.17.54.
- 2026-11-17: Downward-expander gain computer (ADR 0256): `expander_gain(level_db, threshold_db,
  ratio, *, knee_db=0.0)` in `dsp` (C# `Dsp.ExpanderGain`), the mirror of ADR 0254 below the
  threshold, with a quadratic knee.
  Python 6376 passed, 2 skipped; .NET 5632 passed; conformance 3835/3835 in both. Version
  2026.11.17.55.
- 2026-11-17: Feed-forward compressor (ADR 0257): `compress(samples, threshold_db, ratio, attack,
  release, *, knee_db=0.0, makeup_db=0.0)` in `dsp` (C# `Dsp.Compress`, real and complex), the
  envelope follower (ADR 0238) in dB into the gain computer (ADR 0254), then makeup; a zero
  envelope gives 0 dB.
  Python 6393 passed, 2 skipped; .NET 5648 passed; conformance 3849/3849 in both. Version
  2026.11.17.56.
- 2026-11-17: Downward expander (ADR 0258): `expand(samples, threshold_db, ratio, attack, release,
  *, knee_db=0.0, makeup_db=0.0)` in `dsp` (C# `Dsp.Expand`, real and complex), the ADR 0257
  chain with the ADR 0256 gain; C# compressor and expander share `DynamicsFactors`.
  Python 6409 passed, 2 skipped; .NET 5664 passed; conformance 3863/3863 in both. Version
  2026.11.17.57.
- 2026-11-17: Tanh saturator (ADR 0259): `saturate(samples, drive)` in `dsp` (C# `Dsp.Saturate`),
  `tanh(drive·x)/tanh(drive)`, unity at ±1.
  Python 6421 passed, 2 skipped; .NET 5675 passed; conformance 3872/3872 in both. Version
  2026.11.17.58.
- 2026-11-17: Ring modulator (ADR 0260): `ring_modulate(samples, frequency, sample_rate, *,
  phase=0.0)` in `dsp` (C# `Dsp.RingModulate`, real and complex), the carrier argument built as
  for `tone`.
  Python 6434 passed, 2 skipped; .NET 5688 passed; conformance 3883/3883 in both. Version
  2026.11.17.59.
- 2026-11-17: Tremolo (ADR 0261): `tremolo(samples, rate, depth, sample_rate)` in `dsp` (C#
  `Dsp.Tremolo`, real and complex), gain `1 − depth·(1 − cos)/2` on the ring modulator's carrier.
  Python 6447 passed, 2 skipped; .NET 5701 passed; conformance 3894/3894 in both. Version
  2026.11.17.60.
- 2026-11-17: Fades (ADR 0262): `fade(samples, fade_in, fade_out, *, shape="linear")` in `dsp`
  (C# `Dsp.Fade` with the new `FadeShape` enum, real and complex), linear or raised-cosine ramps
  that start and end at 0 and multiply where they overlap.
  Python 6461 passed, 2 skipped; .NET 5714 passed; conformance 3905/3905 in both. Version
  2026.11.17.61.
- 2026-11-17: Crossfade (ADR 0263): `crossfade(a, b, overlap, *, shape="linear")` in `dsp` (C#
  `Dsp.Crossfade`, real and complex, complex out if either input is), complementary fade ramps at
  `t = (k+1)/(L+1)`.
  Python 6476 passed, 2 skipped; .NET 5728 passed; conformance 3917/3917 in both. Version
  2026.11.17.62.
- 2026-11-17: Mid/side coding (ADR 0264): `mid_side_encode(left, right)` → `MidSide(mid, side)`
  and `mid_side_decode(mid, side)` → `LeftRight(left, right)` in `dsp` (C# `Dsp.MidSideEncode`,
  `Dsp.MidSideDecode`), halves of sum and difference, plain sum and difference back.
  Python 6489 passed, 2 skipped; .NET 5740 passed; conformance 3927/3927 in both. Version
  2026.11.17.63.
- 2026-11-17: Panner (ADR 0265): `pan(samples, position, *, law="constant_power")` in `dsp` (C#
  `Dsp.Pan`, `PanLaw`) → `LeftRight`, constant-power `cos/sin` of `(position + 1)·π/4` or linear
  `(1 ∓ position)/2` gains.
  Python 6503 passed, 2 skipped; .NET 5753 passed; conformance 3938/3938 in both. Version
  2026.11.17.64.
- 2026-11-17: Bitcrusher (ADR 0266): `bitcrush(samples, bits, *, hold=1)` in `dsp` (C#
  `Dsp.Bitcrush`), sample-and-hold then the mid-tread quantizer at step `2^(1−bits)` with
  `2^bits − 1` levels; exact outputs.
  Python 6515 passed, 2 skipped; .NET 5764 passed; conformance 3947/3947 in both. Version
  2026.11.17.65.
- 2026-11-17: Stereo width (ADR 0267): `stereo_width(left, right, width)` in `dsp` (C#
  `Dsp.StereoWidth`) → `LeftRight`, mid/side with the side scaled by `width`.
  Python 6527 passed, 2 skipped; .NET 5775 passed; conformance 3956/3956 in both. Version
  2026.11.17.66.
- 2026-11-17: Peak normalization (ADR 0268): `normalize_peak(samples, peak=1.0)` in `dsp` (C#
  `Dsp.NormalizePeak`, real and complex), one gain `g = peak / max|x|`, then `x·g`.
  Python 6541 passed, 2 skipped; .NET 5788 passed; conformance 3967/3967 in both. Version
  2026.11.17.67.
- 2026-11-17: Lookahead peak limiter (ADR 0269): `limit(samples, threshold, lookahead, release)`
  in `dsp` (C# `Dsp.Limit`, real and complex), gain the minimum of `min(1, T/|x|)` over the
  next `lookahead` samples, instant attack, one-pole release; `|y| ≤ T`.
  Python 6557 passed, 2 skipped; .NET 5803 passed; conformance 3980/3980 in both. Version
  2026.11.17.68.
- 2026-11-17: Auto-panner (ADR 0270): `auto_pan(samples, rate, depth, sample_rate, *,
  law="constant_power")` in `dsp` (C# `Dsp.AutoPan`) → `LeftRight`, the panner's gains at
  `depth·cos((2π·rate)·(n/fs))` per sample; the panner's gains now come from one helper.
  Python 6570 passed, 2 skipped; .NET 5815 passed; conformance 3990/3990 in both. Version
  2026.11.17.69.
- 2026-11-17: Vibrato (ADR 0271): `vibrato(samples, delay, depth, rate, sample_rate)` in `dsp`
  (C# `Dsp.Vibrato`, real and complex), a delay `delay + depth·cos((2π·rate)·(n/fs))` samples
  read with linear interpolation from rest.
  Python 6586 passed, 2 skipped; .NET 5830 passed; conformance 4003/4003 in both. Version
  2026.11.17.70.
- 2026-11-17: Flanger (ADR 0272): `flanger(samples, delay, depth, rate, sample_rate, mix)` in
  `dsp` (C# `Dsp.Flanger`, real and complex), `x·(1 − mix) + v·mix` with `v` the vibrato.
  Python 6598 passed, 2 skipped; .NET 5841 passed; conformance 4012/4012 in both. Version
  2026.11.17.71.
- 2026-11-17: Chorus (ADR 0273): `chorus(samples, delay, depth, rate, sample_rate, voices, mix)`
  in `dsp` (C# `Dsp.Chorus`, real and complex), the mean of `voices` vibratos with LFO phases
  `2πk/voices`, mixed with the dry signal. The vibrato's reader is now a private helper shared
  by the vibrato, flanger and chorus.
  Python 6611 passed, 2 skipped; .NET 5853 passed; conformance 4022/4022 in both. Version
  2026.11.17.72.
- 2026-11-17: Phaser (ADR 0274): `phaser(samples, stages, low, high, rate, sample_rate, mix)` in
  `dsp` (C# `Dsp.Phaser`, real and complex), `stages` first-order allpasses whose break
  frequency sweeps from `low` to `high` under a cosine LFO, mixed with the dry signal.
  Python 6625 passed, 2 skipped; .NET 5866 passed; conformance 4033/4033 in both. Version
  2026.11.17.73.
- 2026-11-17: Ping-pong delay (ADR 0275): `ping_pong_delay(samples, delay, feedback, mix)` in
  `dsp` (C# `Dsp.PingPongDelay`), a `LeftRight` from mono samples whose echoes alternate sides
  every `delay` samples, each bounce scaled by `feedback`.
  Python 6638 passed, 2 skipped; .NET 5878 passed; conformance 4043/4043 in both. Version
  2026.11.17.74.
- 2026-11-17: Haas widener (ADR 0276): `haas(samples, delay, *, side="right")` in `dsp` (C#
  `Dsp.Haas` with a new `StereoSide` enum), a `LeftRight` from mono samples with one side a whole
  number of samples late.
  Python 6648 passed, 2 skipped; .NET 5887 passed; conformance 4050/4050 in both. Version
  2026.11.17.75.
- 2026-11-17: Stereo balance (ADR 0277): `balance(left, right, position)` in `dsp` (C#
  `Dsp.Balance`), a linear balance that scales the far side by `1 − |position|` and leaves the
  near side unchanged.
  Python 6660 passed, 2 skipped; .NET 5898 passed; conformance 4059/4059 in both. Version
  2026.11.17.76.
- 2026-11-17: Sidechain compressor (ADR 0278): `duck(samples, key, threshold_db, ratio, attack,
  release, *, knee_db=0, makeup_db=0)` in `dsp` (C# `Dsp.Duck`, real and complex samples, real
  key), the feed-forward compressor with its envelope taken from `key`. The compressor's factor
  is now a private helper the two share.
  Python 6671 passed, 2 skipped; .NET 5908 passed; conformance 4067/4067 in both. Version
  2026.11.17.77.
- 2026-11-17: State-variable filter (ADR 0279): `svf(samples, cutoff, q, sample_rate, *,
  output="lowpass")` in `dsp` (C# `Dsp.Svf` with a new `SvfOutput` enum, real and complex), the
  trapezoidal (TPT) form with low-pass, band-pass, high-pass and notch outputs.
  Python 6687 passed, 2 skipped; .NET 5923 passed; conformance 4080/4080 in both. Version
  2026.11.17.78.
- 2026-11-17: Auto-wah (ADR 0280): `auto_wah(samples, low, high, q, attack, release,
  sample_rate, mix)` in `dsp` (C# `Dsp.AutoWah`, real and complex), the state-variable band-pass
  at unity peak with its cutoff moved per sample by the envelope follower, mixed with the dry
  signal. The SVF's internal reader now takes a coefficient per sample.
  Python 6701 passed, 2 skipped; .NET 5936 passed; conformance 4091/4091 in both. Version
  2026.11.17.79.
- 2026-11-17: Transient shaper (ADR 0281): `transient_shaper(samples, fast, slow, amount)` in
  `dsp` (C# `Dsp.TransientShaper`, real and complex), the gain `(e_fast/e_slow)^amount` from two
  envelope followers, 1 where either is 0.
  Python 6713 passed, 2 skipped; .NET 5947 passed; conformance 4100/4100 in both. Version
  2026.11.17.80.
- 2026-11-17: Shelving and peaking EQ sections (ADR 0282): `low_shelf`, `high_shelf` and
  `peaking_eq`, each `(frequency, gain_db, q, sample_rate)`, in `dsp` (C# `Dsp.LowShelf`,
  `Dsp.HighShelf`, `Dsp.PeakingEq`), one second-order section each by the bilinear transform of
  the analogue prototypes; vectors take the tan route in exact rationals.
  Python 6735 passed, 2 skipped; .NET 5968 passed; conformance 4118/4118 in both. Version
  2026.11.17.81.
- 2026-11-17: Tilt EQ (ADR 0283): `tilt_eq(frequency, gain_db, sample_rate)` in `dsp` (C#
  `Dsp.TiltEq`), one first-order section from `(T·s + 1)/(s + T)`: `−gain_db/2` at DC,
  `+gain_db/2` at fs/2, unity at the pivot.
  Python 6745 passed, 2 skipped; .NET 5977 passed; conformance 4125/4125 in both. Version
  2026.11.17.82.
- 2026-11-17: Linkwitz-Riley crossover (ADR 0284): `linkwitz_riley(order, cutoff, sample_rate)`
  in `dsp` (C# `Dsp.LinkwitzRiley`), returning a new `Crossover(low, high)` of squared
  Butterworth cascades, the high band inverted when half the order is odd, summing to an
  all-pass.
  Python 6758 passed, 2 skipped; .NET 5987 passed; conformance 4132/4132 in both. Version
  2026.11.17.83.
- 2026-11-17: Two-band splitter (ADR 0285): `crossover_split(samples, order, cutoff,
  sample_rate)` in `dsp` (C# `Dsp.CrossoverSplit`, real), returning a new `Bands(low, high)`: the
  Linkwitz-Riley bands run from rest, summing to the crossover's all-pass of the input.
  Python 6767 passed, 2 skipped; .NET 5995 passed; conformance 4138/4138 in both. Version
  2026.11.17.84.
- 2026-11-17: De-esser (ADR 0286): `de_esser(samples, cutoff, q, threshold_db, ratio, attack,
  release, sample_rate)` in `dsp` (C# `Dsp.DeEsser`, real): `duck` keyed on the unity-peak
  state-variable band-pass of the input, hard knee, no make-up.
  Python 6777 passed, 2 skipped; .NET 6004 passed; conformance 4145/4145 in both. Version
  2026.11.17.85.
- 2026-11-17: Two-band compressor (ADR 0287): `two_band_compress(samples, order, cutoff,
  sample_rate, low_threshold_db, low_ratio, high_threshold_db, high_ratio, attack, release)` in
  `dsp` (C# `Dsp.TwoBandCompress`, real): each `crossover_split` band through `compress` with its
  own threshold and ratio, then summed.
  Python 6787 passed, 2 skipped; .NET 6013 passed; conformance 4152/4152 in both. Version
  2026.11.17.86.
- 2026-11-17: Harmonic exciter (ADR 0288): `exciter(samples, order, cutoff, sample_rate, drive,
  mix)` in `dsp` (C# `Dsp.Exciter`, real): `x + mix·soft_clip(drive·h)/drive` with `h` the
  `crossover_split` high band.
  Python 6798 passed, 2 skipped; .NET 6023 passed; conformance 4160/4160 in both. Version
  2026.11.17.87.
- 2026-11-17: Octave-up effect (ADR 0289): `octave_up(samples, pole, mix)` in `dsp` (C#
  `Dsp.OctaveUp`, real): `dc_blocker(|x|, pole)` blended with the dry signal.
  Python 6808 passed, 2 skipped; .NET 6032 passed; conformance 4167/4167 in both. Version
  2026.11.17.88.
- 2026-11-17: Bass enhancer (ADR 0290): `bass_enhancer(samples, order, cutoff, sample_rate,
  drive, mix)` in `dsp` (C# `Dsp.BassEnhancer`, real): the soft-clipped `crossover_split` low
  band, high-passed by the same crossover, added to the input at `mix`.
  Python 6819 passed, 2 skipped; .NET 6042 passed; conformance 4175/4175 in both. Version
  2026.11.17.89.
- 2026-11-17: Octave-down effect (ADR 0291): `octave_down(samples, mix)` in `dsp` (C#
  `Dsp.OctaveDown`, real): `|x|` times a sign that flips at each rising zero crossing, blended
  with the dry signal.
  Python 6828 passed, 2 skipped; .NET 6051 passed; conformance 4182/4182 in both. Version
  2026.11.17.90.
- 2026-11-17: Rotary-speaker effect (ADR 0292): `rotary(samples, order, cutoff, horn_rate,
  drum_rate, delay, depth, tremolo_depth, sample_rate)` in `dsp` (C# `Dsp.Rotary`, real): the
  `crossover_split` high band through `vibrato` and `tremolo` at the horn rate plus the low band
  through `tremolo` at the drum rate.
  Python 6838 passed, 2 skipped; .NET 6060 passed; conformance 4189/4189 in both. Version
  2026.11.17.91.
- 2026-11-17: Channel vocoder (ADR 0293): `vocoder(carrier, modulator, bands, low, high, q,
  attack, release, sample_rate)` in `dsp` (C# `Dsp.Vocoder`, real): log-spaced unity-peak
  state-variable band-passes on both signals, each carrier band times the envelope of the
  matching modulator band, summed.
  Python 6850 passed, 2 skipped; .NET 6071 passed; conformance 4198/4198 in both. Version
  2026.11.17.92.
- 2026-11-17: Slicer (ADR 0294): `slicer(samples, rate, duty, sample_rate)` in `dsp` (C#
  `Dsp.Slicer`, real): the trance gate, passing `x[n]` where the cycle position
  `t − floor(t)`, `t = rate·(n/fs)`, is below `duty`.
  Python 6862 passed, 2 skipped; .NET 6083 passed; conformance 4208/4208 in both. Version
  2026.11.17.93.
- 2026-11-17: Schroeder reverberator (ADR 0295): `schroeder_reverb(samples, combs, comb_gains,
  allpasses, allpass_gain, mix)` in `dsp` (C# `Dsp.SchroederReverb`, real): the mean of parallel
  feedback combs through series Schroeder all-passes, dry/wet blend.
  Python 6876 passed, 2 skipped; .NET 6096 passed; conformance 4219/4219 in both. Version
  2026.11.17.94.
- 2026-11-17: Tape stop (ADR 0296): `tape_stop(samples, start, length)` in `dsp` (C#
  `Dsp.TapeStop`, real): from `start` the speed falls as `1 − k/L`, the input is read at the
  closed-form running sum `start + (k − k(k+1)/(2L))` with linear interpolation, then silence.
  Python 6886 passed, 2 skipped; .NET 6106 passed; conformance 4227/4227 in both. Version
  2026.11.17.95.
- 2026-11-17: Damped feedback comb (ADR 0297): `lowpass_feedback_comb(samples, delay,
  feedback, damping)` in `dsp` (C# `Dsp.LowpassFeedbackComb`, real): Moorer's comb with a
  one-pole low-pass in the loop, `f[n] = (1 − d)·y[n − D] + d·f[n − 1]`, `y[n] = x[n] + g·f[n]`.
  Python 6898 passed, 2 skipped; .NET 6117 passed; conformance 4236/4236 in both. Version
  2026.11.17.96.
- 2026-11-17: Reverse delay (ADR 0298): `reverse_delay(samples, block, mix)` in `dsp` (C#
  `Dsp.ReverseDelay`, real): each `block`-sample stretch played backwards one block late,
  silent in the first block, dry/wet blend.
  Python 6908 passed, 2 skipped; .NET 6127 passed; conformance 4244/4244 in both. Version
  2026.11.17.97.
- 2026-11-17: Stutter (ADR 0299): `stutter(samples, start, length, repeats)` in `dsp` (C#
  `Dsp.Stutter`, real): the `length`-sample slice at `start` played `repeats` times over the
  input, which then resumes at its own time.
  Python 6920 passed, 2 skipped; .NET 6139 passed; conformance 4254/4254 in both. Version
  2026.11.17.98.
- 2026-11-17: Multi-tap delay (ADR 0300): `multitap_delay(samples, delays, gains)` in `dsp`
  (C# `Dsp.MultitapDelay`, real): the input plus `gains[k]·x[n − delays[k]]`, added in list
  order.
  Python 6930 passed, 2 skipped; .NET 6149 passed; conformance 4262/4262 in both. Version
  2026.11.17.99.
- 2026-11-17: Frequency shifter (ADR 0301): `frequency_shift(samples, shift, sample_rate)` in
  `spectral` (C# `Spectral.FrequencyShift`, real): Bode's single-sideband shifter,
  `Re z·cos θ − Im z·sin θ` with `z` the analytic signal and `θ = (2π·shift)·(n/fs)`.
  Python 6940 passed, 2 skipped; .NET 6159 passed; conformance 4270/4270 in both. Version
  2026.11.17.100.
- 2026-11-17: Delay-line pitch shifter (ADR 0302): `pitch_shift(samples, ratio, window)` in
  `dsp` (C# `Dsp.PitchShift`, real): two taps half a window apart whose delays ramp by
  `1 − ratio` samples per sample, wrapping every window, crossfaded by `sin²(πφ)` and `cos²(πφ)`.
  Python 6950 passed, 2 skipped; .NET 6169 passed; conformance 4278/4278 in both. Version
  2026.11.17.101.
- 2026-11-17: ADSR envelope (ADR 0303): `adsr(num_samples, attack, decay, sustain, release,
  gate)` in `waveforms` (C# `Waveforms.Adsr`): linear attack, decay and release in whole
  samples, the release starting from the level at the gate.
  Python 6962 passed, 2 skipped; .NET 6181 passed; conformance 4288/4288 in both. Version
  2026.11.17.102.
- 2026-11-17: Karplus–Strong pluck (ADR 0304): `karplus_strong(excitation, delay, length,
  decay)` in `dsp` (C# `Dsp.KarplusStrong`, real): the excitation through a delay loop with a
  two-point average, `y[n] = e[n] + decay·(y[n − D] + y[n − D − 1])/2`.
  Python 6974 passed, 2 skipped; .NET 6192 passed; conformance 4297/4297 in both. Version
  2026.11.17.103.
- 2026-11-17: Oscillators (ADR 0305): `sawtooth`, `square` (with a duty cycle) and `triangle`
  in `waveforms` (C# `Waveforms.Sawtooth`, `Square`, `Triangle`): naive shapes from the phase
  in cycles, `u = frac(f·n/fs + phase)`.
  Python 6990 passed, 2 skipped; .NET 6207 passed; conformance 4310/4310 in both. Version
  2026.11.17.104.
- 2026-11-17: FM tone (ADR 0306): `fm_tone(sample_rate, num_samples, carrier, modulator,
  index, amplitude=1)` in `waveforms` (C# `Waveforms.FmTone`): Chowning's two-operator FM,
  `A·cos(2π·fc·n/fs + I·sin(2π·fm·n/fs))`; the tests check the sidebands against `J_k(I)`.
  Python 6998 passed, 2 skipped; .NET 6215 passed; conformance 4316/4316 in both. Version
  2026.11.17.105.
- 2026-11-17: Band-limited sawtooth (ADR 0307): `bandlimited_sawtooth(sample_rate,
  num_samples, frequency, amplitude=1, phase=0)` in `waveforms` (C#
  `Waveforms.BandlimitedSawtooth`): the sawtooth's Fourier series summed up to the Nyquist
  frequency, so nothing aliases.
  Python 7008 passed, 2 skipped; .NET 6224 passed; conformance 4323/4323 in both. Version
  2026.11.17.106.
- 2026-11-17: Wavetable oscillator (ADR 0308): `wavetable(table, sample_rate, num_samples,
  frequency, phase=0)` in `waveforms` (C# `Waveforms.Wavetable`): one cycle played at any
  pitch with linear interpolation that wraps from the last entry to the first.
  Python 7017 passed, 2 skipped; .NET 6233 passed; conformance 4330/4330 in both. Version
  2026.11.17.107.
- 2026-11-17: Band-limited square and triangle (ADR 0309): `bandlimited_square` and
  `bandlimited_triangle` in `waveforms` (C# `Waveforms.BandlimitedSquare`,
  `BandlimitedTriangle`): the odd-harmonic Fourier series up to the Nyquist frequency; the
  sawtooth's harmonic count moved into a shared helper.
  Python 7033 passed, 2 skipped; .NET 6248 passed; conformance 4343/4343 in both. Version
  2026.11.17.108.
- 2026-11-17: PolyBLEP sawtooth (ADR 0310): `polyblep_sawtooth(sample_rate, num_samples,
  frequency, amplitude=1, phase=0)` in `waveforms` (C# `Waveforms.PolyblepSawtooth`): the
  naive sawtooth with a two-sample polynomial residual taken off at the jump; aliasing more
  than ten times lower than the naive form.
  Python 7044 passed, 2 skipped; .NET 6258 passed; conformance 4351/4351 in both. Version
  2026.11.17.109.
- 2026-11-18: PolyBLEP square (ADR 0311): `polyblep_square(sample_rate, num_samples,
  frequency, duty=0.5, amplitude=1, phase=0)` in `waveforms` (C# `Waveforms.PolyblepSquare`):
  the naive square with the PolyBLEP residual added at the rise and taken off at the fall, any
  duty; the residual is now one helper shared with the PolyBLEP sawtooth.
  Python 7063 passed, 2 skipped; .NET 6276 passed; conformance 4363/4363 in both. Version
  2026.11.18.0.
- 2026-11-18: Pulse-width modulation (ADR 0312): `pwm(duty, sample_rate, frequency,
  amplitude=1, phase=0)` in `waveforms` (C# `Waveforms.Pwm`): a naive square whose duty is a
  per-sample array, one output sample per duty value.
  Python 7079 passed, 2 skipped; .NET 6291 passed; conformance 4373/4373 in both. Version
  2026.11.18.1.
- 2026-11-18: PolyBLEP pulse-width modulation (ADR 0313): `polyblep_pwm(duty, sample_rate,
  frequency, amplitude=1, phase=0)` in `waveforms` (C# `Waveforms.PolyblepPwm`): the PolyBLEP
  square's rule with a per-sample duty; the two share one edge helper.
  Python 7090 passed, 2 skipped; .NET 6302 passed; conformance 4381/4381 in both. Version
  2026.11.18.2.
- 2026-11-18: PolyBLEP triangle (ADR 0314): `polyblep_triangle(sample_rate, num_samples,
  frequency, amplitude=1, phase=0)` in `waveforms` (C# `Waveforms.PolyblepTriangle`): the naive
  triangle with the PolyBLAMP residual `(1 − |x|)³/6` at both corners, derived in the ADR as
  the integral of the PolyBLEP residual and checked exactly by Simpson's rule in the generator.
  Python 7104 passed, 2 skipped; .NET 6313 passed; conformance 4390/4390 in both. Version
  2026.11.18.3.
- 2026-11-18: Hard-synced sawtooth (ADR 0315): `hard_sync_sawtooth(sample_rate, num_samples,
  frequency, sync_frequency, amplitude=1)` in `waveforms` (C# `Waveforms.HardSyncSawtooth`):
  a naive slave sawtooth restarted at the exact moment the master wraps,
  `u = frac((f / f_sync)·m)`.
  Python 7118 passed, 2 skipped; .NET 6327 passed; conformance 4399/4399 in both. Version
  2026.11.18.4.
- 2026-11-18: Supersaw (ADR 0316): `supersaw(sample_rate, num_samples, frequency, detune,
  voices=7, amplitude=1)` in `waveforms` (C# `Waveforms.Supersaw`): the mean of `voices`
  PolyBLEP sawtooths spread evenly over `±detune` cents, voice `k` at phase `k/voices`.
  Python 7133 passed, 2 skipped; .NET 6339 passed; conformance 4408/4408 in both. Version
  2026.11.18.5.
- 2026-11-18: DPW sawtooth (ADR 0317): `dpw_sawtooth(sample_rate, num_samples, frequency,
  amplitude=1, phase=0)` in `waveforms` (C# `Waveforms.DpwSawtooth`): the scaled first
  difference of the squared naive sawtooth, with a true predecessor for the first sample.
  Python 7145 passed, 2 skipped; .NET 6350 passed; conformance 4416/4416 in both. Version
  2026.11.18.6.
- 2026-11-18: Colored noise (ADR 0318): `color_noise(white, exponent)` in `channel` (C#
  `Channel.ColorNoise`): DFT bin `k` of the given white samples scaled by
  `min(k, N − k)^(−exponent/2)`, bin 0 by 0; pink, brown, blue. Deterministic given the
  samples, so the vectors check it sample for sample.
  Python 7162 passed, 2 skipped; .NET 6361 passed; conformance 4424/4424 in both. Version
  2026.11.18.7.
- 2026-11-18: Phase-distortion oscillator (ADR 0319): `phase_distortion(sample_rate,
  num_samples, frequency, knee, amplitude=1, phase=0)` in `waveforms` (C#
  `Waveforms.PhaseDistortion`): `−A·cos(2π·w(u))`, `w` piecewise linear through `(0, 0)`,
  `(knee, 1/2)`, `(1, 1)`. (A Karplus–Strong candidate was dropped from Next: ADR 0304 has it.)
  Python 7177 passed, 2 skipped; .NET 6374 passed; conformance 4433/4433 in both. Version
  2026.11.18.8.
- 2026-11-18: Bandlimited impulse train (ADR 0320): `blit(sample_rate, num_samples,
  frequency, amplitude=1, phase=0)` in `waveforms` (C# `Waveforms.Blit`): every harmonic
  below Nyquist at `2A/M`, by the Dirichlet closed form; vectors from the cosine sum.
  Python 7189 passed, 2 skipped; .NET 6386 passed; conformance 4442/4442 in both. Version
  2026.11.18.9.
- 2026-11-18: Chebyshev waveshaper (ADR 0321): `chebyshev_shaper(samples, weights)` in `dsp`
  (C# `Dsp.ChebyshevShaper`): `Σ_k w_k·T_k(x)` by Clenshaw on `[−1, 1]`; a full-scale cosine
  gives harmonic `k` at `w_k`. Vectors from the three-term recurrence.
  Python 7203 passed, 2 skipped; .NET 6398 passed; conformance 4451/4451 in both. Version
  2026.11.18.10.
- 2026-11-18: Feedback FM operator (ADR 0322): `feedback_fm(sample_rate, num_samples,
  frequency, feedback, amplitude=1, phase=0)` in `waveforms` (C# `Waveforms.FeedbackFm`):
  `s[n] = sin(2π·u[n] + feedback·s[n−1])`, `0 ≤ feedback ≤ 1.5`, from a sine towards a saw.
  Python 7214 passed, 2 skipped; .NET 6409 passed; conformance 4459/4459 in both. Version
  2026.11.18.11.
- 2026-11-18: Sine wavefolder (ADR 0323): `sine_fold(samples, drive)` in `dsp` (C#
  `Dsp.SineFold`): `sin((π/2)·drive·x)`, smooth folds beside the triangle folder of ADR 0252.
  Python 7224 passed, 2 skipped; .NET 6419 passed; conformance 4466/4466 in both. Version
  2026.11.18.12.
- 2026-11-18: Hjorth parameters (ADR 0324): `hjorth_parameters(samples)` in `measurements` (C#
  `Measurements.HjorthParameters`): activity, mobility and complexity from the population
  variances of the signal and its first two differences. The BLIT sawtooth candidate was
  dropped: it would only re-derive `bandlimited_sawtooth` with a leaky integrator.
  Python 7236 passed, 2 skipped; .NET 6430 passed; conformance 4474/4474 in both. Version
  2026.11.18.13.
- 2026-11-18: Permutation entropy (ADR 0325): `permutation_entropy(samples, order, delay=1)` in
  `measurements` (C# `Measurements.PermutationEntropy`): Bandt-Pompe ordinal patterns, ties by
  index, normalized by `ln(order!)`; `2 ≤ order ≤ 8`.
  Python 7252 passed, 2 skipped; .NET 6446 passed; conformance 4486/4486 in both. Version
  2026.11.18.14.
- 2026-11-18: Sample entropy (ADR 0326): `sample_entropy(samples, m, r)` in `measurements` (C#
  `Measurements.SampleEntropy`): Richman-Moorman `−ln(A/B)`, Chebyshev distance, self-matches
  excluded, `N − m` starts for both lengths, `+∞` when `A = 0`; `r` in sample units.
  Python 7265 passed, 2 skipped; .NET 6459 passed; conformance 4496/4496 in both. Version
  2026.11.18.15.
- 2026-11-18: Allan deviation (ADR 0327): `allan_deviation(fractional_frequency,
  sample_interval, averaging_factors)` in `measurements` (C# `Measurements.AllanDeviation`): the
  overlapping estimator, `AllanDeviation(taus, deviations)`.
  Python 7278 passed, 2 skipped; .NET 6472 passed; conformance 4506/4506 in both. Version
  2026.11.18.16.
- 2026-11-18: Modified Allan deviation (ADR 0328): `modified_allan_deviation(...)` in
  `measurements` (C# `Measurements.ModifiedAllanDeviation`), the same arguments and result as
  the Allan deviation; `3m ≤ M + 1`. Vectors from the literature's triple sum.
  Python 7291 passed, 2 skipped; .NET 6484 passed; conformance 4515/4515 in both. Version
  2026.11.18.17.
- 2026-11-18: Hadamard deviation (ADR 0329): `hadamard_deviation(...)` in `measurements` (C#
  `Measurements.HadamardDeviation`): overlapping, from second differences of the means, so a
  linear drift cancels; `3m ≤ M`. Same result type as the Allan deviation.
  Python 7303 passed, 2 skipped; .NET 6496 passed; conformance 4524/4524 in both. Version
  2026.11.18.18.
- 2026-11-18: Higuchi fractal dimension (ADR 0330): `higuchi_dimension(samples, k_max)` in
  `measurements` (C# `Measurements.HiguchiDimension`): least-squares slope of `ln L(k)` against
  `−ln k`; `2 ≤ k_max ≤ N/2`, every `L(k) > 0`.
  Python 7316 passed, 2 skipped; .NET 6508 passed; conformance 4533/4533 in both. Version
  2026.11.18.19.
- 2026-11-18: Time deviation (ADR 0331): `time_deviation(fractional_frequency, sample_interval,
  averaging_factors)` in `measurements` (C# `Measurements.TimeDeviation`): `(τ/√3)·MDEV(τ)` in
  seconds, the `AllanDeviation` result and rules of ADR 0328.
  Python 7325 passed, 2 skipped; .NET 6516 passed; conformance 4539/4539 in both. Version
  2026.11.18.20.
- 2026-11-18: Detrended fluctuation analysis (ADR 0332): `detrended_fluctuation(samples, scales)`
  in `measurements` (C# `Measurements.DetrendedFluctuation`), DFA-1: the result
  `DetrendedFluctuation(scales, fluctuations, alpha)`; at least two strictly increasing scales
  `4 ≤ s ≤ N`. Added five new Next candidates (approximate entropy, Katz and Petrosian
  dimensions, Lempel-Ziv complexity, MTIE).
  Python 7338 passed, 2 skipped; .NET 6527 passed; conformance 4548/4548 in both. Version
  2026.11.18.21.
- 2026-11-18: Approximate entropy (ADR 0333): `approximate_entropy(samples, m, r)` in
  `measurements` (C# `Measurements.ApproximateEntropy`): Pincus's `Φ_m − Φ_{m+1}` with
  self-matches, Chebyshev distance, `r` in sample units; at least `m + 2` samples.
  Python 7350 passed, 2 skipped; .NET 6539 passed; conformance 4557/4557 in both. Version
  2026.11.18.22.
- 2026-11-18: Katz and Petrosian fractal dimensions (ADRs 0334, 0335): `katz_dimension(samples)`
  and `petrosian_dimension(samples)` in `measurements` (C# `Measurements.KatzDimension`,
  `Measurements.PetrosianDimension`, in FractalDimension.cs): Katz on the points `(i, x[i])`,
  rejected when `n·d ≤ L`; Petrosian from the sign changes of the first difference, multiplying
  signs, not steps. At least 3 samples.
  Python 7369 passed, 2 skipped; .NET 6557 passed; conformance 4571/4571 in both. Version
  2026.11.18.23.
- 2026-11-18: Lempel-Ziv complexity (ADR 0336): `lempel_ziv_complexity(bits)` in `measurements`
  (C# `Measurements.LempelZivComplexity`): the LZ76 phrase count by the Kaspar-Schuster scan,
  raw and not normalized; vectors from a direct parse by the definition.
  Python 7381 passed, 2 skipped; .NET 6569 passed; conformance 4580/4580 in both. Version
  2026.11.18.24.
- 2026-11-18: Maximum time interval error (ADR 0337): `mtie(time_error, sample_interval,
  window_sizes)` in `measurements` (C# `Measurements.Mtie`), giving `Mtie(taus, values)`: the
  largest peak-to-peak time error over windows of `n + 1` samples. Also exported
  `DetrendedFluctuation` from the package, which ADR 0332 missed. Added four new Next candidates
  (multiscale, fuzzy and dispersion entropy, the rescaled-range Hurst exponent).
  Python 7393 passed, 2 skipped; .NET 6580 passed; conformance 4589/4589 in both. Version
  2026.11.18.25.
- 2026-11-18: Multiscale entropy (ADR 0338): `multiscale_entropy(samples, m, r, scales)` in
  `measurements` (C# `Measurements.MultiscaleEntropy`): sample entropy of the non-overlapping
  coarse-grained means per scale, `r` fixed; the generator asserts no comparison with `r` can
  flip under rounding.
  Python 7404 passed, 2 skipped; .NET 6591 passed; conformance 4597/4597 in both. Version
  2026.11.18.26.
- 2026-11-18: Fuzzy entropy (ADR 0339): `fuzzy_entropy(samples, m, r, n=2)` in `measurements`
  (C# `Measurements.FuzzyEntropy`): Chen's baseline-removed templates and `exp(−dⁿ/r)`,
  `M = N − m` templates for both lengths. `n ≥ 1`: a vector at `n = 0.5` showed the two
  languages 1e-7 apart, as `dⁿ` amplifies the rounding of zero distances.
  Python 7418 passed, 2 skipped; .NET 6604 passed; conformance 4607/4607 in both. Version
  2026.11.18.27.
- 2026-11-18: Rescaled range (ADR 0340): `rescaled_range(samples, scales)` in `measurements`
  (C# `Measurements.RescaledRange`), giving `RescaledRange(scales, values, hurst)`: mean `R/S`
  over non-overlapping boxes and the Hurst exponent as the log-log slope, no small-sample
  correction. Python 7431 passed, 2 skipped; .NET 6616 passed; conformance 4616/4616 in both. Version
  2026.11.18.28.
- 2026-11-18: Dispersion entropy (ADR 0341): `dispersion_entropy(samples, m, classes,
  delay=1)` in `measurements` (C# `Measurements.DispersionEntropy`): normal-CDF classes by
  `min(c, floor(c·y) + 1)` (the paper's `round(c·y + 0.5)` without its tie), normalized by
  `ln cᵐ`. Next restocked with SVD, weighted permutation and increment entropy.
  Python 7447 passed, 2 skipped; .NET 6632 passed; conformance 4629/4629 in both. Version
  2026.11.18.29.
- 2026-11-18: SVD entropy (ADR 0342): `svd_entropy(samples, order, delay=1)` in `measurements`
  (C# `Measurements.SvdEntropy`): normalized singular values of the delay embedding, mean not
  removed. C# takes them by Hestenes' one-sided Jacobi; the generator by eigenvalues of the
  exact Gram matrix. Python 7462 passed, 2 skipped; .NET 6647 passed; conformance 4640/4640 in both. Version
  2026.11.18.30.
- 2026-11-18: Weighted permutation entropy (ADR 0343): `weighted_permutation_entropy(samples,
  order, delay=1)` in `measurements` (C# `Measurements.WeightedPermutationEntropy`): the
  patterns of ADR 0325, each window weighted by its population variance.
  Python 7477 passed, 2 skipped; .NET 6661 passed; conformance 4651/4651 in both. Version
  2026.11.18.31.
- 2026-11-18: Increment entropy (ADR 0344): `increment_entropy(samples, m, levels)` in
  `measurements` (C# `Measurements.IncrementEntropy`): letters of sign and size
  `min(R, floor(|v|·R/σ))`, population `σ`, entropy in nats, not normalized. Next restocked
  with bubble and attention entropy.
  Python 7491 passed, 2 skipped; .NET 6675 passed; conformance 4662/4662 in both. Version
  2026.11.18.32.
- 2026-11-18: Bubble entropy (ADR 0345): `bubble_entropy(samples, m)` in `measurements`
  (C# `Measurements.BubbleEntropy`): Rényi-2 entropies of the swap counts at `m` and `m + 1`.
  The libraries count inversions; the generator runs bubble sort.
  Python 7504 passed, 2 skipped; .NET 6688 passed; conformance 4672/4672 in both. Version
  2026.11.18.33.
- 2026-11-18: Attention entropy (ADR 0346): `attention_entropy(samples)` in `measurements`
  (C# `Measurements.AttentionEntropy`): strict interior extrema, the mean of four interval
  entropies in nats. Next restocked with slope and phase entropy.
  Python 7515 passed, 2 skipped; .NET 6699 passed; conformance 4680/4680 in both. Version
  2026.11.18.34.
- 2026-11-18: Slope entropy (ADR 0347): `slope_entropy(samples, m, gamma=1.0, delta=1e-3)` in
  `measurements` (C# `Measurements.SlopeEntropy`): five step symbols by Cuesta-Frau's
  thresholds, entropy in nats.
  Python 7529 passed, 2 skipped; .NET 6713 passed; conformance 4691/4691 in both. Version
  2026.11.18.35.
- 2026-11-18: Distribution entropy (ADR 0348): `distribution_entropy(samples, m, bins=512)`
  in `measurements` (C# `Measurements.DistributionEntropy`): the histogram entropy of the
  Chebyshev distances between windows, over `ln M`. Phase entropy was dropped from Next.
  Python 7541 passed, 2 skipped; .NET 6724 passed; conformance 4699/4699 in both. Version
  2026.11.18.36.
- 2026-11-18: Correlation sum (ADR 0349): `correlation_sum(samples, m, radii, delay=1,
  theiler=0)` in `measurements` (C# `Measurements.CorrelationSum`), giving `CorrelationSum`
  with the share of pairs strictly closer than each radius and the correlation dimension.
  Python 7558 passed, 2 skipped; .NET 6741 passed; conformance 4713/4713 in both. Version
  2026.11.18.37.
- 2026-11-18: Recurrence quantification (ADR 0350): `recurrence_quantification(samples, m,
  radius, delay=1, min_line=2, theiler=0)` in `measurements` (C#
  `Measurements.RecurrenceQuantification`): recurrence rate, determinism, longest line.
  Python 7574 passed, 2 skipped; .NET 6757 passed; conformance 4726/4726 in both. Version
  2026.11.18.38.
- 2026-11-18: Fisher information (ADR 0351): `fisher_information(samples, order, delay=1)`
  in `measurements` (C# `Measurements.FisherInformation`): the sorted, normalized singular
  spectrum of SVD entropy's embedding, `Σ (σ̄_{i+1} − σ̄_i)² / σ̄_i`.
  Python 7588 passed, 2 skipped; .NET 6771 passed; conformance 4737/4737 in both. Version
  2026.11.18.39.
- 2026-11-18: Auto mutual information (ADR 0352): `auto_mutual_information(samples, lags,
  bins=16)` in `measurements` (C# `Measurements.AutoMutualInformation`): histogram mutual
  information in nats between `x_t` and `x_{t+τ}` at each lag.
  Python 7603 passed, 2 skipped; .NET 6786 passed; conformance 4749/4749 in both. Version
  2026.11.18.40.
- 2026-11-18: Rényi entropy (ADR 0353): `renyi_entropy(samples, alpha, bins=16)` in
  `measurements` (C# `Measurements.RenyiEntropy`): order-`α` entropy in nats of ADR 0352's
  histogram, Shannon at `α = 1`.
  Python 7621 passed, 2 skipped; .NET 6807 passed; conformance 4764/4764 in both. Version
  2026.11.18.41.
- 2026-11-18: Largest Lyapunov exponent (ADR 0354): `largest_lyapunov(samples, m, steps,
  delay=1, theiler=0)` in `measurements` (C# `Measurements.LargestLyapunov`): Rosenstein's
  mean log divergence of Chebyshev-nearest neighbours and its slope.
  Python 7635 passed, 2 skipped; .NET 6821 passed; conformance 4775/4775 in both. Version
  2026.11.18.42.
- 2026-11-18: Aggregated variance (ADR 0355): `aggregated_variance(samples, sizes)` in
  `measurements` (C# `Measurements.AggregatedVariance`): the population variance of block
  means at each size and the Hurst exponent `1 + β/2`.
  Python 7648 passed, 2 skipped; .NET 6833 passed; conformance 4785/4785 in both. Version
  2026.11.18.43.
- 2026-11-18: Tsallis entropy (ADR 0356): `tsallis_entropy(samples, q, bins=16)` in
  `measurements` (C# `Measurements.TsallisEntropy`): `(1 − Σ p^q)/(q − 1)` of ADR 0352's
  histogram, Shannon at `q = 1`.
  Python 7664 passed, 2 skipped; .NET 6850 passed; conformance 4798/4798 in both. Version
  2026.11.18.44.
- 2026-11-18: Time irreversibility (ADR 0357): `time_irreversibility(samples, lag=1)` in
  `measurements` (C# `Measurements.TimeIrreversibility`): the skewness of the lag increments,
  `M3/(M2·√M2)`, negated by reversing the record.
  Python 7677 passed, 2 skipped; .NET 6862 passed; conformance 4808/4808 in both. Version
  2026.11.18.45.
- 2026-11-18: Cosine similarity entropy (ADR 0358): `cosine_similarity_entropy(samples, m, r,
  delay=1)` in `measurements` (C# `Measurements.CosineSimilarityEntropy`): the binary entropy
  in bits of the share of embedded-vector pairs with angular distance below `r`.
  Python 7692 passed, 2 skipped; .NET 6877 passed; conformance 4820/4820 in both. Version
  2026.11.18.46.
- 2026-11-18: Ljung–Box statistic (ADR 0359): `ljung_box(samples, lags)` in `measurements`
  (C# `Measurements.LjungBox`): `N(N + 2) Σ ρ_k²/(N − k)` from the biased, mean-removed
  autocorrelation; no p-value.
  Python 7705 passed, 2 skipped; .NET 6889 passed; conformance 4830/4830 in both. Version
  2026.11.18.47.
- 2026-11-18: Turning point test (ADR 0360): `turning_points(samples)` in `measurements`
  (C# `Measurements.TurningPoints`): the count of strict local extrema and its z-score against
  the i.i.d. mean `2(N − 2)/3` and variance `(16N − 29)/90`.
  Python 7715 passed, 2 skipped; .NET 6899 passed; conformance 4837/4837 in both. Version
  2026.11.18.48.
- 2026-11-18: Runs test (ADR 0361): `runs_test(samples)` in `measurements` (C#
  `Measurements.RunsTest`): Wald–Wolfowitz runs above and below the mean, samples equal to it
  dropped, and the z-score of the count.
  Python 7727 passed, 2 skipped; .NET 6911 passed; conformance 4846/4846 in both. Version
  2026.11.18.49.
- 2026-11-18: von Neumann ratio (ADR 0362): `von_neumann_ratio(samples)` in `measurements`
  (C# `Measurements.VonNeumannRatio`): the plain ratio of the squared successive differences
  to the squared deviations from the mean, about 2 for an i.i.d. record.
  Python 7737 passed, 2 skipped; .NET 6920 passed; conformance 4853/4853 in both. Version
  2026.11.18.50.
- 2026-11-18: Bartels rank test (ADR 0363): `bartels_rank_test(samples)` in `measurements`
  (C# `Measurements.BartelsRankTest`): the von Neumann ratio of the mean ranks and its z-score
  against 2 with Bartels's variance.
  Python 7747 passed, 2 skipped; .NET 6930 passed; conformance 4860/4860 in both. Version
  2026.11.18.51.
- 2026-11-18: Mann–Kendall trend test (ADR 0364): `mann_kendall(samples)` in `measurements`
  (C# `Measurements.MannKendall`): `S`, the rising pairs less the falling ones, and its
  tie-corrected, continuity-corrected z-score.
  Python 7758 passed, 2 skipped; .NET 6941 passed; conformance 4868/4868 in both. Version
  2026.11.18.52.
- 2026-11-18: Sen's slope (ADR 0365): `sens_slope(samples)` in `measurements` (C#
  `Measurements.SensSlope`): the median of the pairwise slopes, per sample.
  Python 7768 passed, 2 skipped; .NET 6951 passed; conformance 4875/4875 in both. Version
  2026.11.18.54.
- 2026-11-18: Pettitt change-point test (ADR 0366): `pettitt(samples)` in `measurements`
  (C# `Measurements.Pettitt`): `K = max |U_t|`, the last sample before the change, and
  Pettitt's approximate p-value.
  Python 7777 passed, 2 skipped; .NET 6960 passed; conformance 4881/4881 in both. Version
  2026.11.18.55.
- 2026-11-18: Buishand range test (ADR 0367): `buishand_range(samples)` in `measurements`
  (C# `Measurements.BuishandRange`): the partial sums of the deviations from the mean, their
  largest size and range over the population standard deviation, and the change location.
  Python 7786 passed, 2 skipped; .NET 6968 passed; conformance 4887/4887 in both. Version
  2026.11.18.56.
- 2026-11-18: Standard normal homogeneity test (ADR 0368): `snht(samples)` in `measurements`
  (C# `Measurements.Snht`): Alexandersson's largest `T_k` over the splits of the standardized
  record, and the change location.
  Python 7795 passed, 2 skipped; .NET 6977 passed; conformance 4893/4893 in both. Version
  2026.11.18.57.
- 2026-11-18: Spearman rank correlation (ADR 0369): `spearman_correlation(x, y)` in
  `measurements` (C# `Measurements.SpearmanCorrelation`): the Pearson correlation of the mean
  ranks.
  Python 7808 passed, 2 skipped; .NET 6990 passed; conformance 4903/4903 in both. Version
  2026.11.18.58.
- 2026-11-18: Kendall's tau-b (ADR 0370): `kendall_tau(x, y)` in `measurements` (C#
  `Measurements.KendallTau`): concordant less discordant pairs over the tie-corrected count.
  Python 7820 passed, 2 skipped; .NET 7002 passed; conformance 4912/4912 in both. Version
  2026.11.18.59.
- 2026-11-18: Pearson correlation (ADR 0371): `pearson_correlation(x, y)` in `measurements`
  (C# `Measurements.PearsonCorrelation`): the product-moment correlation with float means.
  Python 7832 passed, 2 skipped; .NET 7014 passed; conformance 4921/4921 in both. Version
  2026.11.18.60.
- 2026-11-18: Distance correlation (ADR 0372): `distance_correlation(x, y)` in
  `measurements` (C# `Measurements.DistanceCorrelation`): Székely's V-statistic dCor from the
  double-centred distance matrices.
  Python 7845 passed, 2 skipped; .NET 7026 passed; conformance 4930/4930 in both. Version
  2026.11.18.61.
- 2026-11-18: Biweight midcorrelation (ADR 0373): `biweight_midcorrelation(x, y)` in
  `measurements` (C# `Measurements.BiweightMidcorrelation`): the robust correlation of the
  median deviations under Tukey's biweight in units of `9 MAD`.
  Python 7857 passed, 2 skipped; .NET 7038 passed; conformance 4939/4939 in both. Version
  2026.11.18.62.
- 2026-11-18: Hoeffding's D (ADR 0374): `hoeffding_d(x, y)` in `measurements` (C#
  `Measurements.HoeffdingD`): the rank statistic of dependence of any shape, with SAS's tie
  rule for the bivariate ranks.
  Python 7868 passed, 2 skipped; .NET 7047 passed; conformance 4946/4946 in both. Version
  2026.11.18.63.
- 2026-11-19: Blomqvist's beta (ADR 0375): `blomqvist_beta(x, y)` in `measurements` (C#
  `Measurements.BlomqvistBeta`): the medial correlation, samples on a median dropped.
  Python 7883 passed, 2 skipped; .NET 7061 passed; conformance 4957/4957 in both. Version
  2026.11.19.0.
- 2026-11-19: Chatterjee's xi (ADR 0376): `chatterjee_xi(x, y)` in `measurements` (C#
  `Measurements.ChatterjeeXi`): the asymmetric rank coefficient of how well `x` predicts `y`,
  ties in `x` kept in record order.
  Python 7896 passed, 2 skipped; .NET 7073 passed; conformance 4966/4966 in both. Version
  2026.11.19.2.
- 2026-11-19: Goodman and Kruskal's gamma (ADR 0377): `goodman_kruskal_gamma(x, y)` in
  `measurements` (C# `Measurements.GoodmanKruskalGamma`): concordant less discordant pairs over
  their sum, pairs tied in either record dropped.
  Python 7908 passed, 2 skipped; .NET 7084 passed; conformance 4975/4975 in both. Version
  2026.11.19.3.
- 2026-11-19: Somers' D (ADR 0378): `somers_d(x, y)` in `measurements` (C#
  `Measurements.SomersD`): `d_yx`, the asymmetric Kendall's tau for predicting `y` from `x`.
  Python 7920 passed, 2 skipped; .NET 7095 passed; conformance 4984/4984 in both. Version
  2026.11.19.4.
- 2026-11-19: Kendall's W (ADR 0379): `kendall_w(ratings)` in `measurements` (C#
  `Measurements.KendallW`): the coefficient of concordance of the raters in the rows over the
  items in the columns, with the tie correction.
  Python 7933 passed, 2 skipped; .NET 7107 passed; conformance 4993/4993 in both. Version
  2026.11.19.5.
- 2026-11-19: Cronbach's alpha (ADR 0380): `cronbach_alpha(scores)` in `measurements` (C#
  `Measurements.CronbachAlpha`): the internal consistency of the items in the rows over the
  subjects in the columns.
  Python 7944 passed, 2 skipped; .NET 7117 passed; conformance 5001/5001 in both. Version
  2026.11.19.6.
- 2026-11-19: ICC(3,1) (ADR 0381): `icc_consistency(ratings)` in `measurements` (C#
  `Measurements.IccConsistency`): the two-way consistency intraclass correlation of a single
  rating, raters in the rows and subjects in the columns.
  Python 7955 passed, 2 skipped; .NET 7127 passed; conformance 5009/5009 in both. Version
  2026.11.19.7.
- 2026-11-19: Fleiss' kappa (ADR 0382): `fleiss_kappa(counts)` in `measurements` (C#
  `Measurements.FleissKappa`): the chance-corrected agreement of a fixed number of raters per
  subject, from the counts per subject and category.
  Python 7968 passed, 2 skipped; .NET 7139 passed; conformance 5019/5019 in both. Version
  2026.11.19.8.
- 2026-11-19: Cohen's kappa (ADR 0383): `cohen_kappa(a, b)` in `measurements` (C#
  `Measurements.CohenKappa`): the chance-corrected agreement of two raters' labels of the same
  items.
  Python 7980 passed, 2 skipped; .NET 7150 passed; conformance 5028/5028 in both. Version
  2026.11.19.9.
- 2026-11-19: Scott's pi (ADR 0384): `scott_pi(a, b)` in `measurements` (C#
  `Measurements.ScottPi`): two raters' agreement corrected for chance from their pooled label
  rates.
  Python 7992 passed, 2 skipped; .NET 7161 passed; conformance 5037/5037 in both. Version
  2026.11.19.10.
- 2026-11-19: The Matthews correlation (ADR 0385): `matthews_correlation(truth, decision)` in
  `measurements` (C# `Measurements.MatthewsCorrelation`): the phi coefficient of a binary
  decision against the truth.
  Python 8006 passed, 2 skipped; .NET 7174 passed; conformance 5048/5048 in both. Version
  2026.11.19.11.
- 2026-11-19: The F1 score (ADR 0386): `f1_score(truth, decision)` in `measurements` (C#
  `Measurements.F1Score`): the harmonic mean of the precision and recall of a binary decision.
  Python 8017 passed, 2 skipped; .NET 7184 passed; conformance 5056/5056 in both. Version
  2026.11.19.12.
- 2026-11-19: Youden's J (ADR 0387): `youden_j(truth, decision)` in `measurements` (C#
  `Measurements.YoudenJ`): sensitivity plus specificity less 1 of a binary decision.
  Python 8030 passed, 2 skipped; .NET 7196 passed; conformance 5066/5066 in both. Version
  2026.11.19.13.
- 2026-11-19: The Jaccard index (ADR 0388): `jaccard_index(truth, decision)` in
  `measurements` (C# `Measurements.JaccardIndex`): the intersection over union of two binary
  records.
  Python 8041 passed, 2 skipped; .NET 7206 passed; conformance 5074/5074 in both. Version
  2026.11.19.14.
- 2026-11-19: The Fowlkes–Mallows index (ADR 0389): `fowlkes_mallows_index(truth, decision)`
  in `measurements` (C# `Measurements.FowlkesMallowsIndex`): the geometric mean of the
  precision and recall of a binary decision.
  Python 8054 passed, 2 skipped; .NET 7218 passed; conformance 5084/5084 in both. Version
  2026.11.19.15.
- 2026-11-19: The diagnostic odds ratio (ADR 0390): `diagnostic_odds_ratio(truth, decision)`
  in `measurements` (C# `Measurements.DiagnosticOddsRatio`): `(TP·TN)/(FP·FN)` of a binary
  decision, no continuity correction.
  Python 8067 passed, 2 skipped; .NET 7230 passed; conformance 5094/5094 in both. Version
  2026.11.19.16.
- 2026-11-19: The Brier score (ADR 0391): `brier_score(outcome, probability)` in
  `measurements` (C# `Measurements.BrierScore`): the mean squared difference between a forecast
  probability and a binary outcome.
  Python 8080 passed, 2 skipped; .NET 7242 passed; conformance 5104/5104 in both. Version
  2026.11.19.17.
- 2026-11-19: The log loss (ADR 0392): `log_loss(outcome, probability)` in `measurements`
  (C# `Measurements.LogLoss`): the negative mean log-likelihood of binary outcomes under the
  forecast probabilities, in nats.
  Python 8094 passed, 2 skipped; .NET 7255 passed; conformance 5115/5115 in both. Version
  2026.11.19.18.
- 2026-11-19: The ROC AUC (ADR 0393): `roc_auc(truth, score)` in `measurements` (C#
  `Measurements.RocAuc`): the share of positive–negative pairs a real score ranks right, ties
  counting half, from mean ranks.
  Python 8109 passed, 2 skipped; .NET 7269 passed; conformance 5127/5127 in both. Version
  2026.11.19.20.
- 2026-11-19: The average precision (ADR 0394): `average_precision(truth, score)` in
  `measurements` (C# `Measurements.AveragePrecision`): the step sum of precision over the
  recall gained at each distinct score, ties one threshold.
  Python 8123 passed, 2 skipped; .NET 7283 passed; conformance 5138/5138 in both. Version
  2026.11.19.21.
- 2026-11-19: Markedness (ADR 0395): `markedness(truth, decision)` in `measurements` (C#
  `Measurements.Markedness`): the precision and the negative predictive value of a binary
  decision less 1, the dual of Youden's J.
  Python 8136 passed, 2 skipped; .NET 7295 passed; conformance 5148/5148 in both. Version
  2026.11.19.22.
- 2026-11-19: The balanced accuracy (ADR 0396): `balanced_accuracy(truth, decision)` in
  `measurements` (C# `Measurements.BalancedAccuracy`): the mean of the sensitivity and the
  specificity of a binary decision.
  Python 8149 passed, 2 skipped; .NET 7307 passed; conformance 5158/5158 in both. Version
  2026.11.19.23.
- 2026-11-19: Cohen's d (ADR 0397): `cohen_d(x, y)` in `measurements` (C#
  `Measurements.CohenD`): the difference of two sample means over their pooled standard
  deviation.
  Python 8161 passed, 2 skipped; .NET 7318 passed; conformance 5167/5167 in both. Version
  2026.11.19.24.
- 2026-11-19: Hedges' g (ADR 0398): `hedges_g(x, y)` in `measurements` (C#
  `Measurements.HedgesG`): Cohen's d times the exact small-sample correction from the gamma
  function.
  Python 8171 passed, 2 skipped; .NET 7327 passed; conformance 5174/5174 in both. Version
  2026.11.19.25.
- 2026-11-19: Glass's delta (ADR 0399): `glass_delta(x, y)` in `measurements` (C#
  `Measurements.GlassDelta`): the difference of a treated and a control mean over the control's
  standard deviation.
  Python 8182 passed, 2 skipped; .NET 7337 passed; conformance 5182/5182 in both. Version
  2026.11.19.26.
- 2026-11-19: Cliff's delta (ADR 0400): `cliff_delta(x, y)` in `measurements` (C#
  `Measurements.CliffDelta`): the net share of cross-sample pairs where `x` is larger, from a
  sort and binary searches.
  Python 8194 passed, 2 skipped; .NET 7348 passed; conformance 5191/5191 in both. Version
  2026.11.19.27.
- 2026-11-19: The Vargha–Delaney A (ADR 0401): `vargha_delaney_a(x, y)` in `measurements`
  (C# `Measurements.VarghaDelaneyA`): the probability that a draw from `x` beats one from `y`,
  ties counting half.
  Python 8206 passed, 2 skipped; .NET 7359 passed; conformance 5200/5200 in both. Version
  2026.11.19.28.
- 2026-11-19: The two-sample Kolmogorov–Smirnov statistic (ADR 0402):
  `kolmogorov_smirnov(x, y)` in `measurements` (C# `Measurements.KolmogorovSmirnov`): the
  largest gap between two empirical distribution functions, from sorts and a merge.
  Python 8217 passed, 2 skipped; .NET 7369 passed; conformance 5208/5208 in both. Version
  2026.11.19.29.
- 2026-11-19: The first Wasserstein distance (ADR 0403): `wasserstein_distance(x, y)` in
  `measurements` (C# `Measurements.WassersteinDistance`): the area between two empirical
  distribution functions, from sorts and a merge.
  Python 8229 passed, 2 skipped; .NET 7380 passed; conformance 5217/5217 in both. Version
  2026.11.19.30.
- 2026-11-19: The energy distance (ADR 0404): `energy_distance(x, y)` in `measurements` (C#
  `Measurements.EnergyDistance`): twice the mean absolute difference between two samples less
  the mean within each, the squared form.
  Python 8240 passed, 2 skipped; .NET 7390 passed; conformance 5225/5225 in both. Version
  2026.11.19.31.
- 2026-11-19: The two-sample Cramér–von Mises statistic (ADR 0405):
  `cramer_von_mises(x, y)` in `measurements` (C# `Measurements.CramerVonMises`): the scaled sum
  of squared gaps between two empirical distribution functions over the pooled sample.
  Python 8251 passed, 2 skipped; .NET 7400 passed; conformance 5233/5233 in both. Version
  2026.11.19.32.
- 2026-11-19: The Hodges–Lehmann shift estimate (ADR 0406): `hodges_lehmann(x, y)` in
  `measurements` (C# `Measurements.HodgesLehmann`): the median of every difference between
  the two samples.
  Python 8263 passed, 2 skipped; .NET 7411 passed; conformance 5242/5242 in both. Version
  2026.11.19.33.
- 2026-11-19: The Kullback–Leibler divergence (ADR 0407): `kl_divergence(p, q)` in
  `measurements` (C# `Measurements.KlDivergence`): the divergence in nats of one discrete
  distribution from another, each normalized by its own sum.
  Python 8277 passed, 2 skipped; .NET 7424 passed; conformance 5253/5253 in both. Version
  2026.11.19.34.
- 2026-11-19: The Jensen–Shannon divergence (ADR 0408): `js_divergence(p, q)` in
  `measurements` (C# `Measurements.JsDivergence`): the mean Kullback–Leibler divergence of two
  discrete distributions from their average, in nats, from 0 to ln 2.
  Python 8289 passed, 2 skipped; .NET 7435 passed; conformance 5262/5262 in both. Version
  2026.11.19.35.
- 2026-11-19: The Hellinger distance (ADR 0409): `hellinger_distance(p, q)` in
  `measurements` (C# `Measurements.HellingerDistance`): the root-mean-square gap between the
  square roots of two discrete distributions, from 0 to 1.
  Python 8302 passed, 2 skipped; .NET 7447 passed; conformance 5272/5272 in both. Version
  2026.11.19.36.
- 2026-11-19: The Bhattacharyya distance (ADR 0410): `bhattacharyya_distance(p, q)` in
  `measurements` (C# `Measurements.BhattacharyyaDistance`): minus the log of the overlap of two
  discrete distributions.
  Python 8316 passed, 2 skipped; .NET 7460 passed; conformance 5283/5283 in both. Version
  2026.11.19.37.
- 2026-11-19: The total variation distance (ADR 0411): `total_variation_distance(p, q)` in
  `measurements` (C# `Measurements.TotalVariationDistance`): half the L1 distance between two
  discrete distributions, from 0 to 1.
  Python 8329 passed, 2 skipped; .NET 7472 passed; conformance 5293/5293 in both. Version
  2026.11.19.38.
- 2026-11-19: The Pearson chi-square divergence (ADR 0412): `chi_square_divergence(p, q)` in
  `measurements` (C# `Measurements.ChiSquareDivergence`): the expected squared relative error
  of one discrete distribution against another.
  Python 8344 passed, 2 skipped; .NET 7486 passed; conformance 5305/5305 in both. Version
  2026.11.19.39.
- 2026-11-19: The Rényi divergence (ADR 0413): `renyi_divergence(p, q, alpha)` in
  `measurements` (C# `Measurements.RenyiDivergence`): the order-`α` family that holds the
  Bhattacharyya, chi-square and Kullback–Leibler divergences.
  Python 8363 passed, 2 skipped; .NET 7504 passed; conformance 5321/5321 in both. Version
  2026.11.19.40.
- 2026-11-19: The Jeffreys divergence (ADR 0414): `jeffreys_divergence(p, q)` in
  `measurements` (C# `Measurements.JeffreysDivergence`): the Kullback–Leibler divergence
  both ways, added.
  Python 8378 passed, 2 skipped; .NET 7518 passed; conformance 5333/5333 in both. Version
  2026.11.19.41.
- 2026-11-19: The cross-entropy (ADR 0415): `cross_entropy(p, q)` in `measurements`
  (C# `Measurements.CrossEntropy`): the mean code length in nats of one discrete distribution
  coded for another.
  Python 8393 passed, 2 skipped; .NET 7532 passed; conformance 5345/5345 in both. Version
  2026.11.19.42.
- 2026-11-19: The triangular discrimination (ADR 0416): `triangular_discrimination(p, q)` in
  `measurements` (C# `Measurements.TriangularDiscrimination`): Le Cam's bounded, symmetric
  divergence between two discrete distributions.
  Python 8407 passed, 2 skipped; .NET 7545 passed; conformance 5356/5356 in both. Version
  2026.11.19.43.
- 2026-11-19: The Canberra distance (ADR 0417): `canberra_distance(x, y)` in `measurements`
  (C# `Measurements.CanberraDistance`): an L1 distance with each coordinate scaled by its own
  size.
  Python 8421 passed, 2 skipped; .NET 7558 passed; conformance 5367/5367 in both. Version
  2026.11.19.44.
- 2026-11-19: The Bray–Curtis dissimilarity (ADR 0418): `bray_curtis(x, y)` in
  `measurements` (C# `Measurements.BrayCurtis`): the share of two non-negative vectors'
  combined total that does not match.
  Python 8435 passed, 2 skipped; .NET 7571 passed; conformance 5378/5378 in both. Version
  2026.11.19.45.
- 2026-11-19: The Minkowski distance (ADR 0419): `minkowski_distance(x, y, order)` in
  `measurements` (C# `Measurements.MinkowskiDistance`): the `Lᵖ` norm of the difference of two
  vectors, scaled so it cannot overflow.
  Python 8451 passed, 2 skipped; .NET 7586 passed; conformance 5391/5391 in both. Version
  2026.11.19.46.
- 2026-11-19: The Chebyshev distance (ADR 0420): `chebyshev_distance(x, y)` in
  `measurements` (C# `Measurements.ChebyshevDistance`): the largest coordinate difference of
  two vectors.
  Python 8464 passed, 2 skipped; .NET 7598 passed; conformance 5401/5401 in both. Version
  2026.11.19.47.
- 2026-11-19: The Hamming distance (ADR 0421): `hamming_distance(x, y)` in `measurements`
  (C# `Measurements.HammingDistance`): the number of positions where two sequences differ.
  Python 8477 passed, 2 skipped; .NET 7610 passed; conformance 5411/5411 in both. Version
  2026.11.19.48.
- 2026-11-19: The overlap coefficient (ADR 0422): `overlap_coefficient(truth, decision)` in
  `measurements` (C# `Measurements.OverlapCoefficient`): the shared items of two binary
  records over the smaller set.
  Python 8489 passed, 2 skipped; .NET 7621 passed; conformance 5420/5420 in both. Version
  2026.11.19.49.
- 2026-11-19: The Tversky index (ADR 0423): `tversky_index(truth, decision, alpha, beta)` in
  `measurements` (C# `Measurements.TverskyIndex`): two binary records' overlap with the
  misses and false alarms weighted apart; Jaccard and Dice as special cases.
  Python 8509 passed, 2 skipped; .NET 7639 passed; conformance 5436/5436 in both. Version
  2026.11.19.50.
- 2026-11-19: The simple matching coefficient (ADR 0424):
  `simple_matching_coefficient(truth, decision)` in `measurements` (C#
  `Measurements.SimpleMatchingCoefficient`): the share of items two binary records agree on.
  Python 8520 passed, 2 skipped; .NET 7649 passed; conformance 5444/5444 in both. Version
  2026.11.19.51.
- 2026-11-19: The Rogers-Tanimoto coefficient (ADR 0425):
  `rogers_tanimoto_coefficient(truth, decision)` in `measurements` (C#
  `Measurements.RogersTanimotoCoefficient`): two binary records' agreements with the
  disagreements weighed double.
  Python 8531 passed, 2 skipped; .NET 7659 passed; conformance 5452/5452 in both. Version
  2026.11.19.52.
- 2026-11-19: The Russell-Rao coefficient (ADR 0426):
  `russell_rao_coefficient(truth, decision)` in `measurements` (C#
  `Measurements.RussellRaoCoefficient`): the share of items two binary records both mark 1.
  Python 8542 passed, 2 skipped; .NET 7669 passed; conformance 5460/5460 in both. Version
  2026.11.19.53.
- 2026-11-19: The Sokal-Sneath coefficient (ADR 0427):
  `sokal_sneath_coefficient(truth, decision)` in `measurements` (C#
  `Measurements.SokalSneathCoefficient`): the Jaccard index of two binary records with
  mismatches weighed double.
  Python 8554 passed, 2 skipped; .NET 7680 passed; conformance 5469/5469 in both. Version
  2026.11.19.54.
- 2026-11-19: The Kulczynski coefficient (ADR 0428):
  `kulczynski_coefficient(truth, decision)` in `measurements` (C#
  `Measurements.KulczynskiCoefficient`): the mean of recall and precision of two binary
  records.
  Python 8566 passed, 2 skipped; .NET 7691 passed; conformance 5478/5478 in both. Version
  2026.11.19.55.
- 2026-11-19: The Ochiai coefficient (ADR 0429):
  `ochiai_coefficient(truth, decision)` in `measurements` (C#
  `Measurements.OchiaiCoefficient`): the cosine of two binary records, the geometric mean
  of recall and precision.
  Python 8579 passed, 2 skipped; .NET 7703 passed; conformance 5488/5488 in both. Version
  2026.11.19.56.
- 2026-11-19: Yule's Q (ADR 0430): `yule_q(truth, decision)` in `measurements` (C#
  `Measurements.YuleQ`): the association of two binary records from their 2×2 table, from
  −1 to 1.
  Python 8592 passed, 2 skipped; .NET 7715 passed; conformance 5498/5498 in both. Version
  2026.11.19.57.
- 2026-11-19: Yule's Y (ADR 0431): `yule_y(truth, decision)` in `measurements` (C#
  `Measurements.YuleY`): the coefficient of colligation of two binary records, Yule's Q's
  companion on the same 2×2 table.
  Python 8606 passed, 2 skipped; .NET 7728 passed; conformance 5509/5509 in both. Version
  2026.11.19.58.
- 2026-11-19: The Hamann coefficient (ADR 0432):
  `hamann_coefficient(truth, decision)` in `measurements` (C#
  `Measurements.HamannCoefficient`): the agreements minus the disagreements of two binary
  records over the length.
  Python 8619 passed, 2 skipped; .NET 7740 passed; conformance 5519/5519 in both. Version
  2026.11.19.59.
- 2026-11-19: The Baroni-Urbani-Buser coefficient (ADR 0433):
  `baroni_urbani_buser_coefficient(truth, decision)` in `measurements` (C#
  `Measurements.BaroniUrbaniBuserCoefficient`): the Jaccard index of two binary records with
  shared absences let in through `√(TP·TN)`.
  Python 8634 passed, 2 skipped; .NET 7754 passed; conformance 5531/5531 in both. Version
  2026.11.19.60.
- 2026-11-19: The Sorgenfrei coefficient (ADR 0434):
  `sorgenfrei_coefficient(truth, decision)` in `measurements` (C#
  `Measurements.SorgenfreiCoefficient`): recall times precision of two binary records, the
  square of the Ochiai coefficient.
  Python 8648 passed, 2 skipped; .NET 7767 passed; conformance 5542/5542 in both. Version
  2026.11.19.61.
- 2026-11-19: The Forbes coefficient (ADR 0435):
  `forbes_coefficient(truth, decision)` in `measurements` (C#
  `Measurements.ForbesCoefficient`): the shared 1s of two binary records over those expected
  by chance.
  Python 8663 passed, 2 skipped; .NET 7781 passed; conformance 5554/5554 in both. Version
  2026.11.19.62.
- 2026-11-19: The McConnaughey coefficient (ADR 0436):
  `mcconnaughey_coefficient(truth, decision)` in `measurements` (C#
  `Measurements.McConnaugheyCoefficient`): recall plus precision less one of two binary
  records, from −1 to 1.
  Python 8677 passed, 2 skipped; .NET 7794 passed; conformance 5565/5565 in both. Version
  2026.11.19.63.
- 2026-11-19: The Dennis coefficient (ADR 0437):
  `dennis_coefficient(truth, decision)` in `measurements` (C#
  `Measurements.DennisCoefficient`): the excess of the shared 1s of two binary records over
  chance, in units of its square root.
  Python 8691 passed, 2 skipped; .NET 7807 passed; conformance 5576/5576 in both. Version
  2026.11.19.64.
- 2026-11-19: The Fager-McGowan coefficient (ADR 0438):
  `fager_mcgowan_coefficient(truth, decision)` in `measurements` (C#
  `Measurements.FagerMcGowanCoefficient`): the Ochiai coefficient of two binary records less
  a small-sample correction.
  Python 8705 passed, 2 skipped; .NET 7820 passed; conformance 5587/5587 in both. Version
  2026.11.19.65.
- 2026-11-19: The Gilbert skill score (ADR 0439):
  `gilbert_skill_score(truth, decision)` in `measurements` (C#
  `Measurements.GilbertSkillScore`): the equitable threat score, the threat score of a binary
  decision with the hits chance expects taken out.
  Python 8720 passed, 2 skipped; .NET 7834 passed; conformance 5599/5599 in both. Version
  2026.11.19.66.
- 2026-11-19: The Braun-Blanquet coefficient (ADR 0440):
  `braun_blanquet_coefficient(truth, decision)` in `measurements` (C#
  `Measurements.BraunBlanquetCoefficient`): the shared 1s of two binary records over the
  larger count of 1.
  Python 8735 passed, 2 skipped; .NET 7848 passed; conformance 5611/5611 in both. Version
  2026.11.19.67.
- 2026-11-19: Loevinger's H (ADR 0441): `loevinger_h(truth, decision)` in `measurements`
  (C# `Measurements.LoevingerH`): the covariance of two binary records over the largest the
  counts of 1 allow.
  Python 8751 passed, 2 skipped; .NET 7863 passed; conformance 5624/5624 in both. Version
  2026.11.19.68.
- 2026-11-19: Michael's coefficient (ADR 0442): `michael_coefficient(truth, decision)` in
  `measurements` (C# `Measurements.MichaelCoefficient`): the cross-product difference of two
  binary records over the squared agreements and disagreements.
  Python 8766 passed, 2 skipped; .NET 7877 passed; conformance 5636/5636 in both. Version
  2026.11.19.69.
- 2026-11-19: The Pearson-Heron II coefficient (ADR 0443):
  `pearson_heron_ii(truth, decision)` in `measurements` (C# `Measurements.PearsonHeronII`):
  an approximation of the tetrachoric correlation of two binary records, `sin(π·Y/2)` of
  Yule's Y.
  Python 8781 passed, 2 skipped; .NET 7891 passed; conformance 5648/5648 in both. Version
  2026.11.19.70.
- 2026-11-19: Digby's H (ADR 0444): `digby_h(truth, decision)` in `measurements` (C#
  `Measurements.DigbyH`): Yule's form at power 3/4 for two binary records, between Yule's Y
  and Yule's Q.
  Python 8796 passed, 2 skipped; .NET 7905 passed; conformance 5660/5660 in both. Version
  2026.11.19.71.
- 2026-11-19: Cole's coefficient (ADR 0445): `cole_coefficient(truth, decision)` in
  `measurements` (C# `Measurements.ColeCoefficient`): the cross-product difference of two
  binary records over the extreme the counts of 1 allow on its side.
  Python 8814 passed, 2 skipped; .NET 7922 passed; conformance 5675/5675 in both. Version
  2026.11.19.72.
- 2026-11-19: Anderberg's D (ADR 0446): `anderberg_d(truth, decision)` in `measurements`
  (C# `Measurements.AnderbergD`): the gain in predicting each of two binary records from the
  other.
  Python 8829 passed, 2 skipped; .NET 7936 passed; conformance 5687/5687 in both. Version
  2026.11.19.73.
- 2026-11-19: Goodman and Kruskal's lambda (ADR 0447): `goodman_kruskal_lambda(truth,
  decision)` in `measurements` (C# `Measurements.GoodmanKruskalLambda`): the symmetric lambda
  of two binary records, the share of prediction errors removed.
  Python 8846 passed, 2 skipped; .NET 7952 passed; conformance 5701/5701 in both. Version
  2026.11.19.74.
- 2026-11-19: The Austin-Colwell coefficient (ADR 0448): `austin_colwell_coefficient(truth,
  decision)` in `measurements` (C# `Measurements.AustinColwellCoefficient`): the
  arcsine-transformed simple matching coefficient of two binary records.
  Python 8860 passed, 2 skipped; .NET 7965 passed; conformance 5712/5712 in both. Version
  2026.11.19.75.
- 2026-11-19: Fossum's coefficient (ADR 0449): `fossum_coefficient(truth, decision)` in
  `measurements` (C# `Measurements.FossumCoefficient`): `n·(TP − 1/2)²/(|A|·|B|)` for two
  binary records.
  Python 8877 passed, 2 skipped; .NET 7981 passed; conformance 5726/5726 in both. Version
  2026.11.19.76.
- 2026-11-19: Eyraud's coefficient (ADR 0450): `eyraud_coefficient(truth, decision)` in
  `measurements` (C# `Measurements.EyraudCoefficient`): the covariance of two binary records
  over the product of the four margins.
  Python 8893 passed, 2 skipped; .NET 7996 passed; conformance 5739/5739 in both. Version
  2026.11.19.77.
- 2026-11-19: Stiles' coefficient (ADR 0451): `stiles_coefficient(truth, decision)` in
  `measurements` (C# `Measurements.StilesCoefficient`): log10 of the continuity-corrected
  chi-square over n for two binary records.
  Python 8911 passed, 2 skipped; .NET 8013 passed; conformance 5754/5754 in both. Version
  2026.11.19.78.
- 2026-11-19: Mountford's coefficient (ADR 0452): `mountford_coefficient(truth, decision)`
  in `measurements` (C# `Measurements.MountfordCoefficient`): twice the shared 1s of two
  binary records over the products of the counts.
  Python 8928 passed, 2 skipped; .NET 8029 passed; conformance 5768/5768 in both. Version
  2026.11.19.79.
- 2026-11-19: Tarwid's coefficient (ADR 0453): `tarwid_coefficient(truth, decision)` in
  `measurements` (C# `Measurements.TarwidCoefficient`): the shared 1s of two binary records
  against chance, as a difference over a sum.
  Python 8946 passed, 2 skipped; .NET 8046 passed; conformance 5783/5783 in both. Version
  2026.11.19.80.
- 2026-11-20: The Hawkins-Dotson coefficient (ADR 0454): `hawkins_dotson_coefficient(truth,
  decision)` in `measurements` (C# `Measurements.HawkinsDotsonCoefficient`): the mean of the
  Jaccard indices of the 1s and of the 0s of two binary records.
  Python 8963 passed, 2 skipped; .NET 8062 passed; conformance 5797/5797 in both. Version
  2026.11.20.0.
- 2026-11-20: The Gower-Legendre coefficient (ADR 0455): `gower_legendre_coefficient(truth,
  decision)` in `measurements` (C# `Measurements.GowerLegendreCoefficient`): the matches of
  two binary records over the matches plus half the mismatches.
  Python 8979 passed, 2 skipped; .NET 8077 passed; conformance 5810/5810 in both. Version
  2026.11.20.1.
- 2026-11-20: Faith's coefficient (ADR 0456): `faith_coefficient(truth, decision)` in
  `measurements` (C# `Measurements.FaithCoefficient`): the shared 1s of two binary records
  plus half the shared 0s, over the length.
  Python 8996 passed, 2 skipped; .NET 8093 passed; conformance 5824/5824 in both. Version
  2026.11.20.2.
- 2026-11-20: The Consonni-Todeschini coefficient (ADR 0457):
  `consonni_todeschini_coefficient(truth, decision)` in `measurements` (C#
  `Measurements.ConsonniTodeschiniCoefficient`): the matches of two binary records on a log
  scale, `ln(1 + TP + TN) / ln(1 + n)`.
  Python 9014 passed, 2 skipped; .NET 8110 passed; conformance 5839/5839 in both. Version
  2026.11.20.3.
- 2026-11-20: The Maxwell-Pilliner coefficient (ADR 0458):
  `maxwell_pilliner_coefficient(truth, decision)` in `measurements` (C#
  `Measurements.MaxwellPillinerCoefficient`): the cross-product difference of two binary
  records over the sum of their variances.
  Python 9031 passed, 2 skipped; .NET 8126 passed; conformance 5853/5853 in both. Version
  2026.11.20.4.
- 2026-11-20: The fourth Sokal-Sneath coefficient (ADR 0459): `sokal_sneath_iv(truth,
  decision)` in `measurements` (C# `Measurements.SokalSneathIV`): the mean of the four
  conditional probabilities of agreement of two binary records.
  Python 9048 passed, 2 skipped; .NET 8142 passed; conformance 5867/5867 in both. Version
  2026.11.20.5.
- 2026-11-20: The fifth Sokal-Sneath coefficient (ADR 0460): `sokal_sneath_v(truth,
  decision)` in `measurements` (C# `Measurements.SokalSneathV`): the geometric mean of the
  four conditional probabilities of agreement of two binary records.
  Python 9065 passed, 2 skipped; .NET 8158 passed; conformance 5881/5881 in both. Version
  2026.11.20.6.
- 2026-11-20: The third Sokal-Sneath coefficient (ADR 0461): `sokal_sneath_iii(truth,
  decision)` in `measurements` (C# `Measurements.SokalSneathIII`): the matches of two binary
  records per mismatch.
  Python 9081 passed, 2 skipped; .NET 8173 passed; conformance 5894/5894 in both. Version
  2026.11.20.7.
- 2026-11-20: The first Kulczynski coefficient (ADR 0462): `kulczynski_i(truth, decision)`
  in `measurements` (C# `Measurements.KulczynskiI`): the shared 1s of two binary records per
  mismatch.
  Python 9096 passed, 2 skipped; .NET 8187 passed; conformance 5906/5906 in both. Version
  2026.11.20.8.
- 2026-11-20: The Gilbert-Wells coefficient (ADR 0463): `gilbert_wells_coefficient(truth,
  decision)` in `measurements` (C# `Measurements.GilbertWellsCoefficient`): the log of the
  lift of the shared 1s of two binary records.
  Python 9112 passed, 2 skipped; .NET 8202 passed; conformance 5919/5919 in both. Version
  2026.11.20.9.
- 2026-11-20: Binary mutual information (ADR 0464): `binary_mutual_information(truth,
  decision)` in `measurements` (C# `Measurements.BinaryMutualInformation`): the mutual
  information of the 2x2 table of two binary records, in nats.
  Python 9126 passed, 2 skipped; .NET 8215 passed; conformance 5930/5930 in both. Version
  2026.11.20.10.
- 2026-11-20: The Benini coefficient (ADR 0465): `benini_coefficient(truth, decision)` in
  `measurements` (C# `Measurements.BeniniCoefficient`): the excess of shared 1s of two
  binary records over chance as a share of its most.
  Python 9142 passed, 2 skipped; .NET 8230 passed; conformance 5943/5943 in both. Version
  2026.11.20.11.
- 2026-11-20: The Doolittle coefficient (ADR 0466): `doolittle_coefficient(truth, decision)`
  in `measurements` (C# `Measurements.DoolittleCoefficient`): the square of the phi
  coefficient of two binary records.
  Python 9158 passed, 2 skipped; .NET 8245 passed; conformance 5956/5956 in both. Version
  2026.11.20.12.
- 2026-11-20: The Rogot-Goldberg coefficient (ADR 0467): `rogot_goldberg_coefficient(truth,
  decision)` in `measurements` (C# `Measurements.RogotGoldbergCoefficient`): the mean of the
  Dice coefficients of the 1s and of the 0s of two binary records.
  Python 9174 passed, 2 skipped; .NET 8260 passed; conformance 5969/5969 in both. Version
  2026.11.20.13.
- 2026-11-20: The second Baroni-Urbani-Buser coefficient (ADR 0468):
  `baroni_urbani_buser_ii(truth, decision)` in `measurements` (C#
  `Measurements.BaroniUrbaniBuserII`): the first coefficient stretched to run from −1 to 1.
  Python 9189 passed, 2 skipped; .NET 8274 passed; conformance 5981/5981 in both. Version
  2026.11.20.14.
- 2026-11-20: Gower's coefficient (ADR 0469): `gower_coefficient(truth, decision)` in
  `measurements` (C# `Measurements.GowerCoefficient`): the matches of two binary records
  over the geometric mean of the margins.
  Python 9205 passed, 2 skipped; .NET 8289 passed; conformance 5994/5994 in both. Version
  2026.11.20.15.
- 2026-11-20: The Johnson coefficient (ADR 0470): `johnson_coefficient(truth, decision)` in
  `measurements` (C# `Measurements.JohnsonCoefficient`): the sum of the shares of each
  binary record's 1s that the other shares.
  Python 9220 passed, 2 skipped; .NET 8304 passed; conformance 6007/6007 in both. Version
  2026.11.20.16.
- 2026-11-20: The dispersion coefficient (ADR 0471): `dispersion_coefficient(truth,
  decision)` in `measurements` (C# `Measurements.DispersionCoefficient`): the covariance of
  two binary records as 0/1 values.
  Python 9234 passed, 2 skipped; .NET 8317 passed; conformance 6018/6018 in both. Version
  2026.11.20.17.
- 2026-11-20: The size difference (ADR 0472): `size_difference(truth, decision)` in
  `measurements` (C# `Measurements.SizeDifference`): the squared share of items where two
  binary records disagree.
  Python 9247 passed, 2 skipped; .NET 8330 passed; conformance 6029/6029 in both. Version
  2026.11.20.18.
- 2026-11-20: The shape difference (ADR 0473): `shape_difference(truth, decision)` in
  `measurements` (C# `Measurements.ShapeDifference`): the share of items where two binary
  records disagree less the squared imbalance of the two kinds of disagreement.
  Python 9260 passed, 2 skipped; .NET 8343 passed; conformance 6040/6040 in both. Version
  2026.11.20.19.
- 2026-11-20: The pattern difference (ADR 0474): `pattern_difference(truth, decision)` in
  `measurements` (C# `Measurements.PatternDifference`): four times the product of the
  shares of the two kinds of disagreement between two binary records.
  Python 9273 passed, 2 skipped; .NET 8356 passed; conformance 6051/6051 in both. Version
  2026.11.20.20.
- 2026-11-20: The variance dissimilarity (ADR 0475): `variance_dissimilarity(truth,
  decision)` in `measurements` (C# `Measurements.VarianceDissimilarity`): a quarter of the
  share of items where two binary records disagree.
  Python 9286 passed, 2 skipped; .NET 8369 passed; conformance 6062/6062 in both. Version
  2026.11.20.21.
- 2026-11-20: The Lance-Williams distance (ADR 0476): `lance_williams_distance(truth,
  decision)` in `measurements` (C# `Measurements.LanceWilliamsDistance`): 1 less the Dice
  coefficient of two binary records.
  Python 9300 passed, 2 skipped; .NET 8383 passed; conformance 6074/6074 in both. Version
  2026.11.20.22.
- 2026-11-20: The chord distance of two binary records (ADR 0477): `chord_distance(truth,
  decision)` in `measurements` (C# `Measurements.ChordDistance`): `sqrt(2·(1 − o))` with `o`
  the Ochiai coefficient.
  Python 9315 passed, 2 skipped; .NET 8398 passed; conformance 6087/6087 in both. Version
  2026.11.20.23.
- 2026-11-20: The chi-square statistic of two binary records (ADR 0478):
  `binary_chi_square(truth, decision)` in `measurements` (C# `Measurements.BinaryChiSquare`):
  Pearson's statistic of the 2x2 table, no continuity correction.
  Python 9331 passed, 2 skipped; .NET 8413 passed; conformance 6100/6100 in both. Version
  2026.11.20.24.
- 2026-11-20: McNemar's statistic (ADR 0479): `mcnemar_statistic(truth, decision)` in
  `measurements` (C# `Measurements.McNemarStatistic`): `(FN − FP)² / (FN + FP)` for two
  paired binary records, no continuity correction.
  Python 9345 passed, 2 skipped; .NET 8427 passed; conformance 6112/6112 in both. Version
  2026.11.20.25.
- 2026-11-20: The log odds ratio (ADR 0480): `log_odds_ratio(truth, decision)` in
  `measurements` (C# `Measurements.LogOddsRatio`): the natural log of the diagnostic odds
  ratio of two binary records.
  Python 9359 passed, 2 skipped; .NET 8441 passed; conformance 6124/6124 in both. Version
  2026.11.20.26.
- 2026-11-20: The G statistic of two binary records (ADR 0481): `binary_g_statistic(truth,
  decision)` in `measurements` (C# `Measurements.BinaryGStatistic`): the log-likelihood
  ratio statistic of the 2x2 table, 2n times the mutual information.
  Python 9372 passed, 2 skipped; .NET 8454 passed; conformance 6135/6135 in both. Version
  2026.11.20.27.
- 2026-11-20: The positive likelihood ratio (ADR 0482): `positive_likelihood_ratio(truth,
  decision)` in `measurements` (C# `Measurements.PositiveLikelihoodRatio`): the true
  positive rate over the false positive rate.
  Python 9387 passed, 2 skipped; .NET 8469 passed; conformance 6148/6148 in both. Version
  2026.11.20.28.
- 2026-11-20: The negative likelihood ratio (ADR 0483): `negative_likelihood_ratio(truth,
  decision)` in `measurements` (C# `Measurements.NegativeLikelihoodRatio`): the false
  negative rate over the true negative rate.
  Python 9402 passed, 2 skipped; .NET 8484 passed; conformance 6161/6161 in both. Version
  2026.11.20.29.
- 2026-11-20: The relative risk (ADR 0484): `relative_risk(truth, decision)` in
  `measurements` (C# `Measurements.RelativeRisk`): the risk ratio of two binary records,
  the decision as the exposure.
  Python 9417 passed, 2 skipped; .NET 8499 passed; conformance 6174/6174 in both. Version
  2026.11.20.30.
- 2026-11-20: The attributable fraction (ADR 0485): `attributable_fraction(truth, decision)`
  in `measurements` (C# `Measurements.AttributableFraction`): `(RR − 1) / RR` among the
  exposed, the decision as the exposure.
  Python 9432 passed, 2 skipped; .NET 8514 passed; conformance 6187/6187 in both. Version
  2026.11.20.31.
- 2026-11-20: The population attributable fraction (ADR 0486):
  `population_attributable_fraction(truth, decision)` in `measurements` (C#
  `Measurements.PopulationAttributableFraction`): the share of truth 1s owed to the
  exposure, the decision as the exposure.
  Python 9447 passed, 2 skipped; .NET 8529 passed; conformance 6200/6200 in both. Version
  2026.11.20.32.
- 2026-11-20: The prevalence threshold (ADR 0487): `prevalence_threshold(truth, decision)`
  in `measurements` (C# `Measurements.PrevalenceThreshold`): the prevalence below which a
  binary test's positive predictive value falls away fastest.
  Python 9462 passed, 2 skipped; .NET 8544 passed; conformance 6213/6213 in both. Version
  2026.11.20.33.
- 2026-11-20: The frequency bias (ADR 0488): `frequency_bias(truth, decision)` in
  `measurements` (C# `Measurements.FrequencyBias`): the decision's 1s over the truth's.
  Python 9476 passed, 2 skipped; .NET 8558 passed; conformance 6225/6225 in both. Version
  2026.11.20.34.
- 2026-11-20: The extreme dependency score (ADR 0489): `extreme_dependency_score(truth,
  decision)` in `measurements` (C# `Measurements.ExtremeDependencyScore`): a skill score for
  rare events.
  Python 9491 passed, 2 skipped; .NET 8573 passed; conformance 6238/6238 in both. Version
  2026.11.20.35.
- 2026-11-20: The extremal dependence index (ADR 0490): `extremal_dependence_index(truth,
  decision)` in `measurements` (C# `Measurements.ExtremalDependenceIndex`): a rare-event
  skill score from the hit and false alarm rates.
  Python 9508 passed, 2 skipped; .NET 8590 passed; conformance 6253/6253 in both. Version
  2026.11.20.36.
- 2026-11-20: The symmetric extremal dependence index (ADR 0491):
  `symmetric_extremal_dependence_index(truth, decision)` in `measurements` (C#
  `Measurements.SymmetricExtremalDependenceIndex`): the extremal dependence index made
  symmetric under complementing both records.
  Python 9526 passed, 2 skipped; .NET 8608 passed; conformance 6269/6269 in both. Version
  2026.11.20.37.
- 2026-11-20: The tetrachoric approximation (ADR 0492): `tetrachoric_approximation(truth,
  decision)` in `measurements` (C# `Measurements.TetrachoricApproximation`): Pearson's
  cosine approximation to the tetrachoric correlation.
  Python 9541 passed, 2 skipped; .NET 8623 passed; conformance 6282/6282 in both. Version
  2026.11.20.38.
- 2026-11-20: The standard error of the log odds ratio (ADR 0493):
  `log_odds_ratio_standard_error(truth, decision)` in `measurements` (C#
  `Measurements.LogOddsRatioStandardError`): Woolf's large-sample standard error.
  Python 9556 passed, 2 skipped; .NET 8638 passed; conformance 6295/6295 in both. Version
  2026.11.20.39.
- 2026-11-20: The Haldane log odds ratio (ADR 0494): `haldane_log_odds_ratio(truth,
  decision)` in `measurements` (C# `Measurements.HaldaneLogOddsRatio`): the log odds ratio
  with a half added to every cell, defined for every table.
  Python 9568 passed, 2 skipped; .NET 8650 passed; conformance 6305/6305 in both. Version
  2026.11.20.40.
- 2026-11-20: The standard error of Yule's Q (ADR 0495): `yule_q_standard_error(truth,
  decision)` in `measurements` (C# `Measurements.YuleQStandardError`): the delta-method
  standard error of Yule's Q.
  Python 9583 passed, 2 skipped; .NET 8665 passed; conformance 6318/6318 in both. Version
  2026.11.20.41.
- 2026-11-20: The standard error of Yule's Y (ADR 0496): `yule_y_standard_error(truth,
  decision)` in `measurements` (C# `Measurements.YuleYStandardError`): the delta-method
  standard error of Yule's Y.
  Python 9598 passed, 2 skipped; .NET 8680 passed; conformance 6331/6331 in both. Version
  2026.11.20.42.
- 2026-11-20: The standard error of the Haldane log odds ratio (ADR 0497):
  `haldane_log_odds_ratio_standard_error(truth, decision)` in `measurements` (C#
  `Measurements.HaldaneLogOddsRatioStandardError`): Woolf's standard error on the cells
  with a half added, defined for every table.
  Python 9609 passed, 2 skipped; .NET 8691 passed; conformance 6340/6340 in both. Version
  2026.11.20.43.
- 2026-11-20: The Wald z of the log odds ratio (ADR 0498): `log_odds_ratio_wald_z(truth,
  decision)` in `measurements` (C# `Measurements.LogOddsRatioWaldZ`): the log odds ratio
  over its standard error.
  Python 9624 passed, 2 skipped; .NET 8706 passed; conformance 6353/6353 in both. Version
  2026.11.20.44.
- 2026-11-20: The standard error of the log relative risk (ADR 0499):
  `log_relative_risk_standard_error(truth, decision)` in `measurements` (C#
  `Measurements.LogRelativeRiskStandardError`): the delta-method standard error of the log
  of the relative risk.
  Python 9637 passed, 2 skipped; .NET 8719 passed; conformance 6364/6364 in both. Version
  2026.11.20.45.
- 2026-11-20: The Wald z of the log relative risk (ADR 0500): `log_relative_risk_wald_z(truth,
  decision)` in `measurements` (C# `Measurements.LogRelativeRiskWaldZ`): the log relative
  risk over its standard error.
  Python 9651 passed, 2 skipped; .NET 8733 passed; conformance 6376/6376 in both. Version
  2026.11.20.46.
- 2026-11-20: The risk difference (ADR 0501): `risk_difference(truth, decision)` in
  `measurements` (C# `Measurements.RiskDifference`): the share of truth 1s where the
  decision is 1 minus the share where it is 0.
  Python 9665 passed, 2 skipped; .NET 8747 passed; conformance 6388/6388 in both. Version
  2026.11.20.47.
- 2026-11-20: The standard error of the risk difference (ADR 0502):
  `risk_difference_standard_error(truth, decision)` in `measurements` (C#
  `Measurements.RiskDifferenceStandardError`): the large-sample standard error of the risk
  difference.
  Python 9678 passed, 2 skipped; .NET 8760 passed; conformance 6399/6399 in both. Version
  2026.11.20.48.
- 2026-11-20: The Wald z of the risk difference (ADR 0503): `risk_difference_wald_z(truth,
  decision)` in `measurements` (C# `Measurements.RiskDifferenceWaldZ`): the risk difference
  over its standard error.
  Python 9692 passed, 2 skipped; .NET 8774 passed; conformance 6411/6411 in both. Version
  2026.11.20.49.
- 2026-11-20: The number needed to treat (ADR 0504): `number_needed_to_treat(truth,
  decision)` in `measurements` (C# `Measurements.NumberNeededToTreat`): the reciprocal of
  the risk difference.
  Python 9706 passed, 2 skipped; .NET 8788 passed; conformance 6423/6423 in both. Version
  2026.11.20.50.
- 2026-11-20: The relative risk reduction (ADR 0505): `relative_risk_reduction(truth,
  decision)` in `measurements` (C# `Measurements.RelativeRiskReduction`): one minus the
  relative risk.
  Python 9720 passed, 2 skipped; .NET 8802 passed; conformance 6435/6435 in both. Version
  2026.11.20.51.
- 2026-11-20: Cohen's h (ADR 0506): `cohen_h(truth, decision)` in `measurements` (C#
  `Measurements.CohenH`): the difference of the arcsine square root transforms of the
  two shares.
  Python 9734 passed, 2 skipped; .NET 8816 passed; conformance 6447/6447 in both. Version
  2026.11.20.52.
- 2026-11-20: The standard error of Cohen's h (ADR 0507): `cohen_h_standard_error(truth,
  decision)` in `measurements` (C# `Measurements.CohenHStandardError`):
  `√(1/(TP + FP) + 1/(FN + TN))`.
  Python 9747 passed, 2 skipped; .NET 8829 passed; conformance 6458/6458 in both. Version
  2026.11.20.53.
- 2026-11-20: The Wald z of Cohen's h (ADR 0508): `cohen_h_wald_z(truth, decision)` in
  `measurements` (C# `Measurements.CohenHWaldZ`): Cohen's h over its standard error.
  Python 9761 passed, 2 skipped; .NET 8843 passed; conformance 6470/6470 in both. Version
  2026.11.20.54.
- 2026-11-20: The log relative risk (ADR 0509): `log_relative_risk(truth, decision)` in
  `measurements` (C# `Measurements.LogRelativeRisk`): the natural logarithm of the relative
  risk.
  Python 9775 passed, 2 skipped; .NET 8857 passed; conformance 6482/6482 in both. Version
  2026.11.20.55.
- 2026-11-20: The Gini coefficient (ADR 0510): `gini_coefficient(samples)` in
  `measurements` (C# `Measurements.GiniCoefficient`): the mean absolute difference over
  all ordered pairs over twice the mean.
  Python 9792 passed, 2 skipped; .NET 8872 passed; conformance 6493/6493 in both. Version
  2026.11.20.56.
- 2026-11-20: The Theil index (ADR 0511): `theil_index(samples)` in `measurements`
  (C# `Measurements.TheilIndex`): `(1/n)·Σ (x/μ)·ln(x/μ)`, from 0 to `ln n`.
  Python 9808 passed, 2 skipped; .NET 8886 passed; conformance 6503/6503 in both. Version
  2026.11.20.57.
- 2026-11-20: The Hoover index (ADR 0512): `hoover_index(samples)` in `measurements`
  (C# `Measurements.HooverIndex`): `Σ |x − μ| / (2·Σ x)`, from 0 to `1 − 1/n`.
  Python 9825 passed, 2 skipped; .NET 8901 passed; conformance 6514/6514 in both. Version
  2026.11.20.58.
- 2026-11-20: The coefficient of variation (ADR 0513): `coefficient_of_variation(samples)`
  in `measurements` (C# `Measurements.CoefficientOfVariation`): the population standard
  deviation over the mean.
  Python 9842 passed, 2 skipped; .NET 8915 passed; conformance 6525/6525 in both. Version
  2026.11.20.59.
- 2026-11-20: The mean log deviation (ADR 0514): `mean_log_deviation(samples)` in
  `measurements` (C# `Measurements.MeanLogDeviation`): `(1/n)·Σ ln(μ/x)`, the Theil L
  index.
  Python 9858 passed, 2 skipped; .NET 8928 passed; conformance 6535/6535 in both. Version
  2026.11.20.60.
- 2026-11-20: The Atkinson index (ADR 0515): `atkinson_index(samples, epsilon)` in
  `measurements` (C# `Measurements.AtkinsonIndex`): one less the power mean of order
  `1 − ε` over the mean.
  Python 9877 passed, 2 skipped; .NET 8943 passed; conformance 6547/6547 in both. Version
  2026.11.20.61.
- 2026-11-20: The generalized entropy index (ADR 0516): `generalized_entropy_index(samples,
  alpha)` in `measurements` (C# `Measurements.GeneralizedEntropyIndex`): the mean log
  deviation at `α = 0`, the Theil index at `α = 1`.
  Python 9894 passed, 2 skipped; .NET 8957 passed; conformance 6558/6558 in both. Version
  2026.11.20.62.
- 2026-11-20: The Lorenz curve (ADR 0517): `lorenz_curve(samples)` in `measurements`
  (C# `Measurements.LorenzCurve`): the `n + 1` running shares of the sorted values.
  Python 9910 passed, 2 skipped; .NET 8970 passed; conformance 6568/6568 in both. Version
  2026.11.20.63.
- 2026-11-20: The Palma ratio (ADR 0518): `palma_ratio(samples)` in `measurements`
  (C# `Measurements.PalmaRatio`): the share of the largest 10% over the share of the
  smallest 40%, from the Lorenz curve joined by straight lines.
  Python 9928 passed, 2 skipped; .NET 8984 passed; conformance 6579/6579 in both. Version
  2026.11.20.64.
- 2026-11-20: The quintile share ratio (ADR 0519): `quintile_share_ratio(samples)` in
  `measurements` (C# `Measurements.QuintileShareRatio`): the share of the largest 20% over
  the share of the smallest 20%, from the Lorenz curve joined by straight lines.
  Python 9946 passed, 2 skipped; .NET 8998 passed; conformance 6590/6590 in both. Version
  2026.11.20.65.
- 2026-11-20: The Bonferroni index (ADR 0520): `bonferroni_index(samples)` in
  `measurements` (C# `Measurements.BonferroniIndex`): the mean gap between the mean and
  the mean of the `k` smallest, `k < n`, over the mean.
  Python 9964 passed, 2 skipped; .NET 9012 passed; conformance 6601/6601 in both. Version
  2026.11.20.66.
- 2026-11-20: The Zenga index (ADR 0521): `zenga_index(samples)` in `measurements`
  (C# `Measurements.ZengaIndex`): the mean gap between the means of the larger and the
  smaller part at each split, over the larger.
  Python 9982 passed, 2 skipped; .NET 9026 passed; conformance 6612/6612 in both. Version
  2026.11.20.67.
- 2026-11-20: The Wolfson polarization index (ADR 0522): `wolfson_index(samples)` in
  `measurements` (C# `Measurements.WolfsonIndex`): `2·(μ/m)·(1 − 2·L(1/2) − G)` from the
  median, the Lorenz curve joined by straight lines and the Gini coefficient.
  Python 10000 passed, 2 skipped; .NET 9040 passed; conformance 6623/6623 in both. Version
  2026.11.20.68.
- 2026-11-21: The Herfindahl index (ADR 0523): `herfindahl_index(samples)` in
  `measurements` (C# `Measurements.HerfindahlIndex`): the sum of the squared shares of the
  total.
  Python 10016 passed, 2 skipped; .NET 9053 passed; conformance 6633/6633 in both. Version
  2026.11.21.0.
- 2026-11-21: The concentration ratio (ADR 0524): `concentration_ratio(samples, k)` in
  `measurements` (C# `Measurements.ConcentrationRatio`): the share of the total held by the
  `k` largest values.
  Python 10038 passed, 2 skipped; .NET 9068 passed; conformance 6645/6645 in both. Version
  2026.11.21.1.
- 2026-11-21: The Hall–Tideman index (ADR 0525): `hall_tideman_index(samples)` in
  `measurements` (C# `Measurements.HallTidemanIndex`): one over twice the rank-weighted sum
  of the shares ranked from the largest, less 1.
  Python 10054 passed, 2 skipped; .NET 9081 passed; conformance 6655/6655 in both. Version
  2026.11.21.2.
- 2026-11-21: The Kwoka dominance index (ADR 0526): `kwoka_dominance_index(samples)` in
  `measurements` (C# `Measurements.KwokaDominanceIndex`): the sum of the squared gaps
  between neighbouring shares ranked from the largest.
  Python 10071 passed, 2 skipped; .NET 9095 passed; conformance 6666/6666 in both. Version
  2026.11.21.3.
- 2026-11-21: The Hannah–Kay index (ADR 0527): `hannah_kay_index(samples, alpha)` in
  `measurements` (C# `Measurements.HannahKayIndex`): the numbers equivalent of the shares,
  `(Σ sᵢ^α)^(1/(1 − α))`, `exp(−Σ sᵢ ln sᵢ)` at `α = 1`.
  Python 10097 passed, 2 skipped; .NET 9114 passed; conformance 6682/6682 in both. Version
  2026.11.21.4.
- 2026-11-21: Pielou's evenness (ADR 0528): `pielou_evenness(samples)` in `measurements`
  (C# `Measurements.PielouEvenness`): the Shannon entropy of the shares over `ln n`.
  Python 10116 passed, 2 skipped; .NET 9129 passed; conformance 6694/6694 in both. Version
  2026.11.21.5.
- 2026-11-21: The Gini–Simpson index (ADR 0529): `simpson_diversity(samples)` in
  `measurements` (C# `Measurements.SimpsonDiversity`): one less the sum of the squared
  shares.
  Python 10133 passed, 2 skipped; .NET 9143 passed; conformance 6705/6705 in both. Version
  2026.11.21.6.
- 2026-11-21: The Berger–Parker index (ADR 0530): `berger_parker_index(samples)` in
  `measurements` (C# `Measurements.BergerParkerIndex`): the largest share of the total.
  Python 10151 passed, 2 skipped; .NET 9158 passed; conformance 6717/6717 in both. Version
  2026.11.21.7.
- 2026-11-21: Heip's evenness (ADR 0531): `heip_evenness(samples)` in `measurements`
  (C# `Measurements.HeipEvenness`): the exponential of the Shannon entropy of the shares,
  less 1, over `n − 1`.
  Python 10170 passed, 2 skipped; .NET 9173 passed; conformance 6729/6729 in both. Version
  2026.11.21.8.
- 2026-11-21: Simpson's evenness (ADR 0532): `simpson_evenness(samples)` in
  `measurements` (C# `Measurements.SimpsonEvenness`): one over `n` times the sum of the
  squared shares.
  Python 10187 passed, 2 skipped; .NET 9187 passed; conformance 6740/6740 in both. Version
  2026.11.21.9.
- 2026-11-21: Camargo's evenness (ADR 0533): `camargo_evenness(samples)` in
  `measurements` (C# `Measurements.CamargoEvenness`): one less the sum of the gaps between
  every pair of shares over `n`.
  Python 10204 passed, 2 skipped; .NET 9201 passed; conformance 6751/6751 in both. Version
  2026.11.21.10.
- 2026-11-21: The Smith–Wilson evenness (ADR 0534): `smith_wilson_evenness(samples)` in
  `measurements` (C# `Measurements.SmithWilsonEvenness`): `E_var`, one less `2/π` times
  the arctangent of the variance of the logarithms.
  Python 10220 passed, 2 skipped; .NET 9214 passed; conformance 6761/6761 in both. Version
  2026.11.21.11.
- 2026-11-21: Bulla's evenness (ADR 0535): `bulla_evenness(samples)` in `measurements`
  (C# `Measurements.BullaEvenness`): the overlap of the shares with equal shares,
  rescaled from 0 to 1.
  Python 10239 passed, 2 skipped; .NET 9229 passed; conformance 6773/6773 in both. Version
  2026.11.21.12.
- 2026-11-21: The Hill ratio evenness (ADR 0536): `hill_ratio_evenness(samples)` in
  `measurements` (C# `Measurements.HillRatioEvenness`): `E₂,₁`, the Hill number of order 2
  over that of order 1.
  Python 10256 passed, 2 skipped; .NET 9243 passed; conformance 6784/6784 in both. Version
  2026.11.21.13.
- 2026-11-21: Alatalo's evenness (ADR 0537): `alatalo_evenness(samples)` in
  `measurements` (C# `Measurements.AlataloEvenness`): `F₂,₁ = (N₂ − 1)/(N₁ − 1)` from the
  Hill numbers.
  Python 10276 passed, 2 skipped; .NET 9258 passed; conformance 6796/6796 in both. Version
  2026.11.21.14.
- 2026-11-21: Sheldon's evenness (ADR 0538): `sheldon_evenness(samples)` in
  `measurements` (C# `Measurements.SheldonEvenness`): the exponential of the Shannon
  entropy of the shares over `n`.
  Python 10294 passed, 2 skipped; .NET 9273 passed; conformance 6808/6808 in both. Version
  2026.11.21.15.
- 2026-11-21: The McIntosh dominance (ADR 0539): `mcintosh_dominance(samples)` in
  `measurements` (C# `Measurements.McIntoshDominance`): `(N − U)/(N − √N)` from the total
  and the Euclidean length of the record.
  Python 10315 passed, 2 skipped; .NET 9290 passed; conformance 6822/6822 in both. Version
  2026.11.21.16.
- 2026-11-21: The McIntosh evenness (ADR 0540): `mcintosh_evenness(samples)` in
  `measurements` (C# `Measurements.McIntoshEvenness`): `(N − U)/(N − N/√n)`, the McIntosh
  numerator over its largest value.
  Python 10335 passed, 2 skipped; .NET 9306 passed; conformance 6835/6835 in both. Version
  2026.11.21.17.
- 2026-11-21: Menhinick's index (ADR 0541): `menhinick_index(samples)` in `measurements`
  (C# `Measurements.MenhinickIndex`): the count of values above 0 over the square root of
  the total.
  Python 10353 passed, 2 skipped; .NET 9321 passed; conformance 6847/6847 in both. Version
  2026.11.21.18.
- 2026-11-21: Margalef's index (ADR 0542): `margalef_index(samples)` in `measurements`
  (C# `Measurements.MargalefIndex`): one less than the count of values above 0 over the
  logarithm of the total.
  Python 10376 passed, 2 skipped; .NET 9339 passed; conformance 6862/6862 in both. Version
  2026.11.21.19.
- 2026-11-21: Gleason's index (ADR 0543): `gleason_index(samples)` in `measurements`
  (C# `Measurements.GleasonIndex`): the count of values above 0 over the logarithm of the
  total.
  Python 10399 passed, 2 skipped; .NET 9357 passed; conformance 6877/6877 in both. Version
  2026.11.21.20.
- 2026-11-21: Good's coverage (ADR 0544): `goods_coverage(samples)` in `measurements`
  (C# `Measurements.GoodsCoverage`): one less the count of values equal to 1 over the
  total.
  Python 10417 passed, 2 skipped; .NET 9372 passed; conformance 6889/6889 in both. Version
  2026.11.21.21.
- 2026-11-21: The Chao1 richness (ADR 0545): `chao1_richness(samples)` in `measurements`
  (C# `Measurements.Chao1Richness`): the bias-corrected `k + F₁(F₁ − 1)/(2(F₂ + 1))`.
  Python 10435 passed, 2 skipped; .NET 9387 passed; conformance 6901/6901 in both. Version
  2026.11.21.22.
- 2026-11-21: The Brillouin index (ADR 0546): `brillouin_index(samples)` in
  `measurements` (C# `Measurements.BrillouinIndex`): `(ln N! − Σ ln xᵢ!)/N` for whole-number
  counts.
  Python 10457 passed, 2 skipped; .NET 9404 passed; conformance 6915/6915 in both. Version
  2026.11.21.23.
- 2026-11-21: The Brillouin evenness (ADR 0547): `brillouin_evenness(samples)` in
  `measurements` (C# `Measurements.BrillouinEvenness`): the Brillouin index over its value
  for the most even whole-number counts.
  Python 10480 passed, 2 skipped; .NET 9422 passed; conformance 6930/6930 in both. Version
  2026.11.21.24.
- 2026-11-21: Hurlbert's PIE (ADR 0548): `hurlbert_pie(samples)` in `measurements` (C#
  `Measurements.HurlbertPie`): the Gini–Simpson index with the finite sample correction
  `N/(N − 1)`.
  Python 10501 passed, 2 skipped; .NET 9438 passed; conformance 6943/6943 in both. Version
  2026.11.21.25.
- 2026-11-21: Strong's dominance (ADR 0549): `strong_dominance(samples)` in
  `measurements` (C# `Measurements.StrongDominance`): the largest gap of the
  largest-first Lorenz curve above the line of equal shares.
  Python 10519 passed, 2 skipped; .NET 9453 passed; conformance 6955/6955 in both. Version
  2026.11.21.26.
- 2026-11-21: Fisher's alpha (ADR 0550): `fisher_alpha(samples)` in `measurements` (C#
  `Measurements.FisherAlpha`): the log-series `α` with `k = α ln(1 + N/α)`, by a bracketed
  geometric bisection run step for step in both languages.
  Python 10545 passed, 2 skipped; .NET 9472 passed; conformance 6971/6971 in both. Version
  2026.11.21.27.
- 2026-11-21: The ACE richness (ADR 0551): `ace_richness(samples)` in `measurements` (C#
  `Measurements.AceRichness`): Chao and Lee's abundance-based coverage estimator with the
  rare group cut off at 10.
  Python 10569 passed, 2 skipped; .NET 9490 passed; conformance 6986/6986 in both. Version
  2026.11.21.28.
- 2026-11-21: The rarefied richness (ADR 0552): `rarefied_richness(samples, size)` in
  `measurements` (C# `Measurements.RarefiedRichness`): Hurlbert's expected count of kinds
  in `size` individuals drawn without replacement.
  Python 10596 passed, 2 skipped; .NET 9509 passed; conformance 7002/7002 in both. Version
  2026.11.21.29.
- 2026-11-21: The Chao–Jost coverage (ADR 0553): `chao_jost_coverage(samples)` in
  `measurements` (C# `Measurements.ChaoJostCoverage`): Good's coverage corrected with the
  doubletons.
  Python 10617 passed, 2 skipped; .NET 9526 passed; conformance 7016/7016 in both. Version
  2026.11.21.30.
- 2026-11-21: The Chao–Shen entropy (ADR 0554): `chao_shen_entropy(samples)` in
  `measurements` (C# `Measurements.ChaoShenEntropy`): the coverage-adjusted
  Horvitz–Thompson estimate of the Shannon entropy, in nats.
  Python 10638 passed, 2 skipped; .NET 9542 passed; conformance 7029/7029 in both. Version
  2026.11.21.31.
- 2026-11-21: The Miller–Madow entropy (ADR 0555): `miller_madow_entropy(samples)` in
  `measurements` (C# `Measurements.MillerMadowEntropy`): the plug-in Shannon entropy in
  nats plus the bias term `(k − 1)/(2N)`.
  Python 10658 passed, 2 skipped; .NET 9558 passed; conformance 7042/7042 in both. Version
  2026.11.21.32.
- 2026-11-21: Hutcheson's variance (ADR 0556): `hutcheson_variance(samples)` in
  `measurements` (C# `Measurements.HutchesonVariance`): the large-sample variance of the
  plug-in Shannon entropy.
  Python 10679 passed, 2 skipped; .NET 9574 passed; conformance 7055/7055 in both. Version
  2026.11.21.33.
- 2026-11-21: Hutcheson's t (ADR 0557): `hutcheson_t(a, b)` in `measurements` (C#
  `Measurements.HutchesonT`): the difference of two plug-in Shannon entropies over the
  root of the summed Hutcheson variances.
  Python 10694 passed, 2 skipped; .NET 9590 passed; conformance 7068/7068 in both. Version
  2026.11.21.34.
- 2026-11-21: The jackknife Shannon entropy (ADR 0558): `jackknife_entropy(samples)` in
  `measurements` (C# `Measurements.JackknifeEntropy`): Zahl's jackknife over individuals
  of the plug-in Shannon entropy, in nats.
  Python 10716 passed, 2 skipped; .NET 9606 passed; conformance 7081/7081 in both. Version
  2026.11.21.35.
- 2026-11-21: The Grassberger entropy (ADR 0559): `grassberger_entropy(samples)` in
  `measurements` (C# `Measurements.GrassbergerEntropy`): Grassberger's 2003
  digamma-based estimate of the Shannon entropy, in nats.
  Python 10737 passed, 2 skipped; .NET 9622 passed; conformance 7094/7094 in both. Version
  2026.11.21.36.
- 2026-11-21: The Bonachela entropy (ADR 0560): `bonachela_entropy(samples)` in
  `measurements` (C# `Measurements.BonachelaEntropy`): the balanced small-sample entropy
  estimate of Bonachela, Hinrichsen and Muñoz, in nats.
  Python 10758 passed, 2 skipped; .NET 9638 passed; conformance 7107/7107 in both. Version
  2026.11.21.37.
- 2026-11-21: Zhang's entropy (ADR 0561): `zhang_entropy(samples)` in `measurements` (C#
  `Measurements.ZhangEntropy`): Zhang's 2012 estimate of the Shannon entropy, in nats.
  Python 10781 passed, 2 skipped; .NET 9655 passed; conformance 7121/7121 in both. Version
  2026.11.21.38.
- 2026-11-21: The Chao–Wang–Jost entropy (ADR 0562): `chao_wang_jost_entropy(samples)` in
  `measurements` (C# `Measurements.ChaoWangJostEntropy`): the seen kinds through Zhang's
  series, the unseen through the singletons and doubletons, in nats.
  Python 10806 passed, 2 skipped; .NET 9674 passed; conformance 7137/7137 in both. Version
  2026.11.21.39.
- 2026-11-21: The Hill number (ADR 0563): `hill_number(samples, order)` in `measurements`
  (C# `Measurements.HillNumber`): the effective number of kinds of order `q`, with
  cancellation-free forms near `q = 1` and for large `q`.
  Python 10832 passed, 2 skipped; .NET 9694 passed; conformance 7153/7153 in both. Version
  2026.11.21.40.
- 2026-11-21: Hill evenness (ADR 0564): `hill_evenness(samples, order)` in `measurements`
  (C# `Measurements.HillEvenness`): the Hill number of order `q` over the count of values
  above 0.
  Python 10852 passed, 2 skipped; .NET 9711 passed; conformance 7167/7167 in both. Version
  2026.11.21.41.
- 2026-11-21: The Patil–Taillie diversity (ADR 0565): `patil_taillie_diversity(samples,
  beta)` in `measurements` (C# `Measurements.PatilTaillieDiversity`): `(1 − Σ pᵢ^{β+1})/β`,
  the Shannon entropy at `β = 0`, without cancellation near 0.
  Python 10875 passed, 2 skipped; .NET 9729 passed; conformance 7182/7182 in both. Version
  2026.11.21.42.
- 2026-11-21: The Rényi diversity of counts (ADR 0566): `renyi_diversity(samples, order)` in
  `measurements` (C# `Measurements.RenyiDiversity`): the log of the Hill number, in nats,
  through the same forms without the outer `exp`.
  Python 10898 passed, 2 skipped; .NET 9749 passed; conformance 7199/7199 in both. Version
  2026.11.21.43.
- 2026-11-22: Rényi evenness (ADR 0567): `renyi_evenness(samples, order)` in `measurements`
  (C# `Measurements.RenyiEvenness`): the Rényi diversity of counts over `ln K`. Also fixed the
  Hill evenness generator, which reseeded its random case with 563 while saying 564.
  Python 10919 passed, 2 skipped; .NET 9767 passed; conformance 7214/7214 in both. Version
  2026.11.22.0.
- 2026-11-22: The Tsallis diversity of counts (ADR 0568): `tsallis_diversity(samples, order)`
  in `measurements` (C# `Measurements.TsallisDiversity`): `(1 − Σ pᵢ^q)/(q − 1)` on
  abundances, the Shannon entropy at `q = 1`, without cancellation near 1.
  Python 10942 passed, 2 skipped; .NET 9785 passed; conformance 7229/7229 in both. Version
  2026.11.22.1.
- 2026-11-22: Tsallis evenness (ADR 0569): `tsallis_evenness(samples, order)` in
  `measurements` (C# `Measurements.TsallisEvenness`): the Tsallis diversity of counts over its
  value for `K` equal shares.
  Python 10963 passed, 2 skipped; .NET 9803 passed; conformance 7244/7244 in both. Version
  2026.11.22.2.
- 2026-11-22: The Sharma–Mittal diversity of counts (ADR 0570):
  `sharma_mittal_diversity(samples, order, degree)` in `measurements` (C#
  `Measurements.SharmaMittalDiversity`): `expm1((1 − r) R_q)/(1 − r)`, joining the Rényi
  (`r = 1`) and Tsallis (`r = q`) diversities of counts.
  Python 10986 passed, 2 skipped; .NET 9821 passed; conformance 7259/7259 in both. Version
  2026.11.22.3.
- 2026-11-22: Pianka's niche overlap (ADR 0571): `pianka_overlap(x, y)` in `measurements`
  (C# `Measurements.PiankaOverlap`): `Σ pᵢqᵢ/√(Σ pᵢ² Σ qᵢ²)`, each record scaled by its largest
  value first so huge values cannot overflow.
  Python 11007 passed, 2 skipped; .NET 9837 passed; conformance 7272/7272 in both. Version
  2026.11.22.4.
- 2026-11-22: The proportional similarity (ADR 0572): `czekanowski_similarity(x, y)` in
  `measurements` (C# `Measurements.CzekanowskiSimilarity`): `Σ min(pᵢ, qᵢ)` over the shares of
  two records, scaled first so huge totals cannot overflow.
  Python 11028 passed, 2 skipped; .NET 9853 passed; conformance 7285/7285 in both. Version
  2026.11.22.5.
- 2026-11-22: The Morisita–Horn overlap (ADR 0573): `morisita_horn_overlap(x, y)` in
  `measurements` (C# `Measurements.MorisitaHornOverlap`): `2 Σ pᵢqᵢ/(Σ pᵢ² + Σ qᵢ²)` over the
  shares of two records, scaled first so nothing overflows.
  Python 11049 passed, 2 skipped; .NET 9869 passed; conformance 7298/7298 in both. Version
  2026.11.22.6.
- 2026-11-22: Horn's information overlap (ADR 0574): `horn_overlap(x, y)` in `measurements`
  (C# `Measurements.HornOverlap`): Horn's `R₀` on the values, each term in a log1p form so
  nothing cancels, scaled first so totals cannot overflow.
  Python 11070 passed, 2 skipped; .NET 9885 passed; conformance 7311/7311 in both. Version
  2026.11.22.7.
- 2026-11-22: Whittaker's beta of two records (ADR 0575): `whittaker_beta(x, y)` in
  `measurements` (C# `Measurements.WhittakerBeta`): `(b + c)/(2a + b + c)` on presence, one
  less the Sørensen similarity.
  Python 11090 passed, 2 skipped; .NET 9900 passed; conformance 7323/7323 in both. Version
  2026.11.22.8.
- 2026-11-22: Simpson's beta of two records (ADR 0576): `simpson_beta(x, y)` in
  `measurements` (C# `Measurements.SimpsonBeta`): turnover alone, `min(b, c)/(a + min(b, c))`
  on presence, 0 for nested records.
  Python 11111 passed, 2 skipped; .NET 9917 passed; conformance 7336/7336 in both. Version
  2026.11.22.9.
- 2026-11-22: The nestedness part of the Sørensen dissimilarity (ADR 0577):
  `nestedness_beta(x, y)` in `measurements` (C# `Measurements.NestednessBeta`): Whittaker's
  beta less Simpson's beta, as one division of exact integers.
  Python 11132 passed, 2 skipped; .NET 9934 passed; conformance 7349/7349 in both. Version
  2026.11.22.10.
- 2026-11-22: The turnover part of the Jaccard dissimilarity (ADR 0578):
  `jaccard_turnover(x, y)` in `measurements` (C# `Measurements.JaccardTurnover`):
  `2 min(b, c)/(a + 2 min(b, c))` on presence, 0 for nested records.
  Python 11153 passed, 2 skipped; .NET 9951 passed; conformance 7362/7362 in both. Version
  2026.11.22.11.
- 2026-11-22: The nestedness part of the Jaccard dissimilarity (ADR 0579):
  `jaccard_nestedness(x, y)` in `measurements` (C# `Measurements.JaccardNestedness`): the
  Jaccard dissimilarity less its turnover part, as one division of exact integers.
  Python 11174 passed, 2 skipped; .NET 9968 passed; conformance 7375/7375 in both. Version
  2026.11.22.12.
- 2026-11-22: The Ružička similarity of two records (ADR 0580):
  `ruzicka_similarity(x, y)` in `measurements` (C# `Measurements.RuzickaSimilarity`):
  `Σ min/Σ max` on the raw values, scaled first so no sum overflows.
  Python 11195 passed, 2 skipped; .NET 9985 passed; conformance 7388/7388 in both. Version
  2026.11.22.13.
- 2026-11-22: Morisita's overlap of two count records (ADR 0581):
  `morisita_overlap(x, y)` in `measurements` (C# `Measurements.MorisitaOverlap`):
  `2 Σ x y/((λ_x + λ_y) X Y)` with the unbiased Simpson concentrations; can pass 1 on small
  samples.
  Python 11221 passed, 2 skipped; .NET 10005 passed; conformance 7403/7403 in both. Version
  2026.11.22.14.
- 2026-11-23: The balanced-variation part of the Bray–Curtis dissimilarity (ADR 0582):
  `bray_curtis_balanced(x, y)` in `measurements` (C# `Measurements.BrayCurtisBalanced`):
  `min(B, C)/(A + min(B, C))` on abundances, 0 when one record dominates the other.
  Python 11242 passed, 2 skipped; .NET 10022 passed; conformance 7416/7416 in both. Version
  2026.11.23.0.
- 2026-11-23: The abundance-gradient part of the Bray–Curtis dissimilarity (ADR 0583):
  `bray_curtis_gradient(x, y)` in `measurements` (C# `Measurements.BrayCurtisGradient`): the
  Bray–Curtis dissimilarity less its balanced-variation part, in product form.
  Python 11263 passed, 2 skipped; .NET 10039 passed; conformance 7429/7429 in both. Version
  2026.11.23.1.
- 2026-11-23: Podani's replacement part of the Jaccard dissimilarity (ADR 0584):
  `podani_replacement(x, y)` in `measurements` (C# `Measurements.PodaniReplacement`):
  `2 min(b, c)/(a + b + c)` on presence, 0 for nested records.
  Python 11284 passed, 2 skipped; .NET 10056 passed; conformance 7442/7442 in both. Version
  2026.11.23.2.
- 2026-11-23: Podani's richness-difference part of the Jaccard dissimilarity (ADR 0585):
  `podani_richness_difference(x, y)` in `measurements` (C#
  `Measurements.PodaniRichnessDifference`): `|b − c|/(a + b + c)` on presence.
  Python 11305 passed, 2 skipped; .NET 10073 passed; conformance 7455/7455 in both. Version
  2026.11.23.3.
- 2026-11-23: The replacement part of the Ružička dissimilarity (ADR 0586):
  `ruzicka_replacement(x, y)` in `measurements` (C# `Measurements.RuzickaReplacement`):
  `2 min(B, C)/(A + B + C)` on amounts, Podani's replacement on presence records.
  Python 11326 passed, 2 skipped; .NET 10090 passed; conformance 7468/7468 in both. Version
  2026.11.23.4.
- 2026-11-23: The richness-difference part of the Ružička dissimilarity (ADR 0587):
  `ruzicka_richness_difference(x, y)` in `measurements` (C#
  `Measurements.RuzickaRichnessDifference`): `|B − C|/(A + B + C)` on amounts.
  Python 11347 passed, 2 skipped; .NET 10107 passed; conformance 7481/7481 in both. Version
  2026.11.23.5.
- 2026-11-23: Podani's nestedness of two presence records (ADR 0588):
  `podani_nestedness(x, y)` in `measurements` (C# `Measurements.PodaniNestedness`):
  `(a + |b − c|)/(a + b + c)` when the records share a kind, else 0.
  Python 11368 passed, 2 skipped; .NET 10124 passed; conformance 7494/7494 in both. Version
  2026.11.23.6.
- 2026-11-23: Harrison's beta of two presence records (ADR 0589): `harrison_beta(x, y)` in
  `measurements` (C# `Measurements.HarrisonBeta`): `min(b, c)/(a + max(b, c))`,
  Harrison, Ross and Lawton's `β_H2` for two records.
  Python 11389 passed, 2 skipped; .NET 10141 passed; conformance 7507/7507 in both. Version
  2026.11.23.7.
- 2026-11-23: Cody's beta of two presence records (ADR 0590): `cody_beta(x, y)` in
  `measurements` (C# `Measurements.CodyBeta`): `(b + c)/2`, the mean of the kinds gained
  and lost.
  Python 11410 passed, 2 skipped; .NET 10158 passed; conformance 7520/7520 in both. Version
  2026.11.23.8.
- 2026-11-23: Wilson and Shmida's beta of two presence records (ADR 0591):
  `wilson_shmida_beta(x, y)` in `measurements` (C# `Measurements.WilsonShmidaBeta`):
  `(b + c)/(2a + b + c)`, the kinds gained and lost over twice the mean richness.
  Python 11431 passed, 2 skipped; .NET 10175 passed; conformance 7533/7533 in both. Version
  2026.11.23.9.
- 2026-11-23: Magurran's beta of two presence records (ADR 0592): `magurran_beta(x, y)` in
  `measurements` (C# `Measurements.MagurranBeta`): `(2a + b + c)(1 − a/(a + b + c))`, a
  count that grows with richness and dissimilarity.
  Python 11452 passed, 2 skipped; .NET 10192 passed; conformance 7546/7546 in both. Version
  2026.11.23.10.
- 2026-11-23: Williams' beta of two presence records (ADR 0593): `williams_beta(x, y)` in
  `measurements` (C# `Measurements.WilliamsBeta`): `min(b, c)/(a + b + c)`, turnover apart
  from richness difference, from 0 to 1/2.
  Python 11473 passed, 2 skipped; .NET 10209 passed; conformance 7559/7559 in both. Version
  2026.11.23.11.
- 2026-11-23: Lennon's gradient beta of two presence records (ADR 0594):
  `lennon_gradient_beta(x, y)` in `measurements` (C# `Measurements.LennonGradientBeta`):
  `2|b − c|/(2a + b + c)`, the part of beta that comes from a gradient in richness.
  Python 11495 passed, 2 skipped; .NET 10227 passed; conformance 7573/7573 in both. Version
  2026.11.23.12.
- 2026-11-23: Routledge's information beta of two presence records (ADR 0595):
  `routledge_information_beta(x, y)` in `measurements` (C#
  `Measurements.RoutledgeInformationBeta`): `ln n − (2a ln 2 + p ln p + q ln q)/n`, the
  pooled information less the records' mean, from 0 to `ln 2`.
  Python 11517 passed, 2 skipped; .NET 10245 passed; conformance 7587/7587 in both. Version
  2026.11.23.13.
- 2026-11-23: Routledge's exponential beta of two presence records (ADR 0596):
  `routledge_exponential_beta(x, y)` in `measurements` (C#
  `Measurements.RoutledgeExponentialBeta`): `exp(β-I) − 1`, from 0 to 1.
  Python 11539 passed, 2 skipped; .NET 10263 passed; conformance 7601/7601 in both. Version
  2026.11.23.14.
- 2026-11-23: Routledge's overlap beta of two presence records (ADR 0597):
  `routledge_overlap_beta(x, y)` in `measurements` (C# `Measurements.RoutledgeOverlapBeta`):
  `2bc/((a + b + c)² − 2bc)`, from the pairs of kinds whose occurrences overlap; 0 to 1.
  Python 11561 passed, 2 skipped; .NET 10281 passed; conformance 7615/7615 in both. Version
  2026.11.23.15.
- 2026-11-23: Schoener's overlap of two records (ADR 0598): `schoener_overlap(x, y)` in
  `measurements` (C# `Measurements.SchoenerOverlap`): `Σ min(p_i, q_i)` on the shares. It
  took the place of Peirce's skill score in Next, which is `youden_j`, already built.
  Python 11582 passed, 2 skipped; .NET 10298 passed; conformance 7628/7628 in both. Version
  2026.11.23.16.
- 2026-11-23: Petraitis' specific overlap (ADR 0599): `petraitis_overlap(x, y)` in
  `measurements` (C# `Measurements.PetraitisOverlap`): `exp(Σ p ln(q/p))` on the shares, the
  likelihood of `x` under `y`; 0 when `x` uses a kind `y` does not.
  Python 11604 passed, 2 skipped; .NET 10316 passed; conformance 7642/7642 in both. Version
  2026.11.23.17.
- 2026-11-23: Hurlbert's niche overlap (ADR 0600): `hurlbert_overlap(x, y, available)` in
  `measurements` (C# `Measurements.HurlbertOverlap`): `Σ p_i q_i/r_i`, the overlap of two
  consumers' use against what is available, 1 when both use the kinds as they are available.
  Python 11632 passed, 2 skipped; .NET 10337 passed; conformance 7658/7658 in both. Version
  2026.11.23.18.
- 2026-11-23: Hurlbert's niche breadth (ADR 0601): `hurlbert_niche_breadth(x, available,
  standardized=False)` in `measurements` (C# `Measurements.HurlbertNicheBreadth`):
  `1/Σ p_i²/r_i`, the breadth of use against what is available, and its standardized form.
  Python 11666 passed, 2 skipped; .NET 10364 passed; conformance 7680/7680 in both. Version
  2026.11.23.19.
- 2026-11-23: Manly's alpha (ADR 0602): `manly_alpha(x, available)` in `measurements` (C#
  `Measurements.ManlyAlpha`): `(p_i/r_i)/Σ_j(p_j/r_j)` for each kind, the preference for
  each kind of resource against what is available, an array summing to 1.
  Python 11692 passed, 2 skipped; .NET 10384 passed; conformance 7695/7695 in both. Version
  2026.11.23.20.
- 2026-11-23: Ivlev's electivity (ADR 0603): `ivlev_electivity(x, available)` in
  `measurements` (C# `Measurements.IvlevElectivity`): `(p_i − r_i)/(p_i + r_i)` for each kind,
  the selection of each kind of resource against what is available, from −1 to 1.
  Python 11716 passed, 2 skipped; .NET 10403 passed; conformance 7709/7709 in both. Version
  2026.11.23.21.
- 2026-11-23: Jacobs' selectivity index (ADR 0604): `jacobs_selectivity(x, available)` in
  `measurements` (C# `Measurements.JacobsSelectivity`): `(p_i − r_i)/(p_i + r_i − 2 p_i r_i)`
  for each kind, Ivlev's electivity made independent of how abundant a kind is.
  Python 11740 passed, 2 skipped; .NET 10422 passed; conformance 7723/7723 in both. Version
  2026.11.23.22.
- 2026-11-23: Vanderploeg and Scavia's relativized electivity (ADR 0605):
  `vanderploeg_scavia_electivity(x, available)` in `measurements` (C#
  `Measurements.VanderploegScaviaElectivity`): `(α_i − 1/n)/(α_i + 1/n)` on Manly's alpha.
  Python 11766 passed, 2 skipped; .NET 10442 passed; conformance 7738/7738 in both. Version
  2026.11.23.23.
- 2026-11-23: Savage's selection ratio (ADR 0606): `savage_selection_ratio(x, available)` in
  `measurements` (C# `Measurements.SavageSelectionRatio`): `p_i/r_i` for each kind, the
  forage ratio, 1 for a kind used as it is available.
  Python 11792 passed, 2 skipped; .NET 10462 passed; conformance 7753/7753 in both. Version
  2026.11.23.24.
- 2026-11-23: Strauss' linear selection index (ADR 0607): `strauss_selection(x, available)`
  in `measurements` (C# `Measurements.StraussSelection`): `p_i − r_i` for each kind, from −1
  to 1.
  Python 11815 passed, 2 skipped; .NET 10481 passed; conformance 7767/7767 in both. Version
  2026.11.23.25.
- 2026-11-23: Johnson's rank preference index (ADR 0608):
  `johnson_rank_preference(x, available)` in `measurements` (C#
  `Measurements.JohnsonRankPreference`): the rank of use less the rank of availability for
  each kind, negative for a preferred kind.
  Python 11837 passed, 2 skipped; .NET 10499 passed; conformance 7780/7780 in both. Version
  2026.11.23.26.
- 2026-11-23: Lloyd's mean crowding (ADR 0609): `lloyd_mean_crowding(counts)` in
  `measurements` (C# `Measurements.LloydMeanCrowding`): `Σ x(x − 1)/Σ x`, the mean number of
  others in an individual's sampling unit.
  Python 11858 passed, 2 skipped; .NET 10516 passed; conformance 7792/7792 in both. Version
  2026.11.23.27.
- 2026-11-23: Lloyd's index of patchiness (ADR 0610): `lloyd_patchiness(counts)` in
  `measurements` (C# `Measurements.LloydPatchiness`): the mean crowding over the mean count
  per unit, about 1 for counts at random.
  Python 11880 passed, 2 skipped; .NET 10533 passed; conformance 7804/7804 in both. Version
  2026.11.23.28.
- 2026-11-23: Green's index of dispersion (ADR 0611): `green_index(counts)` in
  `measurements` (C# `Measurements.GreenIndex`): `(s²/m − 1)/(Σx − 1)`, about 0 for counts
  at random, 1 for all in one unit.
  Python 11905 passed, 2 skipped; .NET 10552 passed; conformance 7818/7818 in both. Version
  2026.11.23.29.
- 2026-11-23: Morisita's index of dispersion (ADR 0612): `morisita_dispersion(counts)` in
  `measurements` (C# `Measurements.MorisitaDispersion`): `n Σ x(x − 1)/(Σx (Σx − 1))`, about
  1 for counts at random, `n` for all in one unit.
  Python 11930 passed, 2 skipped; .NET 10571 passed; conformance 7832/7832 in both. Version
  2026.11.23.30.
- 2026-11-23: David and Moore's index of clumping (ADR 0613): `david_moore_clumping(counts)`
  in `measurements` (C# `Measurements.DavidMooreClumping`): `s²/m − 1`, about 0 for counts at
  random.
  Python 11954 passed, 2 skipped; .NET 10590 passed; conformance 7846/7846 in both. Version
  2026.11.23.31.
- 2026-11-23: Cassie's index (ADR 0614): `cassie_index(counts)` in `measurements` (C#
  `Measurements.CassieIndex`): `(s² − m)/m²`, about 0 for counts at random, `1/k` for
  negative binomial counts.
  Python 11978 passed, 2 skipped; .NET 10609 passed; conformance 7860/7860 in both. Version
  2026.11.23.32.
- 2026-11-23: Fisher's index of dispersion statistic (ADR 0615): `fisher_dispersion(counts)`
  in `measurements` (C# `Measurements.FisherDispersion`): `Σ(x − m)²/m`, about chi-square
  with `n − 1` degrees of freedom for counts at random.
  Python 12004 passed, 2 skipped; .NET 10629 passed; conformance 7875/7875 in both. Version
  2026.11.23.33.
- 2026-11-23: The Clark–Evans aggregation index (ADR 0616):
  `clark_evans_ratio(distances, density)` in `measurements` (C#
  `Measurements.ClarkEvansRatio`): the mean nearest-neighbour distance over `1/(2√ρ)`, 1 for
  a random pattern.
  Python 12031 passed, 2 skipped; .NET 10648 passed; conformance 7889/7889 in both. Version
  2026.11.23.34.
- 2026-11-23: The Clark–Evans test statistic (ADR 0617): `clark_evans_z(distances, density)`
  in `measurements` (C# `Measurements.ClarkEvansZ`): `(r̄ − r_E)/σ` with the exact standard
  error, about standard normal for a random pattern.
  Python 12053 passed, 2 skipped; .NET 10665 passed; conformance 7901/7901 in both. Version
  2026.11.23.35.
- 2026-11-23: Hopkins' statistic (ADR 0618):
  `hopkins_statistic(point_distances, individual_distances)` in `measurements` (C#
  `Measurements.HopkinsStatistic`): `Σu²/(Σu² + Σw²)`, about 1/2 for a random pattern.
  Python 12076 passed, 2 skipped; .NET 10682 passed; conformance 7913/7913 in both. Version
  2026.11.23.36.
- 2026-11-26: Pielou's index of non-randomness (ADR 0619):
  `pielou_nonrandomness(point_distances, density)` in `measurements` (C#
  `Measurements.PielouNonrandomness`): `πρ Σu²/n`, 1 for a random pattern.
  Python 12100 passed, 2 skipped; .NET 10699 passed; conformance 7925/7925 in both. Version
  2026.11.26.0.
- 2026-11-26: Eberhardt's index (ADR 0620): `eberhardt_index(point_distances)` in
  `measurements` (C# `Measurements.EberhardtIndex`): `n Σu²/(Σu)²`, about `4/π` for a random
  pattern, needing no density.
  Python 12120 passed, 2 skipped; .NET 10715 passed; conformance 7936/7936 in both. Version
  2026.11.26.2.

- 2026-11-26: review fix, scalar arguments in Python. `clark_evans_ratio`, `clark_evans_z` and
  `pielou_nonrandomness` (`density`), `temporal_centroid` and `time_weighting` (`sample_rate`,
  `time_constant`), `autocorrelation_pitch` and `cepstrum_pitch` (`sample_rate`,
  `min_frequency`, `max_frequency`) read the number with a bare `float()`, so `"4"`, `b"4"` and
  `True` were taken as numbers and `None` raised `TypeError`. They now use `real()` like the
  rest of the library; `tests/test_scalar_arguments.py` checks each one (C# is typed, so
  unaffected).
  Python 12216 passed, 2 skipped; .NET 10715 passed; conformance 7936/7936 in both. Version
  2026.11.26.3.

- 2026-11-26: review fix, Pielou's index of non-randomness (ADR 0619) refused finite values:
  `πρ` overflowed above about 5.7e307 and `(t √(πρ))²` above 1.34e154 though the index fits,
  and `πρ` rounded for a subnormal density (4.5% off). Now formed as `p²` with
  `p = (t √(a/n)) (√π √ρ)` in both languages; four new vectors (`dense`, `square_near_top`,
  `sparse_large`, `subnormal_density`) failed before.
  Python 12220 passed, 2 skipped; .NET 10719 passed; conformance 7940/7940 in both. Version
  2026.11.26.4.

- 2026-11-26: review fix, variance-form cancellation in `fisher_dispersion`,
  `david_moore_clumping`, `cassie_index` and `green_index` (ADRs 0615, 0613, 0614, 0611):
  `n s_2/s_1 − s_1` cancelled when the mean was large next to the spread
  (`fisher_dispersion([1e9, 1e9 + 2])` gave 0, exact 2e-9; 14% off for `1e8 … 1e8 + 9`).
  Both languages now add the squared deviations about the mean in a second pass (a shared
  `_count_spread` / `CountSpread`); six new vectors failed before.
  Python 12226 passed, 2 skipped; .NET 10725 passed; conformance 7946/7946 in both. Version
  2026.11.26.5.

- 2026-11-26: review fix, `lloyd_mean_crowding`, `lloyd_patchiness` and
  `morisita_dispersion` (ADRs 0609, 0610, 0612) subtracted after summing, so a small index from
  many counts of 1 lost digits (4e-12 relative for 1000 ones and a 3). Both languages now sum
  `(x/t)((x − 1)/t)` term by term (a shared `_count_pairs` / `CountPairs`); three new vectors,
  held to relative accuracy, failed before. ADRs 0609 and 0610 now say they give Lloyd's
  definition, not the `n − 1` estimator.
  Python 12229 passed, 2 skipped; .NET 10728 passed; conformance 7949/7949 in both. Version
  2026.11.26.6.

- 2026-11-26: review fix, six generators copied from `lloyd_mean_crowding` (`lloyd_patchiness`,
  `green_index`, `morisita_dispersion`, `david_moore_clumping`, `cassie_index`,
  `fisher_dispersion`) wrote its suite name and named its file in their docstrings. Fixed;
  `test_conformance.py` now checks that every case file's `suite` is its file name (it
  failed on these six first).
  Python 12230 passed, 2 skipped; .NET 10728 passed; conformance 7949/7949 in both. Version
  2026.11.26.7.

- 2026-11-26: review fix, Python arrays of real numbers ([ADR 0621](adr/0621-real-array-arguments.md)).
  NumPy's `astype(np.float64)` took bools, digit strings, bytes, dates and time spans as numbers.
  It raised `OverflowError` for huge ints and `TypeError` for object complex values. A shared
  `_checks.real_values` now refuses all of these with `ValueError`, at the 296 array
  conversions in `measurements` and `spectral`. New `tests/test_real_arrays.py`: 71 of its
  72 bad cases failed before the change. Python only; C# takes `double` spans.
  Python 12312 passed, 2 skipped; .NET 10728 passed; conformance 7949/7949 in both. Version
  2026.11.26.8.

- 2026-11-26: review fix, Python `clark_evans_z` (ADR 0617) converted `distances` twice, once
  for the index and again for its length, which added 22% for a list of 2e5 values. A private
  `_clark_evans_parts` now returns both from one conversion. New test: an array-like that
  counts its conversions. C# reads the span length and was unaffected.
  Python 12313 passed, 2 skipped; .NET 10728 passed; conformance 7949/7949 in both. Version
  2026.11.26.9.

- 2026-11-26: review lead, Eberhardt's index (ADR 0620): `n` or `n − 1` variance. Krebs
  (2017, eq. 6.14 and Box 5.2) gives `(s/ū)² + 1` with the `n − 1` variance (1.14 for his 16
  spruce distances, where SignalForge gives 1.130). SignalForge keeps the moment ratio
  `n Σu²/(Σu)²`, and ADR 0620 and the conventions now give the conversion. New vector
  `krebs_spruce`; its generator checks Krebs' sums and his 1.14. The original papers
  (Eberhardt 1967, Hines and Hines 1979) were not available, so the original form is still
  unconfirmed.
  Python 12314 passed, 2 skipped; .NET 10729 passed; conformance 7950/7950 in both. Version
  2026.11.26.10.

- 2026-11-26: review lead, docs. The Python `hopkins_statistic` docstring now gives the
  argument rules, as the C# one did. ADR 0618 says why each Hopkins sample needs a value above
  0. ADR 0607 says why Strauss refuses a zero availability even where `p − r` is defined. No
  code change.
  Python 12314 passed, 2 skipped; .NET 10729 passed; conformance 7950/7950 in both. Version
  2026.11.26.11.

- 2026-11-26: review fix, the rest of the Python array arguments
  ([ADR 0622](adr/0622-sample-array-arguments.md)). 15 more real-array conversions
  (acoustics, GCC-PHAT, energy separation, PSD and coherence intervals, MFCC, delta, analytic
  signal) now go through `real_values`. A new `sample_values` handles arrays that may be
  complex (`Signal`, `iq_imbalance`). Before, `Signal`, `iq_imbalance` and `analytic_signal`
  took bools, digit strings and time spans as numbers. New `tests/test_numeric_arrays.py`:
  all 169 of its bad cases failed before the change. The remaining `astype` calls convert
  SignalForge's own values or already-checked dtypes. Python only.
  Python 12504 passed, 2 skipped; .NET 10729 passed; conformance 7950/7950 in both. Version
  2026.11.26.12.

- 2026-11-26: review fix, in-order sums without a Python loop
  ([ADR 0623](adr/0623-ordered-sums-without-loops.md)). The Python functions of ADRs
  0607–0620 summed one value per loop pass to match C#'s rounding. They now use
  `_ordered_sum`, NumPy's in-order cumulative sum, which gives the same bits. Results are
  unchanged, compared bit for bit on 60 random inputs; on 5e5 values, the functions are
  about 10 to 14 times faster. New `tests/test_ordered_sums.py` traces the Python lines each
  function runs: 13 of the 14 grew with the input before the change. Python only.
  Python 12520 passed, 2 skipped; .NET 10729 passed; conformance 7950/7950 in both. Version
  2026.11.26.13.

- 2026-11-26: review fix, distributions divided by their largest value before they are
  summed ([ADR 0624](adr/0624-distributions-scaled-before-summing.md)). The ten divergences
  and distances between distributions (ADRs 0407–0416) went wrong in both languages when a
  record's sum overflowed: wrong values, "math domain error", "share no support", or a
  `ZeroDivisionError` in Python. Each record is now divided by its largest value first. Each
  generator gained exact `huge_p` and `huge_q` vectors: all 20 failed in both languages
  before the change.
  Python 12540 passed, 2 skipped; .NET 10749 passed; conformance 7970/7970 in both. Version
  2026.11.26.14.

- 2026-11-26: review fix, records of shares divided by their largest value before they are
  summed ([ADR 0625](adr/0625-shares-scaled-before-summing.md)). Sixteen concentration,
  diversity and evenness indices (ADRs 0523–0538, 0549) went wrong in both languages when a
  record's sum overflowed: wrong values, NaN, or a `ZeroDivisionError` in Python. The record
  is now divided by its largest value first (C# `ScaledToLargest`). Seventeen generators
  gained an exact `huge` vector: the 16 for these functions failed in both languages before
  the change. Smith and Wilson's evenness was already right.
  Python 12557 passed, 2 skipped; .NET 10766 passed; conformance 7987/7987 in both. Version
  2026.11.26.15.

- 2026-11-26: review fix, inequality records divided by their largest value before they are
  summed ([ADR 0626](adr/0626-inequality-records-scaled-first.md)). The 13 inequality
  measures of ADRs 0510–0522 (Gini, Theil, Hoover, Atkinson, generalized entropy,
  Bonferroni, Zenga, Wolfson, mean log deviation, coefficient of variation, Lorenz curve,
  Palma and quintile share ratios) gave NaN, infinity or wrong values in both languages when a
  record's sum overflowed. Each now divides the record by its largest value first. Each
  generator gained an exact `huge` vector: all 13 failed in both languages before the change.
  Python 12570 passed, 2 skipped; .NET 10779 passed; conformance 8000/8000 in both. Version
  2026.11.26.16.

- 2026-11-26: review fix, correlations divided by each record's largest magnitude first
  ([ADR 0627](adr/0627-correlations-scaled-first.md)). The Pearson correlation, distance
  correlation and biweight midcorrelation gave NaN or 0 near 1e200, and near 1e-200 a
  `ZeroDivisionError` in Python and NaN in C#. Each record is now divided by its largest
  magnitude first. Each generator gained power-of-2 `huge` and `tiny` vectors: all 6 failed
  in both languages before the change. A wider probe found 11 more such functions; they are
  in Next.
  Python 12576 passed, 2 skipped; .NET 10785 passed; conformance 8006/8006 in both. Version
  2026.11.26.17.

- 2026-11-26: review fix, effect sizes divide both records by one common scale first
  ([ADR 0628](adr/0628-effect-sizes-scaled-together.md)). Cohen's d, Hedges' g and Glass's
  delta gave 0 near 1e200 and refused records near 1e-200 as having no spread, in both
  languages. Both records are now scaled first by the power of 2 that brings the largest
  magnitude in either into [1, 2), which is exact. Each
  generator gained power-of-2 `huge` and `tiny` vectors: all 6 failed in both languages
  before the change.
  Python 12582 passed, 2 skipped; .NET 10791 passed; conformance 8012/8012 in both. Version
  2026.11.26.19.

- 2026-11-26: review fix, scale-free time-series statistics scale the record by a power of 2
  first ([ADR 0629](adr/0629-time-series-tests-scaled-first.md)). The time irreversibility,
  von Neumann ratio, Buishand range test and SNHT gave 0 or NaN near 1e200 and refused records
  near 1e-200 as constant, in both languages. The record is now scaled first by the power of 2
  that brings its largest magnitude into [1, 2), which is exact. Each generator gained
  power-of-2 `huge` and `tiny` vectors: all 8 failed in both languages before the change.
  Python 12590 passed, 2 skipped; .NET 10799 passed; conformance 8020/8020 in both. Version
  2026.11.26.20.

- 2026-11-26: review fix, room-acoustic measures square the impulse response at a power-of-2
  scale ([ADR 0630](adr/0630-impulse-response-powers-scaled-first.md)). The Schroeder decay,
  reverberation and early decay times, noise-compensated decay, energy-time curve, clarity,
  definition, centre time, MTF, stage support and sound strength gave NaN or wrong values
  near 1e200 and refused responses near 1e-200, in both languages; refusing was wrong, since
  a response is in arbitrary units. The samples are now scaled first by the power of 2 that
  brings the largest real or imaginary magnitude into [1, 2), which is exact; the sound
  strength uses one scale for both records. Nine generators gained power-of-2 `huge` and
  `tiny` vectors, real and complex: all 36 failed in both languages before the change.
  Python 12626 passed, 2 skipped; .NET 10835 passed; conformance 8056/8056 in both. Version
  2026.11.26.21.

- 2026-11-26: review fix, five more scale-free statistics scale the record first
  ([ADR 0631](adr/0631-entropies-and-ljung-box-scaled-first.md)). The dispersion, weighted
  permutation, increment and cosine similarity entropies and the Ljung–Box statistic gave
  NaN or wrong values near 1e200 and refused records near 1e-200, in both languages. They
  now scale by the power of 2 that brings the largest magnitude into [1, 2), as in ADR
  0629, which is exact. Five generators gained `huge` and `tiny` vectors. Found by a probe
  of the 3+-argument functions, which also found six signal-energy measures, now a lead.
  Python 12636 passed, 2 skipped; .NET 10845 passed; conformance 8066/8066 in both. Version
  2026.11.26.22.

- 2026-11-26: review fix, six signal-energy measures scale their records first
  ([ADR 0632](adr/0632-signal-energy-measures-scaled-first.md)). The autocorrelation pitch,
  temporal centroid, power CCDF level, IACC and lateral fraction gave NaN near 1e200 and
  refused signals near 1e-200, and GCC-PHAT found the wrong lag at both, in both languages.
  Each now scales by an exact power of 2 first: GCC-PHAT and the IACC each signal on its
  own, the lateral fraction both channels by one power. `power_ccdf`, whose mean power is
  not scale-free, is a limitation. Six generators gained `huge` and `tiny` vectors.
  Python 12652 passed, 2 skipped; .NET 10861 passed; conformance 8082/8082 in both. Version
  2026.11.26.23.

- 2026-11-26: review fix, phase steps at a power-of-2 scale
  ([ADR 0633](adr/0633-phase-steps-at-a-power-of-2-scale.md)). Kay's frequency estimator gave
  NaN near 2^1000 and 0 near 2^−1000, the instantaneous frequency 0 near 2^−1000, and the
  analytic signal's FFT overflowed near the top of the range, in both languages. Both
  estimators now scale each sample by its own power of 2 before the products, so a record of
  any dynamic range works, and the analytic signal scales large records down around its FFT.
  Six new vectors, including one that no common scale can fix.
  Python 12658 passed, 2 skipped; .NET 10867 passed; conformance 8088/8088 in both. Version
  2026.11.26.24.

- 2026-11-26: review fix, moving RMS and EVM at a power-of-2 scale
  ([ADR 0634](adr/0634-moving-rms-and-evm-at-a-power-of-2-scale.md)). The moving RMS was
  infinite near 2^1000 and 0 near 2^−1000, and EVM was NaN or refused the reference, in both
  languages. The moving RMS now scales each window by its own power of 2, and EVM both records
  by one. Five new vectors, with a relative tolerance only, since an absolute one passed the
  tiny case even before the fix.
  Python 12663 passed, 2 skipped; .NET 10872 passed; conformance 8093/8093 in both. Version
  2026.11.26.25.

- 2026-11-26: review fix, four vectors whose tolerance could not fail.
  `clark_evans_ratio.tiny`, `minkowski_distance.tiny` and `pielou_nonrandomness.tiny` and
  `.dense` expect values from 1e-323 to 3e-92, all below their absolute tolerance, so a result
  of 0 (the usual underflow fault) passed them. They now use a relative tolerance only, and both
  languages still pass. `decay_curvature.single` and `pearson_heron_ii.independent` are exact
  zeros, so they keep theirs. The rule is in `docs/testing.md`.
  Python 12663 passed, 2 skipped; .NET 10872 passed; conformance 8093/8093 in both. Version
  2026.11.26.26.

- 2026-11-26: review fix, two more vectors whose tolerance could not pin a value.
  `manly_alpha.tiny` and `savage_selection_ratio.tiny` check that the smallest double counts,
  but with `abs` = 1e-14 a result of 0 for it passed. They now use a relative tolerance only,
  and both languages still pass. A scan found no other case with a non-zero expected value
  below 1e-100 and its `abs`, and none on the default tolerance below 1e-15.
  Python 12663 passed, 2 skipped; .NET 10872 passed; conformance 8093/8093 in both. Version
  2026.11.26.27.

- 2026-11-26: review fix, `iq_imbalance` kept the I branch when the Q branch overflowed.
  Python built the output as `I + 1j·Q′`, and `1j·inf` is `nan + inf·j`, so an overflowing Q
  branch made the real part NaN. It now sets the real and imaginary parts directly, as C#
  already did. New vector `iq_imbalance.q_overflows_by_hand` (Q = 1e308 doubled).
  Python 12664 passed, 2 skipped; .NET 10873 passed; conformance 8094/8094 in both. Version
  2026.11.26.28.

- 2026-11-26: review fix, least-squares equalizer taps at a power-of-2 scale (ADR 0635).
  `dfe_least_squares` gave NaN taps when the records were near 2^1000 and refused the training
  near 2^−1000, as the normal equations overflowed or underflowed. Each record is now scaled by
  its own power of 2, and the forward taps are scaled back. Six new `huge`, `tiny`,
  `samples_huge` and `samples_tiny` vectors.
  Python 12670 passed, 2 skipped; .NET 10879 passed; conformance 8100/8100 in both. Version
  2026.11.26.29.

- 2026-11-30: review fix, soft-demap distances against the nearest point (ADR 0636). The four
  LLR demappers lost `ε·|y|` of relative accuracy at large symbols (59% at 1e16, NaN from
  1e155) and underflowed near 2^−1000. The distance difference is now taken against the
  nearest point at a power-of-2 scale of `y`. Seven new `by_hand` vectors.
  Python 12677 passed, 2 skipped; .NET 10886 passed; conformance 8107/8107 in both. Version
  2026.11.30.0.

- 2026-11-30: review fix, colored noise at a power-of-2 scale (ADR 0637). `color_noise` gave
  NaN for samples near the largest double, as the DFT's sums overflowed. The samples are now
  shaped at a power-of-2 scale and scaled back. Four new vectors, two of them by hand.
  Python 12681 passed, 2 skipped; .NET 10890 passed; conformance 8111/8111 in both. Version
  2026.11.30.1.

- 2026-11-30: in-order sums without a Python loop per value in 16 divergences and distances
  (ADR 0623): Kullback–Leibler, Jensen–Shannon, Hellinger, Bhattacharyya, total variation,
  chi-square, Jeffreys, cross-entropy, triangular discrimination, Wasserstein, energy,
  Cramér–von Mises, Canberra, Bray–Curtis, Minkowski, and Rényi's normalizing sums. A shared
  `_distribution_pair` does the divergences' checks; `_ordered_sum` takes a `start`, so
  the energy distance sums its gaps a row block at a time. Bit for bit the same results and
  error messages as before over 12800 random inputs; 2–9× faster on 5e5 values.
  Python 12697 passed, 2 skipped; .NET 10890 passed; conformance 8111/8111 in both. Version
  2026.11.30.2.

- 2026-11-30: review fix, divergences past the largest double (ADR 0638). `kl_divergence`
  and `jeffreys_divergence` gave inf when `Pᵢ/Qᵢ` overflowed, and `renyi_divergence` raised
  `OverflowError` in Python (inf in C#) when a term did, though each true value is finite.
  The logarithm of an overflowing quotient is now a difference of logarithms, and an
  overflowing Rényi sum is taken in log form; other results are unchanged bit for bit. Four
  new vectors from the exact generators. Python's Rényi terms no longer loop per value.
  Python 12701 passed, 2 skipped; .NET 10894 passed; conformance 8115/8115 in both. Version
  2026.11.30.3.

- 2026-11-30: eight concentration indices (Bonferroni, Zenga, Wolfson, Herfindahl,
  concentration ratio, Hall–Tideman, Kwoka, Hannah–Kay) sum in order without a Python loop
  per value (ADR 0623), bit for bit as before on 12000 random inputs. Fix: NumPy takes
  `x**2`, `x**0.5` and `x**-1` as a square, root or reciprocal, which can differ in the last
  bit from C `pow`, so the Rényi divergence and Minkowski distance moved since
  2026-11-30's earlier units changed in the last bit at those orders. A new `_pow` calls
  `pow` for each value; 5 regression tests on records found by search.
  Python 12715 passed, 2 skipped; .NET 10894 passed; conformance 8115/8115 in both. Version
  2026.11.30.4.

- 2026-11-30: thirteen diversity, evenness and dominance indices (Pielou, Simpson, Berger–
  Parker, Heip, Simpson's evenness, Camargo, Smith–Wilson, Bulla, Hill's ratio, Alatalo,
  Sheldon, McIntosh's dominance and evenness) sum in order without a Python loop per value
  (ADR 0623), bit for bit as before on 19500 random inputs. `_ordered_sum` and McIntosh's
  squares no longer warn where they overflow to inf, as the old loops did not; a regression
  test runs them with warnings as errors.
  Python 12730 passed, 2 skipped; .NET 10894 passed; conformance 8115/8115 in both. Version
  2026.11.30.5.

- 2026-11-30: nine richness and dominance indices (Menhinick, Margalef, Gleason, Good's
  coverage, Chao1, Hurlbert's PIE, strong dominance, Fisher's alpha, ACE) count and sum in
  order without a Python loop per value (ADR 0623), bit for bit as before on 13500 random
  inputs.
  Python 12739 passed, 2 skipped; .NET 10894 passed; conformance 8115/8115 in both. Version
  2026.11.30.6.

- 2026-11-30: seven entropy estimators and coverage (Chao–Jost coverage, Chao–Shen,
  Miller–Madow, Hutcheson's variance and t, jackknife, Grassberger) sum in order without a
  Python loop per value (ADR 0623), bit for bit as before on 9000 random inputs and large
  counts. Grassberger's per-value sums of `2/(2j + 1)` are read from one running sum, up to
  half the largest count (at most 5 million doubles).
  Python 12746 passed, 2 skipped; .NET 10894 passed; conformance 8115/8115 in both. Version
  2026.11.30.7.

- 2026-11-30: the diversity profiles (Hill number, Rényi, Tsallis and Patil–Taillie
  diversity) and the Bonachela, Zhang and Chao–Wang–Jost entropies sum in order without a
  Python loop per value (ADR 0623), bit for bit as before on 10500 random inputs, past one
  block of the running harmonic sum, and on both of Chao–Wang–Jost's branches. Running
  harmonic sums are taken in blocks of 2^20 terms; Zhang's products by `np.cumprod`, once
  per distinct count.
  Python 12760 passed, 2 skipped; .NET 10894 passed; conformance 8115/8115 in both. Version
  2026.11.30.8.

- 2026-11-30: Petraitis' overlap with a positive value whose share rounds to 0 now adds that
  share's limit, 0 (ADR 0639); it raised "math domain error" in Python and was NaN in C#.
  Python 12761 passed, 2 skipped; .NET 10895 passed; conformance 8116/8116 in both. Version
  2026.11.30.9.

- 2026-11-30: Horn's overlap with values far apart in size (ADR 0640): a term whose ratio
  overflowed made the overlap 1 (0.0577 for `[1e10, 1]` against `[1e−300, 1]`), and a record
  far smaller than the other raised `ZeroDivisionError` in Python and was NaN in C#. Terms are
  formed from the smaller and larger value, and the records are scaled by a power of 2 only
  as far as the totals need. C#'s `LogP1` overflowed above about 2.5e305; fixed for every
  caller.
  Python 12766 passed, 2 skipped; .NET 10900 passed; conformance 8121/8121 in both. Version
  2026.11.30.10.

- 2026-11-30: the overlap indices (Pianka, Czekanowski, Morisita–Horn, Horn, Ruzička,
  Morisita, Schoener, Petraitis, Hurlbert) and the selection indices (Hurlbert's niche
  breadth, Manly's alpha, Ivlev, Jacobs, Savage) sum in order without a Python loop per value
  (ADR 0623), bit for bit as before on 9000 random inputs each, error messages included.
  Python 12781 passed, 2 skipped; .NET 10900 passed; conformance 8121/8121 in both. Version
  2026.11.30.11.

- 2026-11-30: the 21 beta indices of two records (Whittaker to Routledge's) count and sum
  in order without a Python loop per value (ADR 0623), bit for bit as before on 6000 random
  inputs each. Presence counts are exact integer counts.
  Python 12802 passed, 2 skipped; .NET 10900 passed; conformance 8121/8121 in both. Version
  2026.11.30.12.

- 2026-11-30: the Bray–Curtis balanced and gradient parts with values far apart in size
  (ADR 0641): `x = [5e299]`, `y = [1e−300]` gave 0/0 (`ZeroDivisionError` in Python, NaN in
  C#); the records are now scaled by a power of 2 only as far as needed, and the gradient
  part is two ratios. Ružička's parts keep the division, which cannot hurt them.
  Limitation: a record that rounds to 0 at the other's scale is `invalid_argument`.
  Python 12810 passed, 2 skipped; .NET 10908 passed; conformance 8129/8129 in both. Version
  2026.11.30.13.

- 2026-11-30: Cohen's d and Glass's delta (and so Hedges' g) sum in order without a Python
  loop per value (ADR 0623), bit for bit as before on 9000 random inputs each, error
  messages included.
  Python 12812 passed, 2 skipped; .NET 10908 passed; conformance 8129/8129 in both. Version
  2026.11.30.14.

- 2026-11-30: the Brier score and log loss sum in order, and the Chebyshev distance takes
  its largest difference, without a Python loop per value (ADR 0623), bit for bit as before
  on 9000 random inputs each, error messages included.
  Python 12815 passed, 2 skipped; .NET 10908 passed; conformance 8129/8129 in both. Version
  2026.11.30.15.

- 2026-11-30: the Brillouin index and evenness sum their log-factorials in order without a
  Python loop per value or per individual (ADR 0623): every range's logarithms are formed in
  blocks of 2^20 terms, a block running on across ranges, each carrying on the last. Bit
  for bit as before on 3000 random inputs, totals up to 5.5 million among them.
  Python 12818 passed, 2 skipped; .NET 10908 passed; conformance 8129/8129 in both. Version
  2026.11.30.16.

- 2026-11-30: Chao–Wang–Jost's singleton series, which ran up to about 37 times the total
  in Python steps, is summed in blocks without a Python loop per term (ADR 0623): its powers
  and terms are taken in order, and it stops at the first term that no longer changes the
  sum, as before. A block is as long as the terms can count, at most 2^20. Bit for bit as
  before on 9000 random inputs, series past one block among them.
  Python 12821 passed, 2 skipped; .NET 10908 passed; conformance 8129/8129 in both. Version
  2026.11.30.17.

- 2026-11-30: rarefied richness multiplies each kind's ratios in order in blocks of 2^20
  without a Python loop per individual (ADR 0623), a kind's product carrying on across
  blocks; a product that reaches 0 stays 0, as the loop that stopped there gave. Bit for
  bit as before on 9000 random inputs, totals over a million among them.
  Python 12823 passed, 2 skipped; .NET 10908 passed; conformance 8129/8129 in both. Version
  2026.11.30.18.

- 2026-11-30: the moving RMS, which looped over every value of every window in Python,
  scales and squares windows in blocks of about 2^20 values and adds each window's squares
  in order (ADR 0634), zeros before the start standing in for the short first windows. Bit
  for bit as before on 9000 random inputs, complex, subnormal and near-overflow among them.
  Python 12825 passed, 2 skipped; .NET 10908 passed; conformance 8129/8129 in both. Version
  2026.11.30.19.

- 2026-11-30: the moving average, which looped over every value of every window in Python,
  adds each window in order in blocks of about 2^20 values (ADR 0623), -0 before the start
  standing in for the short first windows, as -0 + v is v. Bit for bit as before on 9000
  random inputs, signed zeros, complex and overflowing sums among them; an overflow still
  warns, now from NumPy's accumulate rather than a scalar add.
  Python 12827 passed, 2 skipped; .NET 10908 passed; conformance 8129/8129 in both. Version
  2026.11.30.20.

- 2026-11-30: Kendall's W counted ties, and in C# formed its denominator, in 64-bit integers
  that wrap past 2^63: two raters of 1.4 million items in the same order gave −1.47 in C#,
  and a rater tying 2.1 million items gave 123 in C# and 0.167 in Python, where W is 1/2.
  Python summed S pairwise, C# in order, so large inputs differed in the last digits. Now
  12S and the denominator are exact whole numbers, each rounded once, then divided
  (ADR 0642), the same double in both.
  Python 12831 passed, 2 skipped; .NET 10911 passed; conformance 8129/8129 in both. Version
  2026.11.30.21.

- 2026-11-30: eleven 2x2 table measures in C# multiplied three or four counts in `long`,
  which wraps past 2^63 at tables of about 220 000 values: NaN for the log odds ratio's
  standard error, a negative Fossum coefficient. Counts and their products are now `Int128`,
  each converted to a double once, as Python's exact ints are (ADR 0643).
  Python 12837 passed, 2 skipped; .NET 10917 passed; conformance 8129/8129 in both. Version
  2026.11.30.22.

- 2026-11-30: Chatterjee's xi wrapped past 2^63 in both languages (C# `long` sums, Python's
  int64 sum of `l(N − l)`): 1.000001 for 4 million values in order, where it is 0.99999925.
  The sums are exact now and each side of the ratio is rounded once, then divided, so both
  give the same double (ADR 0644).
  Python 12841 passed, 2 skipped; .NET 10921 passed; conformance 8129/8129 in both. Version
  2026.11.30.23.

- 2026-11-30: C# `Spectral.Delta` summed `n·n` in `int`, which wraps past width 46 340
  (1.5e-5 came out as 2.4e-5 at width 50 000), and at `int.MaxValue` its `n++` loop never
  ended. The loop runs in `long` and `n²` in double now. The largest width was checked once
  by hand (one frame, 30 s, all zeros) but is not in the suite: it takes 2^31 steps.
  Python was right.
  Python 12843 passed, 2 skipped; .NET 10923 passed; conformance 8129/8129 in both. Version
  2026.11.30.24.

- 2026-11-30: C# `PermutationEntropy` and `WeightedPermutationEntropy` formed
  `(order − 1)·delay` in `int`; a delay near 2^31 wrapped it to a short span and threw
  `IndexOutOfRangeException` instead of `ArgumentException`. The span is `long` now.
  Python was right.
  Python 12849 passed, 2 skipped; .NET 10927 passed; conformance 8129/8129 in both. Version
  2026.11.30.25.

- 2026-11-30: the Johnson–Zimmer index (ADR 0645), `johnson_zimmer_index(point_distances)` and
  `Measurements.JohnsonZimmerIndex`: `(n + 1) Σu⁴/(Σu²)²` from scaled squares summed in order,
  held to `[(n + 1)/n, n + 1]` (distances within 4 ulps of 1 round below the least without
  it). Mean 2 at random for every `n`, checked by simulation in both. 11 vectors. The
  Python sweep for in-order sums that loop per value found none left over a whole record.
  Python 12883 passed, 2 skipped; .NET 10947 passed; conformance 8140/8140 in both. Version
  2026.11.30.26.

- 2026-11-30: `minimum_phase` past 2^27 samples with no `nfft`: the default FFT length would
  pass 2^30. C# wrapped it negative and blamed `nfft`; Python asked for 32 GiB and raised
  `MemoryError`. Both now raise an argument error naming `samples` (ADR 0153). The bound
  itself (`>` against `≥`) is not tested: at 2^27 samples the call runs a 2^30-point FFT.
  Python 12884 passed, 2 skipped; .NET 10948 passed; conformance 8140/8140 in both. Version
  2026.11.30.27.

- 2026-11-30: Python `pulse_train` formed `n − delay` in int64: a delay near −2^63 wrapped
  and shifted the pulses, and a delay or period past int64 raised `OverflowError`, where the
  conventions take any integer. The phase of sample 0 is reduced in Python ints first, with
  a closed form for periods past 2^62. C# takes `int` and was right.
  Python 12894 passed, 2 skipped; .NET 10948 passed; conformance 8140/8140 in both. Version
  2026.11.30.28.

- 2026-11-30: Python `stutter` with `start`, `length` or `repeats·length` past int64, and
  `reverse_delay` with `block` past int64, raised `OverflowError`. Each is clamped to the
  record in Python ints first; past the record it changes nothing (a block or slice of at
  least the record's length never wraps), so the output is the definition's. C# takes `int`.
  Python 12904 passed, 2 skipped; .NET 10948 passed; conformance 8140/8140 in both. Version
  2026.11.30.29.

- 2026-11-30: Python `Resampler` with `down` past int64 raised `OverflowError` on the first
  chunk, where the definition gives `z[0] = L·h[0]·x[0]`. Each chunk now starts its first
  output's position, less `L` times the input number of the buffer's first sample, in
  Python ints; that offset stays below `L·buf.size`, so int64 holds every step, and the
  position never wraps however long the stream. C# takes `int` factors.
  Python 12906 passed, 2 skipped; .NET 10948 passed; conformance 8140/8140 in both. Version
  2026.11.30.30.

- 2026-11-30: Ghorbani's amplifier model in both languages (ADR 0646): AM/AM
  `x₁r^{x₂}/(1 + x₃r^{x₂}) + x₄r` and AM/PM `y₁r^{y₂}/(1 + y₃r^{y₂}) + y₄r`, with the
  fractions as `x₁/(r^{−x₂} + x₃)` above `r = 1`, so a drive of 1e300 reads the limit. 14
  vectors, worked from the direct formula; `am_am_pm` reads both curves back. The cited fit
  was not checked against the paper.
  Python 12924 passed, 2 skipped; .NET 10978 passed; conformance 8154/8154 in both. Version
  2026.11.30.32.

- 2026-11-30: the memory polynomial amplifier model in both languages (ADR 0647):
  `y[n] = Σ_q Σ_k a[k][q]·x[n−q]·|x[n−q]|^k`, every order, cold start, summed in one fixed
  order with `|x|^k` as a running product. 10 vectors from the definition (a delay, a cubic
  and an even order by hand, a 3×3 table, argument errors). Both runners now read a list
  of complex rows; the Python runner passes ragged rows to the library instead of failing
  in `np.asarray`. Fitting the coefficients is not built.
  Python 12938 passed, 2 skipped; .NET 10992 passed; conformance 8164/8164 in both. Version
  2026.11.30.33.

- 2026-11-30: C# μ-law compress and expand and the exponential time weighting called .NET's
  `double.LogP1` and `double.ExpM1`, which are `Log(1 + x)` and `Exp(x) − 1`: at `mu = 1e-16`
  compress gave NaN and expand 0 (true: the sample), at `mu = 1e-12` expand was off by 9e-5,
  and `time_constant = 1e7` at 48 kHz was off by 8e-8. They now call the Kahan forms in
  `Spectral`, as the rest of the library does. 5 vectors from the series in `mu` and the
  50-digit closed form; Python (stdlib `log1p`, `expm1`) was already right.
  Python 12943 passed, 2 skipped; .NET 10997 passed; conformance 8169/8169 in both. Version
  2026.11.30.34.

- 2026-11-30: elliptic designs (all four) hung, then ran out of memory, in both languages when
  `ε_p` rounded to 0 (`ripple_db = 5e-324`) or `k₁ = ε_p/ε_s` rounded to 1 (attenuation one
  ulp above the ripple): the Landen ladder of a modulus with complement 0 never ends. Both are
  now `invalid_argument`, `k₁ = 1` under the existing `k' < 1e-6` rule (`τ` and `k'` are 0
  there). 3 vectors. The Landen loop itself is unchanged; every caller now passes a nonzero
  complement.
  Python 12946 passed, 2 skipped; .NET 11000 passed; conformance 8172/8172 in both. Version
  2026.11.30.35.

- 2026-11-30: `thiran_allpass` at order 1 with `D` below about 5e-17: `D − N + k + m` was
  formed as `(D − N) + (k + m)`, which is 0 there, so Python divided by zero and C# returned
  NaN. Each term is now `D` plus its integer part, giving `(1 − D)/(1 + D)`, 1 to rounding.
  Not fixed: at such delays the pole is on the unit circle to rounding, and it is returned
  as the definition gives it. 1 vector from fractions.
  Python 12947 passed, 2 skipped; .NET 11001 passed; conformance 8173/8173 in both. Version
  2026.11.30.36.

- 2026-11-30: C# accepted a negative integer `seed` in `Awgn`, `PhaseNoise`, `RicianFading`,
  `ClockJitter` and `LombScargleBootstrap`, and `new Random(−1)` is `new Random(1)`; a seed is
  a count, as Python already enforced. All five now go through `Channel.Seeded`, which
  rejects it. 4 vectors and a C# test (AWGN has no vectors).
  Python 12951 passed, 2 skipped; .NET 11005 passed; conformance 8177/8177 in both. Version
  2026.11.30.37.

- 2026-11-30: the oscillator phase `(2π·rate)·(n/fs)` overflowing (a rate near `1e308`, or a
  sample rate near `5e-324`) gave NaN output from ring modulation, tremolo, vibrato, chorus
  and flanger in both languages, and from C# auto-pan and phaser, where Python's `math.cos`
  raised instead. All seven now reject a phase that is not finite at the last sample, the
  same check in both. 14 vectors.
  Python 12965 passed, 2 skipped; .NET 11019 passed; conformance 8191/8191 in both. Version
  2026.11.30.38.

- 2026-11-30: `fir_least_squares` with bands far narrower than `fs` (for example `fs = 1e20`):
  `G` is singular in double, and NumPy's solver raised while C#'s Gaussian elimination divided
  by a zero pivot and returned NaN. C#'s solver, shared with equiripple design, now rejects a
  zero pivot. Not fixed: a nearly singular `G` (`fs = 1e308`, bands in `[0, 0.5]`) gives
  meaningless taps in both languages without an error. 2 vectors.
  Python 12967 passed, 2 skipped; .NET 11021 passed; conformance 8193/8193 in both. Version
  2026.11.30.39.

- 2026-11-30: Chebyshev type I designs with `ripple_db` near `5e-324`: `ε² = 10^(R/10) − 1`
  rounds to 0 and Python divided by zero (`ZeroDivisionError`, not `ValueError`); C# and type II
  already rejected it further on. The dB helper both languages share for Chebyshev, inverse
  Chebyshev and elliptic designs now rejects `ε² = 0`, replacing elliptic's own check. 4 vectors.
  Python 12971 passed, 2 skipped; .NET 11025 passed; conformance 8197/8197 in both. Version
  2026.11.30.40.

- 2026-11-30: `chebyshev2_lowpass` with cutoff `5e-324` or sample rate `1e308`: the zero
  term `w²` underflows, the gain reference `4w²/(1 + w²)` is 0, and Python divided by zero
  before its stability check; C# got a non-finite gain and rejected the design there. Python now
  passes a NaN gain to the same check: the poles have rounded to `z = 1`. 3 vectors.
  Python 12974 passed, 2 skipped; .NET 11028 passed; conformance 8200/8200 in both. Version
  2026.11.30.41.

- 2026-11-30: shelving, peaking and tilt EQ with `gain_db` past about 12330: Python's
  `10 ** (gain_db/40)` raised `OverflowError`; C# got an infinite `A` and its stability check
  rejected the section. Python now raises `ValueError` there, and the conventions say `A` (or
  `T`) must be finite. 4 vectors.
  Python 12978 passed, 2 skipped; .NET 11032 passed; conformance 8204/8204 in both. Version
  2026.11.30.42.

- 2026-11-30: `kaiser_parameters` with a transition width whose `Δω` rounds to 0 (`5e-324`):
  Python divided by zero, or raised `OverflowError` from `ceil(±inf)`; C# returned 1 tap below
  8 dB, rejected above it, and at exactly 8 dB relied on `(int)NaN` being 0. Both now give
  `M = 0` for `A ≤ 8` before dividing and reject a zero `Δω` above 8 dB. 3 vectors.
  Python 12981 passed, 2 skipped; .NET 11035 passed; conformance 8207/8207 in both. Version
  2026.11.30.43.

- 2026-11-30: `lomb_scargle_frequencies` with `oversampling·T` overflowing (`1e308`): `df`
  rounds to 0 and Python divided by zero; C# got an infinite count and rejected the grid as
  over 10⁷ frequencies. Python now treats a zero `df` the same way. 2 vectors (the other: a
  tiny oversampling gives an empty grid in both).
  Python 12983 passed, 2 skipped; .NET 11037 passed; conformance 8209/8209 in both. Version
  2026.11.30.44.

- 2026-11-30: `psd_confidence_interval` at extreme dof was wrong in both languages. Above
  about 10^9 the series for `P` ran out of its 10^5 terms and `a ln x − lgamma(a)` lost digits
  (upper bound off by 1e-7 at 10^10, 3e-6 at 10^12); at `1e308` Python overflowed and C# gave ∞;
  where a quantile is far below 1 (dof under about 0.02) the solver stopped at 2^-400 or on a
  flat `P`, and where it underflows (dof `5e-324`) C# gave 1e-203 and Python a math domain error.
  The quantile now uses Cornish-Fisher from 10^5 dof and the closed form
  `y = (p Γ(1 + ν/2))^(2/ν)` below `y = 1e-20` (lnΓ(1 + a) by Taylor series below 0.01, which C#
  needs); the bounds are `P·(ν/q)`, ∞ for an underflowed quantile and 0 for `P = 0`. 9 vectors
  (Wilson-Hilferty above 10^7, the closed form below).
  Python 12992 passed, 2 skipped; .NET 11046 passed; conformance 8218/8218 in both. Version
  2026.11.30.45.

- 2026-11-30: `goertzel` and `sos_response` formed the angle as `2π·f/fs` with `2πf` first: at
  a subnormal rate (`fs = 1e-323`) `2πf` rounded to a few subnormal steps (Goertzel gave
  15.5 + 26.6j for `Σx = 0.03`, `sos_response` NaN), and near `1.5e308` it overflowed to NaN.
  Both languages now form `2π·(f/fs)`. 4 vectors (exact `f/fs`, values by hand or at `fs = 1`).
  Python 12996 passed, 2 skipped; .NET 11050 passed; conformance 8222/8222 in both. Version
  2026.11.30.46.

- 2026-11-30: `peaking_eq`, `low_shelf`, `high_shelf` and `tilt_eq` formed `2π·f` (or `π·f`)
  before dividing by `fs`: at a subnormal rate (`f = 3·2^−1070`, `fs = 2^−1064`) the product
  rounded to a few subnormal steps and the coefficients were off by up to 1e-3, silently; with
  `f = 3·2^1020`, `fs = 2^1023` the peaking and shelf designs overflowed and were rejected. Both
  languages now form the ratio first. 8 vectors (the same designs at `f/fs = 3/64` and `3/8`).
  Python 13004 passed, 2 skipped; .NET 11058 passed; conformance 8230/8230 in both. Version
  2026.11.30.47.

- 2026-11-30: `modulation_transfer` formed `2π·F·n` before dividing by `fs`: at a subnormal
  rate (`fs = 2^−1070`) the product rounded to a few subnormal steps (`m` off by 2e-4), and with
  `F = 2^1022`, `fs = 2^1023` it overflowed to NaN. Both languages now form `2π·(F/fs)·n`. 2
  vectors (the hand pair at `F/fs = 1/4, 1/2`, scaled by `2^−1072` and `2^1021`).
  Python 13006 passed, 2 skipped; .NET 11060 passed; conformance 8232/8232 in both. Version
  2026.11.30.48.

- 2026-11-30: `svf` formed `π·cutoff` before dividing by `fs`: at a subnormal rate the product
  rounded to a few subnormal steps (output off by 2e-4), and with `cutoff = 49·2^1017`,
  `fs = 7·2^1021` it overflowed and was rejected. Both languages now take `tan(π·(cutoff/fs))`.
  2 vectors (the band-pass at `cutoff/fs = 3/64` and `7/16`).
  Python 13008 passed, 2 skipped; .NET 11062 passed; conformance 8234/8234 in both. Version
  2026.11.30.49.

- 2026-11-30: `auto_wah` formed `π·fc` before dividing by `fs`, as `svf` did: off by 5e-4 at a
  subnormal rate, rejected with `fc = 49·2^1017`, `fs = 7·2^1021`. Both languages now take
  `tan(π·(fc/fs))`. 2 vectors (`low = high`, so `fc` is exact, at `fc/fs = 3/64` and `7/16`).
  `vocoder` goes through `svf`; its band centres `low·(high/low)^…` round at a subnormal rate on
  their own, which is the input's resolution, not this bug.
  Python 13010 passed, 2 skipped; .NET 11064 passed; conformance 8236/8236 in both. Version
  2026.11.30.50.

- 2026-11-30: `phaser` took `tan((π·fc)/fs)`: with `fc = 49·2^1017`, `fs = 7·2^1021` the
  product overflowed and the design was rejected (Python by accident, `tan(inf)`'s math domain
  error). Both languages now take `tan(π·(fc/fs))`. 1 vector (`low = high`, the `7/16` design).
  A subnormal rate is still rejected: the oscillator phase `(2π·rate)·(n/fs)` overflows, as the
  convention says, even at `rate = 0` (0·∞).
  Python 13011 passed, 2 skipped; .NET 11065 passed; conformance 8237/8237 in both. Version
  2026.11.30.51.

- 2026-11-30: `frequency_offset` formed `2π·Δf·(n/fs)` and `phase_noise` `2π·linewidth/fs`:
  at a subnormal rate `n/fs` overflowed and the offset output was all NaN, and the walk's step
  rounded on the subnormal grid; with `Δf = 2^1022`, `fs = 2^1023` (or that linewidth) `2π·Δf`
  overflowed to NaN. Both languages now form the ratio first. 2 vectors (`quarter_rate` scaled
  by `2^−1072`; `fs/2` at `2^1023`) and a test in each language that the seeded walk at
  `linewidth/fs = 1/2` is the same at scales `2^−1073` and `2^1023`.
  Python 13015 passed, 2 skipped; .NET 11069 passed; conformance 8239/8239 in both. Version
  2026.11.30.52.

- 2026-11-30: the OFDM link's synchronizer formed `f̂ = −arg γ·fs/(2πN)` and then derotated by
  `2π·f̂·n/fs`: at a subnormal symbol rate each step rounded, and with the rate and offset
  scaled exactly by `2^−1062` the recovered phase moved by 2e-7. Both languages now keep
  `ν = −arg γ/(2πN)` and derotate by `e^{−j2πν·n}` (ADR 0063). A test in each language
  that the scaled link reports the unscaled phase and offset; unscaled results are unchanged.
  Python 13016 passed, 2 skipped; .NET 11070 passed; conformance 8239/8239 in both. Version
  2026.11.30.53.

- 2026-11-30: the single-carrier link estimated the offset in Hz (`f₁ = …·symbol_rate/(2π)`,
  `f += s·symbol_rate/(2π)`) and divided it by the rate again in every `frequency_offset`; at a
  subnormal rate each step rounded, and with rate and offset scaled exactly by `2^−1062` the
  phase moved by up to 9e-7 (16-QAM). Both languages now carry `ν` cycles per symbol and report
  `ν·symbol_rate` (conventions: QPSK link, which now also gives the OFDM derotation in `ν`). A
  test in each language over QPSK, 16-QAM, 8-PSK and the equalizer: scaled frequency equal to
  the unscaled one times the scale, phase within 1e-12, EVM within 1e-9.
  Python 13020 passed, 2 skipped; .NET 11074 passed; conformance 8239/8239 in both. Version
  2026.11.30.54.

- 2026-11-30: `tone` (so `multitone`), `chirp` and `fm_tone` formed `n/fs` and `2π·f` first:
  at a subnormal rate `n/fs` overflowed and every sample after the first was NaN, and near
  2^1023 `2π·f` (`chirp`: `(stop − start)/(2T)`) overflowed to NaN. Both languages now form
  `f/fs` first (`chirp` in cycles per sample, `ν₀·n + (ν₁ − ν₀)·n²/(2N)`; conventions: Tones,
  ADR 0306). 6 vectors: each op at a subnormal rate and near 2^1023, expected by hand from the
  same ratios.
  Python 13026 passed, 2 skipped; .NET 11080 passed; conformance 8245/8245 in both. Version
  2026.11.30.55.

- 2026-11-30: the oscillators' phase in cycles, `t = f·(n/fs) + phase` (sawtooth, square,
  triangle, and every waveform built on it: band-limited, PolyBLEP, PWM, hard sync, BLIT,
  wavetable, supersaw, phase distortion, feedback FM), overflowed `n/fs` at a subnormal rate,
  so every sample after the first was NaN; `dpw_sawtooth` also formed `−1/fs` (the same) and
  `4·f` (overflowed at `f = fs/2` near 2^1023, so the output was 0). Both languages now form
  `f/fs` first and take `fs/f/4` (conventions: Oscillators, DPW sawtooth; ADRs 0305, 0317).
  5 vectors from the exact-fraction generators: sawtooth, square, triangle and DPW at a
  subnormal rate, DPW at `fs/2` near 2^1023.
  Python 13031 passed, 2 skipped; .NET 11085 passed; conformance 8250/8250 in both. Version
  2026.11.30.56.

- 2026-11-30: `frequency_shift` formed `θ[n] = (2π·shift)·(n/fs)`: at a subnormal rate `n/fs`
  overflowed and every sample after the first was NaN, and with `shift` near 2^1023 `2π·shift`
  overflowed to an all-NaN output. Both languages now form `(2π·(shift/fs))·n` (conventions:
  Frequency shifter; ADR 0301). 2 vectors: the `up` case with `shift` and `fs` times 2^−1070, and
  bin 2 of 16 shifted by `fs/2` with `fs = 2^1023`.
  Python 13033 passed, 2 skipped; .NET 11087 passed; conformance 8252/8252 in both. Version
  2026.11.30.57.

- 2026-11-30: the LFO effects (ring modulator, tremolo, vibrato, chorus, flanger, phaser,
  slicer, auto-pan) formed their phase as `(2π·rate)·(n/fs)`: at a subnormal rate `n/fs`
  overflowed (NaN from the second sample, or the phase check refused it), and near 2^1023
  `2π·rate` overflowed although the phase itself was finite, so the check raised. The phaser
  also swept a subnormal `fc`, which kept too few bits. Both languages now form
  `(2π·(rate/fs))·n` and the phaser sweeps `fc/fs` (conventions: Ring modulator, Phaser,
  Slicer). 13 vectors scale existing cases by a power of 2 (every effect at a subnormal rate;
  ring modulator, tremolo, vibrato, phaser and auto-pan with `fs` just under 2^1024). The
  `rate_overflows` error cases had a finite phase, so each now overflows for real.
  Python 13048 passed, 2 skipped; .NET 11102 passed; conformance 8267/8267 in both. Version
  2026.11.30.58.

- 2026-11-30: `temporal_centroid` squared times in seconds, so at `fs = 2^−700` the spread
  overflowed to infinity and at `fs = 2^700` it underflowed to 0, though both are finite and
  normal (`2^699` and `2^−701` s). Both languages now take the moments in samples and divide by
  `fs` (conventions: Temporal centroid). 2 vectors with a relative-only tolerance (the shared
  `abs` 1e-12 let 0 pass for `2^−701`). Centre time already divided last.
  Python 13050 passed, 2 skipped; .NET 11104 passed; conformance 8269/8269 in both. Version
  2026.11.30.59.

- 2026-11-30: C# `Resampler` formed `(count + n)·L` and `(next + i)·M` in `long`, which wrap
  once `count·L` passes 2^63 (at least 2^35 inputs at the largest table memory allows), and
  then indexed outside its buffer. Both products are now `Int128`; Python's integers never
  wrapped. A C# test sets the counts to a phase-aligned 2^62 inputs by reflection and checks
  the next chunk matches a fresh resampler's.
  Python 13050 passed, 2 skipped; .NET 11105 passed; conformance 8269/8269 in both. Version
  2026.11.30.60.

- 2026-11-30: Python `ghorbani_amplifier` masked its samples with `r > 0`, so a NaN sample
  came out 0 while C# gave NaN; the mask is now `r != 0`. Found by a NaN parity probe (a NaN
  put in the middle of each array argument of up to three cases per op, both runners): raise
  or not matched everywhere else, and `fft`/`ifft` differ only in which imaginary parts of an
  all-NaN result are NaN. Chunk-invariance (random chunks, empty and single-sample, real and
  complex, then reset) of `FirFilter`, `IirFilter` and `Resampler` and an input-mutation probe
  over every op found nothing. 1 vector.
  Python 13051 passed, 2 skipped; .NET 11106 passed; conformance 8270/8270 in both. Version
  2026.11.30.61.

- 2026-11-30: the Python conformance runner did not catch the `BadCase` its streaming ops
  raise, so a fractional chunk length crashed the whole run; an infinite one crashed it with
  `OverflowError`, and a NaN one counted as the library's `ValueError`, so a case wanting
  `invalid_argument` passed. Chunks are now checked finite, whole and not negative before
  conversion, and `run_case` reports `BadCase` from an op as a bad case, as C# does. 4 selftest
  cases, which both runners fail.
  Python 13055 passed, 2 skipped; .NET 11110 passed; conformance 8270/8270 in both. Version
  2026.11.30.62.

- 2026-11-30: the C# conformance runner threw `ArgumentException` while binding a `band` that
  was not two values, outside the library call, so it ended the whole run; it is now a bad
  case, like a count that is not an integer. Found by an empty-array parity probe (every
  array argument of up to three cases per op set to `[]`, both runners), which otherwise
  matched: same raises, same results. 1 selftest case.
  Python 13056 passed, 2 skipped; .NET 11111 passed; conformance 8270/8270 in both. Version
  2026.11.30.63.
- **Biweight midcorrelation beside a far outlier** (ADR 0648): dividing a record by its
  largest magnitude underflowed every other term when that magnitude was an outlier the
  biweight weighs 0, so `[1, 2, 2^1023, 4, 5]` raised `ZeroDivisionError` in Python and gave
  NaN in C#. The terms are now `u·w` (the factor `9·MAD` cancels), and a record past 2^1022
  is quartered first. Vectors `far_outlier` and `near_max`; found by the 1e308 parity probe.
  Python 13058 passed, 2 skipped; .NET 11113 passed; conformance 8272/8272 in both. Version
  2026.11.30.64.

- **Power CCDF at a level past the doubles**: Python formed `10 ** (L/10)` on floats, which
  raises `OverflowError` from about 3083 dB, while C#'s `Math.Pow` gives `+∞` and probability
  0. Python now takes the power in NumPy with overflow ignored. Vector `extreme_levels`
  (1e308, -1e308 and 4000 dB, by hand); found by the 1e308 parity probe.
  Python 13059 passed, 2 skipped; .NET 11114 passed; conformance 8273/8273 in both. Version
  2026.11.30.65.

- **Alatalo's evenness beside a dominant share** (ADR 0649): `1/Σs² − 1` and `e^H − 1` both
  cancelled when one share was near 1, so `[1, 1, 1e308, 1]` raised `ZeroDivisionError` in
  Python and gave NaN in C# (true value 0.002816), and `[1, 2^60, 1]` was wrong in both. Now
  formed from the sum of the other values, with `log1p` and `expm1`. Vectors `dominant_2_60`,
  `dominant_2_1000` and `subnormal_share`; the generator works in 700-digit decimal.
  Python 13062 passed, 2 skipped; .NET 11117 passed; conformance 8276/8276 in both. Version
  2026.11.30.66.

- **Lomb-Scargle values scaled by a power of 2** (ADR 0650): the classic, generalized and
  multiterm forms squared sums of the values, so a value near 1e308 raised `OverflowError` in
  Python and gave inf or NaN in C#, though the standard normalization is scale-free. Values
  are now divided by `2^e`, exactly; the power normalization is multiplied back by `2^(2e)`,
  `+∞` past the doubles. Eight vectors (`huge_standard`, `large_power`, `overflowing_power`).
  Python 13070 passed, 2 skipped; .NET 11125 passed; conformance 8284/8284 in both. Version
  2026.11.30.67.

- **Equal-width histograms scaled near the top of the doubles** (ADR 0651): distribution
  entropy, auto mutual information, Rényi and Tsallis entropy formed `(v − lo)·B`, which
  overflowed beside a sample near 1e308: a `bincount` `ValueError` in Python, everything in the
  top bin in C#. Samples are now times `2^−24` when the largest is at least `2^1000`; exact.
  Eight vectors (`*_near_max`).
  Python 13078 passed, 2 skipped; .NET 11133 passed; conformance 8292/8292 in both. Version
  2026.11.30.68.

- **Lomb-Scargle frequency grid scaled near the top of the doubles** (ADR 0652): `2T`, `T` or
  `oversampling·T` overflowed, so Python raised and C# returned an empty grid or rejected a
  valid one. Times are now times `2^−s` and the frequencies `2^−s` again. Five vectors.
  Python 13083 passed, 2 skipped; .NET 11138 passed; conformance 8297/8297 in both. Version
  2026.11.30.69.

- **Harmonic F-test scaled past 2^±500** (ADR 0653): the squares overflowed beside a sample near
  1e308, NaN for every `F` in both languages, and underflowed near `2^−1000`, `F = 0`. Samples
  are now times `2^−e` and `μ` times `2^e` again. Three vectors (`f_test_length_two_*`).
  Python 13086 passed, 2 skipped; .NET 11141 passed; conformance 8300/8300 in both. Version
  2026.11.30.70.

- **Power statistics scaled by a power of 2** (ADR 0654): squares underflowed with samples near
  `2^−540` (peak amplitude and index 0, PAPR NaN in both languages) and overflowed near the top
  of the doubles (RMS, peak amplitude and DC `+∞`). Samples are now times `2^−e` first, and the
  results scaled back. Three vectors (`power_stats.tiny_sine`, `huge_real`, `huge_complex`).
  Python 13089 passed, 2 skipped; .NET 11144 passed; conformance 8303/8303 in both. Version
  2026.11.30.71.

- **Cross-spectral sums scaled past 2^±200** (ADR 0655): coherence formed `Sxx·Syy`, four
  samples deep, so it was NaN past about `2^±256` in both languages; H1, H2 and the coherent
  output power failed past about `2^±512`. `x` and `y` are now each times `2^−e` when
  `|e| > 200`, and H1, H2, the cross-spectral density and the output powers scaled back. Nine
  vectors.
  Python 13098 passed, 2 skipped; .NET 11153 passed; conformance 8312/8312 in both. Version
  2026.11.30.72.

- **Energy separation scaled per five samples** (ADR 0656): DESA-2's energies underflowed near
  `2^−540` and overflowed near the top of the doubles, NaN for every value in both languages.
  Each output's five samples are now times `2^−e` and the amplitude `2^e` again. Four vectors.
  Python 13102 passed, 2 skipped; .NET 11157 passed; conformance 8316/8316 in both. Version
  2026.11.30.73.

- **Window figures scaled** (ADR 0657): `window_stats` gave a NaN ENBW for a window times
  `2^540` and `+∞` at `2^−540` in both languages. The window is now times `2^−e` before the
  sums and the coherent gain `2^e` after. Three vectors.
  Python 13105 passed, 2 skipped; .NET 11160 passed; conformance 8319/8319 in both. Version
  2026.11.30.74.

- **Spectral moments and shape scaled** (ADR 0658): with the frequencies times `2^540`, the
  RMS bandwidth was NaN (cubes past the doubles), and 0 at `2^−540`; skewness and kurtosis failed
  from `2^205`. Edges past `2^±200` are now divided by `2^e` first. Five vectors.
  Python 13110 passed, 2 skipped; .NET 11165 passed; conformance 8324/8324 in both. Version
  2026.11.30.75.

- **Spectral irregularity scaled** (ADR 0659): a PSD times `2^540` or `2^−540` gave NaN in both
  languages (the squared densities left the doubles). The densities are now divided by `2^e`,
  the exponent of the largest, first. Three vectors.
  Python 13113 passed, 2 skipped; .NET 11168 passed; conformance 8327/8327 in both. Version
  2026.11.30.76.

- **Hjorth parameters scaled** (ADR 0660): samples times `2^540` gave NaN mobility and
  complexity, `2^−540` raised "must vary", and `2^511` gave a `+∞` complexity, in both languages.
  The samples are now divided by `2^e` first and the activity times `2^(2e)`. Three vectors.
  Python 13116 passed, 2 skipped; .NET 11171 passed; conformance 8330/8330 in both. Version
  2026.11.30.77.

- **DFA and rescaled range scaled** (ADR 0661): samples times `2^540` gave `+∞` fluctuations, a
  zero `R/S` and NaN slopes, and `2^−540` raised "must fluctuate" or "must vary", in both
  languages. The samples are now divided by `2^e` first; DFA multiplies its fluctuations back
  after `α`. Six vectors.
  Python 13122 passed, 2 skipped; .NET 11177 passed; conformance 8336/8336 in both. Version
  2026.12.1.0.

- **Adaptive multitaper scaled** (ADR 0662): samples times `2^±300`, a sample rate times
  `2^±600` and samples times `2^540` (PSD `+∞`) all gave NaN in both languages: the adaptive
  weights square the eigenspectra. The iteration now runs on the samples times `2^−e` without
  `/fs`, and the PSD is divided by `fs` and times `2^(2e)` after it. Five vectors.
  Python 13127 passed, 2 skipped; .NET 11182 passed; conformance 8341/8341 in both. Version
  2026.12.1.1.

- **Teager energy and aggregated variance scaled** (ADR 0663): samples times `2^540` gave NaN
  Teager energies (`∞ − ∞`, the value is `±∞`) and a NaN Hurst exponent, `2^511` a NaN where
  the Teager energy is finite, and `2^−540` a false "means that vary", in both languages. The
  samples are now divided by `2^e` first and the results times `2^(2e)`. Six vectors. This
  ends the 2^+540 probe's leads. Not faults in that probe: the amplifier models,
  `gain_compression`, the CMA, RLS and Gardner loops and lattice reflection (absolute thresholds
  or limits), and the INF and zero flags (powers past the doubles, Hz alone).
  Python 13133 passed, 2 skipped; .NET 11188 passed; conformance 8347/8347 in both. Version
  2026.12.1.2.

- **Sample-rate, phase and fuzz probes** (2026-12-01): no new faults; the non-unique FIR
  designs are recorded under "Not built" → "Not unique". No code change.
  Python 13133 passed, 2 skipped; .NET 11188 passed; conformance 8347/8347 in both. Version
  2026.12.1.3.

- **MUSIC pseudospectrum** (2026-12-01, [ADR 0664](adr/0664-music-pseudospectrum.md)):
  `music_pseudospectrum` / `Spectral.MusicPseudospectrum`, real or complex samples, the
  snapshot correlation matrix with optional forward-backward averaging, scaled by a power of 2
  first. C# gets a cyclic complex Jacobi eigensolver (no dependency); Python uses `eigh`. 22
  vectors from closed forms (span of the tones' steering vectors), unit tests for resolving
  tones closer than a bin.
  Python 13163 passed, 2 skipped; .NET 11218 passed; conformance 8369/8369 in both. Version
  2026.12.1.4.

- **MUSIC re-review: exact remainder** (2026-12-01, [ADR 0665](adr/0665-music-exact-remainder.md)):
  `f/fs = 1e308` gave NaN (`(f/fs)·i` overflows) and `f/fs` past the doubles NaN, in both
  languages; the phase now starts from `fmod(f, fs)/fs`. 2 vectors from exact rationals. A
  parity probe of 300 random noisy records (orders 2 to 77, scales 2^-1070 to 2^1000,
  forward-backward or not) agreed to 1e-6 wherever the eigenvalues at the split are apart
  (gaps down to 1e-5); the 61 that differed all have `R` of rank below `p` (too few
  snapshots), which the conventions leave unspecified, and one was at an exact tone.
  Python 13165 passed, 2 skipped; .NET 11220 passed; conformance 8371/8371 in both. Version
  2026.12.1.5.

- **Responses at frequencies past fs** (2026-12-01,
  [ADR 0666](adr/0666-frequency-exact-remainder.md)): `goertzel`, `fir_response`,
  `fir_group_delay`, `sos_response`, `sos_group_delay` and
  `modulation_transfer` formed `2π·(f/fs)·n` unreduced: NaN at `f/fs = 1e308` or past the
  doubles, up to 40% off at `2^60`, in both languages. They now take `fmod(f, fs)/fs`; nothing
  changes below `fs`. 12 vectors from the defining sums at the exact alias.
  Python 13177 passed, 2 skipped; .NET 11232 passed; conformance 8383/8383 in both. Version
  2026.12.1.6.

- **Signals at frequencies past fs** (2026-12-01,
  [ADR 0667](adr/0667-signal-exact-remainder.md)): `tone`, `multitone`, `fm_tone`,
  `frequency_offset` and `frequency_shift` formed `2π·(f/fs)·n` unreduced: silent NaN at
  `f/fs = 1e308` or past the doubles, wrong samples at `2^60`, in both languages. They now take
  `fmod(f, fs)/fs`; nothing changes below `fs`. 27 vectors from the formulas at the exact alias;
  each site reverted alone fails them in both languages.
  Python 13204 passed, 2 skipped; .NET 11259 passed; conformance 8410/8410 in both. Version
  2026.12.1.7.

- **Oscillators at frequencies past fs** (2026-12-01,
  [ADR 0668](adr/0668-oscillator-exact-remainder.md)): the shared cycle phase behind sawtooth,
  square, triangle and the band-limited, PolyBLEP, PWM, hard-sync and wavetable oscillators
  formed `(f/fs)·n` unreduced: silent NaN at `f/fs = 1e308` or past the doubles, wrong at
  `2^60`, in both languages. It now takes `fmod(f, fs)/fs`. 18 vectors with `u` exact in
  fractions; the fix reverted fails 14 of them in both languages.
  Python 13222 passed, 2 skipped; .NET 11277 passed; conformance 8428/8428 in both. Version
  2026.12.1.8.

- **Slicer at rates past fs** (2026-12-01, [ADR 0669](adr/0669-slicer-exact-remainder.md)):
  `slicer` formed `(rate/fs)·n` unreduced and silently zeroed samples at `rate/fs = 1e308` or
  past the doubles, in both languages; the LFO effects reject there, the slicer had no such
  rule. It now takes `fmod(rate, fs)/fs`. 4 vectors with the gate exact in fractions; the fix
  reverted fails 2 of them in both languages.
  Python 13226 passed, 2 skipped; .NET 11281 passed; conformance 8432/8432 in both. Version
  2026.12.1.9.

- **ESPRIT frequencies** (2026-12-01, [ADR 0670](adr/0670-esprit-frequencies.md)):
  `esprit_frequencies`, least-squares ESPRIT on MUSIC's correlation matrix, real and complex
  samples, optional forward-backward. C# gets a Hessenberg + shifted-QR complex eigensolver.
  The output range is `(−fs/2, fs/2]`, and for real samples a `λ` within `2^-30` of the real axis
  is real; without both, 10 of 300 random records disagreed at `±fs/2`, now 300/300. 31 vectors
  from closed forms; the subspace choice, the sort, the `−fs/2` rule and the real-axis rule
  reverted each fail vectors in both languages.
  Python 13265 passed, 2 skipped; .NET 11321 passed; conformance 8463/8463 in both. Version
  2026.12.1.10.
- **ESPRIT eigensolver convergence** (2026-12-01,
  [ADR 0671](adr/0671-esprit-eigensolver-convergence.md)):
  C# threw "did not converge" on 9 of 20000 ordinary records with zeros. Deflation is now
  norm-wise, the Hessenberg reflector is normalized without squares, Φ is scaled and balanced
  by powers of 2, and a non-finite Φ is the rank error. Fuzz tests in both languages, 2 graded
  vectors; each change reverted fails a test except the rescale before balancing (a guard).
  Python 13269 passed, 2 skipped; .NET 11326 passed; conformance 8465/8465 in both. Version
  2026.12.1.11.
- **Correlation eigenvalues** (2026-12-01, [ADR 0672](adr/0672-correlation-eigenvalues.md)):
  `correlation_eigenvalues`, the eigenvalues of MUSIC's correlation matrix, largest first, in
  sample units squared, for choosing the signal count. 19 vectors from closed forms (impulses,
  orthogonal exponentials, 2 × 2 by hand); dropping the `4^e` rescale, the descending order or
  the overflow check fails vectors in both languages; parity probe 300/300.
  Python 13295 passed, 2 skipped; .NET 11351 passed; conformance 8484/8484 in both. Version
  2026.12.1.12.
- **Signal count selection** (2026-12-01, [ADR 0673](adr/0673-signal-count-selection.md)):
  `signal_count_selection`, Wax and Kailath's AIC and MDL on the correlation eigenvalues and the
  count minimizing each. 14 vectors (`L_k` by hand: equal values, powers of 2, `2^±1000`,
  `1e308`); dropping the sort or taking the logs unshifted fails vectors in both languages.
  Python 13313 passed, 2 skipped; .NET 11368 passed; conformance 8498/8498 in both. Version
  2026.12.1.13.
- **Root-MUSIC frequencies** (2026-12-01, [ADR 0674](adr/0674-root-music-frequencies.md)):
  `root_music_frequencies`, the roots of the MUSIC denominator polynomial nearest the circle,
  each paired with its mirror. 37 vectors (ESPRIT's records without the graded ones, and real
  Nyquist splits); the C# eigensolver now returns the eigenvalues unscaled. Parity 296/300.
  Python 13353 passed, 2 skipped; .NET 11408 passed; conformance 8535/8535 in both. Version
  2026.12.1.14.
- **Total-least-squares ESPRIT** (2026-12-01, [ADR 0675](adr/0675-tls-esprit.md)):
  `esprit_frequencies(..., total_least_squares=True)`, `Φ = −V₁₂V₂₂⁻¹` from the eigenvectors of
  `[E₁ E₂]ᴴ[E₁ E₂]`. 23 vectors (a copy of each ESPRIT value case). The fuzz found the C# QR
  iteration failing on a subnormal Wilkinson shift (`Complex.Sqrt` of `(0, −5e-324)` is
  `(0, −∞)`); the shift's root is now taken scaled.
  Python 13380 passed, 2 skipped; .NET 11436 passed; conformance 8558/8558 in both. Version
  2026.12.1.15.
- **Minimum-norm pseudospectrum** (2026-12-01, [ADR 0676](adr/0676-min-norm-pseudospectrum.md)):
  `min_norm_pseudospectrum`, Kumaresan and Tufts' `1/|e(f)ᴴ d|²`, `d` the least-norm noise
  vector with first element 1. 24 vectors from the analytic noise projector. The fuzz found `d`
  overflowing `|e(f)ᴴ d|²` to 0 when `u₁` is nearly in the signal subspace; computed as
  `(first/|e(f)ᴴ w|)²` instead.
  Python 13408 passed, 2 skipped; .NET 11464 passed; conformance 8582/8582 in both. Version
  2026.12.1.16.
- Min-norm parity probe (2026-12-01): 300 noisy records (complex, or real; `2^±300`; both
  forms; 23 frequencies each), Python's values run in C#. 264 of the 266 records with at least
  `p` snapshots agree within `10⁻⁹`; the other two differ only at `fs/2`, a real
  forward-backward record whose one noise vector is symmetric, so the value is `+inf` exactly
  and each language gives 1 over its rounding (about `1e30`). The 34 records with fewer
  snapshots than `p` differ in MUSIC as well (rank below `p`, not specified).
- **Eigenvector pseudospectrum** (2026-12-01, [ADR 0677](adr/0677-eigenvector-pseudospectrum.md)):
  `eigenvector_pseudospectrum`, Johnson's `1/Σ|e(f)ᴴ v_k|²/λ_k` over the noise eigenpairs, in
  sample units squared, weighted by `λ_min/λ_k` so a subnormal `λ_k` cannot overflow `1/λ_k`.
  26 vectors from a stdlib Jacobi eigensolver on `R`'s real embedding, with the `m = 2` closed
  forms. Parity probe: 231 of 232 full-rank records agree within `10⁻⁹`, the other at `fs/2`
  (min-norm's symmetric noise vector, `+inf` exactly); rank below `p` differs as for MUSIC.
  Python 13443 passed, 2 skipped; .NET 11499 passed; conformance 8608/8608 in both. Version
  2026.12.1.17.
- **Capon spectrum** (2026-12-01, [ADR 0678](adr/0678-capon-spectrum.md)): `capon_spectrum`,
  the minimum-variance power `1/(e(f)ᴴ R̂⁻¹ e(f))`, `R̂` the mean snapshot correlation, in
  sample units squared (`|A|² + σ²/m` at a tone in white noise), through the eigenpairs with
  the eigenvector method's `λ_min/λ_k` weights. Fewer than `m` snapshots is rejected by count.
  28 vectors from a stdlib Cholesky solve of `R̂`, with the impulse (`1/m²`) and `m = 2`
  closed forms. Parity probe: all 234 non-singular random records agree within `10⁻⁹`.
  Python 13480 passed, 2 skipped; .NET 11536 passed; conformance 8636/8636 in both. Version
  2026.12.1.18.
- **Exponential amplitudes** (2026-12-01, [ADR 0679](adr/0679-exponential-amplitudes.md)):
  `exponential_amplitudes`, the least-squares complex amplitudes of exponentials at given
  frequencies (such as ESPRIT's), time 0 at the first sample; `numpy.linalg.lstsq` in Python,
  Householder QR in C#. Exact aliases (remainders equal or `fs` apart) are rejected. 23 vectors
  from a stdlib Cholesky solve of the normal equations, with noiseless, Euler and DFT-bin closed
  forms. Parity probe: all 300 well-separated random fits agree within `10⁻⁹`.
  Python 13511 passed, 2 skipped; .NET 11567 passed; conformance 8659/8659 in both. Version
  2026.12.1.19.
- **Covariance-method AR PSD** (2026-12-01, [ADR 0680](adr/0680-covariance-method-psd.md)):
  `covariance_method_psd`, the AR coefficients fitted in least squares to the forward prediction
  errors, and with `modified` the backward ones too (Marple), by Householder QR in both languages;
  the C# QR is now shared with the exponential amplitudes. More equations than `order` are
  required (exactly `order` fit exactly). 23 vectors from a stdlib Cholesky solve of the normal
  equations, `[1, 2, 3]` pinned to fractions. Parity probe: 300/300 random records agree.
  Python 13552 passed, 2 skipped; .NET 11603 passed; conformance 8682/8682 in both. Version
  2026.12.1.20.
- **Blackman-Tukey PSD** (2026-12-01, [ADR 0681](adr/0681-blackman-tukey-psd.md)):
  `blackman_tukey_psd`, the correlogram: the biased autocorrelation to `max_lag`, times a named
  symmetric lag window of length `2L + 1` (default `hann`), transformed on `nfft ≥ 2L + 1` bins
  and folded as Welch; `enbw_hz` is the spectral window's width. Negative values are kept. 28
  vectors from stdlib sums, with impulse, periodogram and a hand-negative `[1, 1, 1]` case.
  Python's own `max_lag` check is shadowed by `autocorrelation`'s (an equivalent mutant). Parity
  probe: 300/300 random records, all seven windows, scales `2^−600` to `2^520`.
  Python 13592 passed, 2 skipped; .NET 11642 passed; conformance 8710/8710 in both. Version
  2026.12.1.21.
- **Yule-Walker and Burg PSDs at extreme scales** (2026-12-01,
  [ADR 0682](adr/0682-ar-psd-sample-scaling.md)): a re-review after ADR 0681 found both rejected
  valid records whose samples were below about `2^−530` (the squares underflowed: "r[0] must be
  positive", "the prediction errors vanish") and broke above about `2^511`. Both now fit the
  samples divided by `2^e` and multiply the density back by `4^e`, as the covariance method.
  Regression tests in both languages (records times `2^−540` to `2^600` with matching rates,
  exact), and two vectors per suite. Welch still underflows to 0 when tiny samples meet a tiny
  rate (a true density of `2^−200` from samples at `2^−600` and `fs = 2^−1000`); not fixed.
  Python 13604 passed, 2 skipped; .NET 11654 passed; conformance 8714/8714 in both. Version
  2026.12.1.22.
- **Welch, spectrogram and plain multitaper PSDs at extreme scales** (2026-12-01,
  [ADR 0683](adr/0683-welch-multitaper-scaled.md)): the lead from ADR 0682. Welch (mean, median,
  every detrend), the spectrogram and the non-adaptive multitaper PSD gave 0 for samples at
  `2^−600` with `fs = 2^−1000` (true density `2^−200`) and `+∞` at `2^600` with `fs = 2^1000`.
  Welch and the spectrogram now scale the samples past `2^±200` as ADR 0655 does for
  cross-spectra; the plain multitaper estimate scales them as the adaptive one already did.
  Exact-scaling tests in both languages, and five vectors (three hand cases, two multitaper)
  that failed before. The probe found the cross-spectra, AR PSDs, Blackman-Tukey, the F-test and
  Capon already exact. (The commit first called Capon a lead; its NaN was the probe's own 0/0.)
  Python 13628 passed, 2 skipped; .NET 11685 passed; conformance 8720/8720 in both. Version
  2026.12.1.23.
- **Welch and spectrogram overflow without a warning** (2026-12-01, re-review of
  [ADR 0683](adr/0683-welch-multitaper-scaled.md)): a parity probe of 300 random records at
  scales `2^±700` with rates `2^±1000` agreed on 298. The other 2 were `nperseg = 2` with
  linear detrending, where every segment is exactly a line and both languages return their own
  rounding residue. Not a fault. The probe also showed that Python's Welch PSD and
  spectrogram raised NumPy's overflow warning for a correct `+∞` density when the samples are
  below the `2^200` threshold. That became an exception under warnings-as-errors, so overflow
  is now ignored there. Tests in both languages.
  Python 13634 passed, 2 skipped; .NET 11691 passed; conformance 8720/8720 in both. Version
  2026.12.1.24.
- **Short-time Fourier transform and its inverse** (2026-12-02,
  [ADR 0684](adr/0684-stft.md)): `stft` keeps each spectrogram segment's complex DFT, unscaled,
  every bin in FFT order; `istft` is Griffin and Lim's least-squares weighted overlap-add, exact
  to rounding wherever a window weight is not 0, 0 where every weight is 0, and the nearest
  signal for modified rows. Tiny window edges are divided by a power of two so their squares do
  not underflow. Both runners now compare 2-D complex results. Tests in both languages, 14
  vectors from the defining sums.
  Python 13669 passed, 2 skipped; .NET 11727 passed; conformance 8734/8734 in both. Version
  2026.12.2.0.
- **Scale-backs past the doubles without a warning** (2026-12-02,
  [ADR 0685](adr/0685-scale-back-overflow.md)): Python's `aggregated_variance`,
  `teager_energy`, `detrended_fluctuation` and `analytic_signal` raised NumPy's overflow warning
  for a correct `±∞` result, an exception under warnings-as-errors. Three vectors did it; a grep
  of every unguarded positive `np.ldexp` and probes found the other two. Overflow is now ignored
  there. C# already gave `±∞`. Tests in both languages.
  Python 13673 passed, 2 skipped; .NET 11731 passed; conformance 8734/8734 in both. Version
  2026.12.2.1.
- **Burg's fit and AR order selection at any scale** (2026-12-02,
  [ADR 0686](adr/0686-burg-scaled.md)): records whose squares leave the doubles (samples near
  `2^1000` or `2^−900`) raised "|k| ≥ 1" or "the errors vanish" in both languages. Now the
  recursion runs at a power-of-2 scale. The filter and reflections are bit for bit the
  unit-scale ones, the errors and FPE are scaled back (`+∞`, 0 or subnormal), and the AIC stays
  finite with the same orders. Tests and mutants in both languages; 4 scaled hand vectors. The
  probe that found this recorded more scale leads in Next.
  Python 13685 passed, 2 skipped; .NET 11743 passed; conformance 8738/8738 in both. Version
  2026.12.2.2.
- **Higuchi and Katz dimensions at any scale** (2026-12-02,
  [ADR 0687](adr/0687-higuchi-katz-scaled.md)): at `2^1023` Higuchi returned NaN in both
  languages and Katz raised in Python; C# Katz overflowed from `2^512`. Past `2^±200` Higuchi
  now runs at a power-of-2 scale, and Katz past `2^200` scales its samples and unit step
  together. Results within the threshold are bit for bit as before. Tests and mutants in both
  languages; 4 scaled vectors.
  Python 13693 passed, 2 skipped; .NET 11751 passed; conformance 8742/8742 in both. Version
  2026.12.2.3.
- **Diversities of shares at any scale** (2026-12-02,
  [ADR 0688](adr/0688-diversity-scaled.md)): at `2^1023` the totals of the Hill number and the
  Rényi, Tsallis and Patil–Taillie diversities overflowed, so every share was 0. Python raised
  or warned and C# gave NaN or a wrong value, and the evenness and Sharma–Mittal measures built
  on them failed the same way. The values are now scaled by a power of 2 first, which is exact,
  so results in the normal range are unchanged. Tests and mutants in both languages; 4 hand
  vectors at a total of `2^1024`.
  Python 13725 passed, 2 skipped; .NET 11783 passed; conformance 8746/8746 in both. Version
  2026.12.2.4.
- **Runs test at any scale** (2026-12-02, [ADR 0689](adr/0689-runs-test-scaled.md)): at `2^1023`
  the sum overflowed and the test raised, and among the subnormals the mean rounded onto the
  samples, dropping them; both languages. The samples are now scaled by a power of 2, down only
  as far as keeps the sum finite and up near the subnormals. Records that were not near either
  limit are not scaled. Tests and mutants in both languages; 3 vectors from rationals.
  Python 13732 passed, 2 skipped; .NET 11790 passed; conformance 8749/8749 in both. Version
  2026.12.2.5.
- **Spectral variation at any scale** (2026-12-02, [ADR
  0690](adr/0690-spectral-variation-scaled.md)): with frames near `2^1023` the squares
  overflowed and the result was NaN; near `2^−1000` they underflowed and Python raised
  `ZeroDivisionError`. Both languages. Each frame is now divided by a power of 2 of its own,
  exactly, so normal-range results are unchanged to the bit. Tests and mutants in both
  languages; 2 scaled vectors.
  Python 13737 passed, 2 skipped; .NET 11795 passed; conformance 8751/8751 in both. Version
  2026.12.2.6.
- **Bray–Curtis at any scale** (2026-12-02, [ADR 0691](adr/0691-bray-curtis-scaled.md)): records
  near `2^1023` overflowed both sums and gave NaN, in both languages. They are now scaled down by
  a power of 2, only as far as keeps the sums finite; records that were already finite are not
  scaled. Tests and mutants in both languages; 2 vectors from rationals.
  Python 13741 passed, 2 skipped; .NET 11799 passed; conformance 8753/8753 in both. Version
  2026.12.2.7.
- **Energy distance at any scale** (2026-12-02, [ADR 0692](adr/0692-energy-distance-scaled.md)):
  samples near `2^1023` overflowed a gap sum and gave NaN, in both languages. The gaps are now
  taken at a power-of-2 scale and the distance is scaled back, so a distance past the doubles is
  `+∞`. Samples that were already finite are unchanged to the bit. Tests and mutants in both
  languages; 2 vectors from rationals.
  Python 13747 passed, 2 skipped; .NET 11805 passed; conformance 8755/8755 in both. Version
  2026.12.2.8.
- **Cronbach's alpha and ICC(3,1) at any scale** (2026-12-02,
  [ADR 0693](adr/0693-cronbach-icc-scaled.md)): near `2^1023` they gave NaN, and near `2^−1000`
  they raised "no spread", in both languages. Past `2^±200` the entries are now taken at a
  power-of-2 scale, exactly, and within that range results are unchanged to the bit. Tests and
  mutants in both languages; 4 vectors from rationals. The every-op probe's other leads are in
  Next.
  Python 13757 passed, 2 skipped; .NET 11815 passed; conformance 8759/8759 in both. Version
  2026.12.2.9.
- **Spectral moments and shape with the PSD at any scale** (2026-12-02,
  [ADR 0694](adr/0694-spectral-density-scaled.md)): with a PSD near `2^1018`, the centroid was
  `+∞`, the RMS bandwidth NaN and the shape raised, though the power was finite; with a subnormal
  PSD all three drifted. This was so in both languages. Past `2^±200` the density is now taken at a
  power-of-2 scale, exactly, and within that range results are unchanged to the bit. Tests and
  mutants in both languages; 4 vectors from rationals.
  Python 13765 passed, 2 skipped; .NET 11823 passed; conformance 8763/8763 in both. Version
  2026.12.2.10.
- **SVD entropy and Fisher information at any scale** (2026-12-02,
  [ADR 0695](adr/0695-svd-shares-scaled.md)): near `2^1023` the SVD overflowed, and both gave 0
  or `−0` instead of their values; below the normals they drifted. This was so in both languages,
  and C#'s Jacobi also underflowed at `2^−1000`. Past `2^±200` the samples are now taken at a
  power-of-2 scale, exactly. Tests and mutants in both languages; 4 vectors.
  Python 13775 passed, 2 skipped; .NET 11833 passed; conformance 8767/8767 in both. Version
  2026.12.2.11.
- **The Allan-family deviations at any scale** (2026-12-02,
  [ADR 0696](adr/0696-allan-family-scaled.md)): with samples near `2^1023`, the Allan, modified
  Allan, Hadamard and time deviations were `∞` or NaN, and near `2^−1000` they were 0, in both
  languages. Past `2^±200` the samples are now taken at a power-of-2 scale and the deviations
  scaled back, exactly. Tests and mutants in both languages; 8 vectors.
  Python 13794 passed, 2 skipped; .NET 11852 passed; conformance 8775/8775 in both. Version
  2026.12.2.12.
- **NaN leads of the every-op probe** (2026-12-02): `decimate`, `resample`, `goertzel` and the
  vocoder checked at `2^1020`, `2^−1000` and `2^−1060`: exact to the bit wherever the output
  fits, and only subnormal outputs round. The overflow warnings for results past the doubles
  are kept. No code change.
  Python 13794 passed, 2 skipped; .NET 11852 passed; conformance 8775/8775 in both. Version
  2026.12.2.13.
- **Cell-averaging CFAR** (2026-12-02, [ADR 0697](adr/0697-ca-cfar.md)): `ca_cfar` /
  `Dsp.CaCfar` give each cell's threshold `expm1(−ln(pfa)/N)·S` from its training cells inside
  the record, and the indices of the cells above theirs. Past `2^±200` the power is taken at a
  power-of-2 scale. Tests and mutants in both languages; 15 vectors.
  Python 13829 passed, 2 skipped; .NET 11885 passed; conformance 8790/8790 in both. Version
  2026.12.2.14.
- **Notch and peak filters** (2026-12-02, [ADR 0698](adr/0698-notch-peak.md)): `notch_filter`
  and `peak_filter` / `Dsp.NotchFilter` and `Dsp.PeakFilter` give one section each, the
  bilinear transforms of `(s² + 1)/(s² + s/q + 1)` and `(s/q)/(s² + s/q + 1)`, prewarped to the
  centre. Tests and mutants in both languages; 22 vectors.
  Python 13874 passed, 2 skipped; .NET 11922 passed; conformance 8812/8812 in both. Version
  2026.12.2.16.
- **Ordered-statistic CFAR** (2026-12-02, [ADR 0699](adr/0699-os-cfar.md)): `os_cfar` /
  `Dsp.OsCfar` set each threshold to `α` times the `k`-th smallest training cell,
  `k = ⌈rank·N/(2·train)⌉`, with `α` bisected so that exponential noise crosses it with
  probability `pfa` at every cell. Tests and mutants in both languages; 15 vectors.
  Python 13905 passed, 2 skipped; .NET 11953 passed; conformance 8827/8827 in both. Version
  2026.12.2.17.
- **CA-CFAR's tiny `pfa`** (2026-12-02, amendment to [ADR 0697](adr/0697-ca-cfar.md)): a `pfa`
  whose multiplier passes the doubles raised `OverflowError` in Python and gave NaN thresholds
  in C#; it is now `invalid_argument` in both, and C#'s `Spectral.ExpM1` gives `+∞` past the
  doubles instead of NaN. Tests and mutants in both languages; 1 vector.
  Python 13908 passed, 2 skipped; .NET 11956 passed; conformance 8828/8828 in both. Version
  2026.12.2.18.
- **Greatest-of and smallest-of CFAR** (2026-12-02, [ADR 0700](adr/0700-go-so-cfar.md)):
  `go_cfar` and `so_cfar` / `Dsp.GoCfar` and `Dsp.SoCfar` set each threshold to `α` times the
  greater or smaller side mean, with `α` bisected on the closed-form false-alarm probability in
  logs; a cell with one side uses CA-CFAR's threshold. OS-CFAR shares the bisection. Tests and
  mutants in both languages; 32 vectors.
  Python 13971 passed, 2 skipped; .NET 12019 passed; conformance 8860/8860 in both. Version
  2026.12.2.19.
- **C#'s expm1 from 703 to 709.78** (2026-12-02): `Spectral.ExpM1` multiplied `exp(x) − 1` by
  `x` before dividing by `ln(exp(x))`, which passes the doubles above about 703 though the result
  does not. CA-CFAR with one training cell and `pfa` 1e-306 raised, μ-law expansion with `μ`
  1e306 gave `∞`, and Sharma–Mittal at degree −1015 gave `∞`. There it now returns
  `exp(x) − 1` uncorrected, which is exact to rounding that far up. Tests in both languages; 3
  vectors; mutants in C#.
  Python 13977 passed, 2 skipped; .NET 12025 passed; conformance 8863/8863 in both. Version
  2026.12.2.20.
- **Tsallis terms of a share near the smallest double** (ADR 0701, 2026-12-02): the Tsallis
  and Patil–Taillie diversities and Tsallis evenness gave `∞` for a share near `2^−1074` at an
  order below about 0.05, where `expm1((q − 1) ln p)` passes the doubles though
  `p·expm1(...) = p^q − p` is at most 1. Such a term is now `p^q`. Tests, mutants in both
  languages; 6 vectors.
  Python 13991 passed, 2 skipped; .NET 12039 passed; conformance 8869/8869 in both. Version
  2026.12.2.21.
- **Sharma–Mittal past `exp`'s range** (2026-12-02): with `x = (1 − r) R` above about 709.78,
  Python raised `OverflowError` and C# gave `∞`, though `expm1(x)/(1 − r)` is finite up to about
  `709.78 + ln(1 − r)` (two equal shares at degree −1030: `2^1031/1031`). Past 709 both now give
  `exp(x − ln(1 − r))`, and `+∞` once that passes the doubles. Tests, mutants in both languages; 2
  vectors.
  Python 13995 passed, 2 skipped; .NET 12043 passed; conformance 8871/8871 in both. Version
  2026.12.2.22.
- **Fleiss' kappa of huge counts** (ADR 0702, 2026-12-02): from counts near `2^512` the row
  term's squares passed the doubles and κ was NaN without an error, in both languages. The counts
  are now scaled by the power of 2 that brings the largest into [1, 2), exactly; ordinary results
  are bit for bit as before. Tests, mutants in both languages; 2 vectors.
  Python 13999 passed, 2 skipped; .NET 12047 passed; conformance 8873/8873 in both. Version
  2026.12.2.23.
- **Spectral flatness far from 1** (ADR 0703, 2026-12-02): the geometric mean took the logs of
  the densities whole, so at a level near `2^900` their rounding reached `G` as up to `4e-14`, and
  a flat PSD gave flatness above 1 at about half of levels; a subnormal `G` also cost `G/A` bits.
  Both languages now split each density's exponent from its log, take flatness from the log ratio
  clamped at 0 and keep `G ≤ A`; worst error on random PSDs went from `2.4e-13` to `9e-15`.
  Tests, mutants in both languages; 3 vectors worked by hand.
  Python 14009 passed, 2 skipped; .NET 12057 passed; conformance 8876/8876 in both. Version
  2026.12.2.24.
- 2026-12-02: two-dimensional cell-averaging CFAR (ADR 0704): `ca_cfar_2d` and `Dsp.CaCfar2D`,
  a rectangle of training cells round a guard rectangle, clipped to the map, with each cell's
  multiplier from its own count; one row is `ca_cfar` exactly; power-of-2 scaling as in 1-D; an
  empty JSON array now matches an empty result of any shape in both runners. Tests and mutants
  in both languages, 19 vectors.
  Python 14062 passed, 2 skipped; .NET 12106 passed; conformance 8895/8895 in both. Version
  2026.12.2.25.
- 2026-12-02: two-dimensional ordered-statistic CFAR (ADR 0705): `os_cfar_2d` and
  `Dsp.OsCfar2D`, the training cells of `ca_cfar_2d` with `rank` counted among a full window's
  and `k = ⌈rank·N/N_full⌉` at each cell; one row is `os_cfar` bit for bit; the 2-D argument
  checks and scaling are now shared. Tests and mutants in both languages, 16 vectors.
  Python 14113 passed, 2 skipped; .NET 12156 passed; conformance 8911/8911 in both. Version
  2026.12.2.26.
- 2026-12-02: CFAR thresholds scaled back from the multiplier's mantissa (ADR 0706): with a
  record past `2^−200` and a multiplier near the top of the doubles, `ca_cfar` and `ca_cfar_2d`
  gave `+∞` for thresholds near `1.8e7`, in both languages; `k·S` at the scale is now reported
  as `m·S·2^(j+e)`, bit for bit as before wherever `k·S` is normal. Tests and mutants in both
  languages, 2 vectors. Found by the re-review of ADRs 0697–0705, as were the next two leads.
  Python 14117 passed, 2 skipped; .NET 12160 passed; conformance 8913/8913 in both. Version
  2026.12.2.27.
- 2026-12-02: CFAR multipliers up to the largest double (ADR 0707): the multiplier bisection
  of `os_cfar`, `os_cfar_2d`, `go_cfar` and `so_cfar` doubled `hi` from
  `2^1023` to `+∞` and called that "passes the doubles", so `os_cfar([v] × 3, 0, 1, 2, 1e−308)`
  raised though its `α = 1e308` fits; its last step is now to the largest double. Those four now
  scale their thresholds back as `ca_cfar` does (ADR 0706): `go_cfar` at `1e−308` on a record
  near `2^−1000` gave `+∞` at its ends, which ADR 0706 wrongly said could not happen (corrected
  there). Bit for bit as before wherever `α·x` is normal. Tests and mutants in both languages, 3
  vectors from closed forms; the generators scale thresholds past `2^1000` before rounding.
  Python 14122 passed, 2 skipped; .NET 12165 passed; conformance 8916/8916 in both. Version
  2026.12.2.28.
- 2026-12-02: Spectral flatness vectors that could not fail: `subnormal_geometric_mean` and
  `geometric_mean_past_exp` carried `abs` 1e-300 against a geometric mean near `1e−312` and a
  flatness near `5e−316`, so any value there passed. Their `abs` is now 1e-323, two subnormal
  steps; a geometric mean off by `2^−20`, as before ADR 0703, now fails where it passed. Both
  languages match the closed forms exactly. No code change.
  Python 14122 passed, 2 skipped; .NET 12165 passed; conformance 8916/8916 in both. Version
  2026.12.2.29.
- 2026-12-02: C# ordered-statistic CFAR past `N_full = 46340`: `OsCfar` and `OsCfar2D` formed
  `rank·count` in `int`, so `OsCfar` of 46343 ones with `train` 23171 and `rank` 46342 got a
  negative `k` and threw "pfa is too small" after 13 minutes, where Python gives a threshold; the
  product is now a `long`. Confirmed by a one-off probe before and after (pfa of the middle cell's
  `α` 0.5 to 7e-15); no suite test or vector, since the input takes about 13 minutes in C#.
  Python 14122 passed, 2 skipped; .NET 12165 passed; conformance 8916/8916 in both. Version
  2026.12.2.30.
- 2026-12-02: CA-CFAR sums in order: Python's `ca_cfar_2d` summed its rectangles with
  sliding-window sums and `ca_cfar` with `np.sum`, in different orders, so one row differed from
  `ca_cfar` in the last bit at `train` 20, though ADR 0704 said "exactly" (amended there), and a
  one-sided `go_cfar` or `so_cfar` end now differed from `ca_cfar` the same way. Each side, and
  each rectangle in row-major order, is now summed first to last, as C# does, and written in the
  conventions. Exact one-row and end-cell tests in both languages; mutants caught.
  Python 14125 passed, 2 skipped; .NET 12168 passed; conformance 8916/8916 in both. Version
  2026.12.2.31.
- 2026-12-03: C# CFAR size checks in `long`: `2 (guard + train) + 1` was formed in `int`, so a
  guard or train near `2^30` wrapped it negative and the check passed; `CaCfar` with train
  `int.MaxValue` gave negative thresholds, `GoCfar` hung, others threw `IndexOutOfRange` or the
  wrong message, where Python raises. `CfarPower` and `CfarMap` now check in `long`. 8 vectors
  (guard or train past a 32-bit int, each CFAR), failing in C# before; the column-check mutant
  caught. Not fixed: past about 1.4e9 cells the 1-D window ends `n + guard + train + 1` and the
  2-D `N_full` could still pass `int`; such a record is over 11 GB and is not tested.
  Python 14133 passed, 2 skipped; .NET 12176 passed; conformance 8924/8924 in both. Version
  2026.12.3.1.
- 2026-12-03: CFAR thresholds from a subnormal training sum (ADR 0708): the scale-back of ADR
  0706 formed `m S` with `k = m 2^j`, which rounds in the subnormals when `S` is subnormal at the
  scale, though `k S` is normal; `ca_cfar([0, 3 x 2^-1074, 0, 0, 1], 0, 1, 1e-30)` gave
  1.253e-293 in Python and 1.566e-293 in C# for 1.482e-293. `S` is now split as `k` is, so the
  threshold is `m m_S 2^(j+j_S+e)`, the same in both languages and `k S 2^e` wherever `k S` is
  normal. ADR 0706 corrected. Tests in both languages for all six detectors and 6 vectors, all
  failing before.
  Python 14145 passed, 2 skipped; .NET 12188 passed; conformance 8930/8930 in both. Version
  2026.12.3.3.
- 2026-12-03: Greatest-of and smallest-of CFAR means summed in order: Python's two-sided cells
  took each side's mean with `np.sum`, pairwise past 8 cells, where C# adds first to last, so the
  thresholds differed in the last bit; both now add first to last, written in the conventions.
  Exact tests in both languages (Python's failing before); the vectors' generator already summed
  in order.
  Python 14147 passed, 2 skipped; .NET 12190 passed; conformance 8930/8930 in both. Version
  2026.12.3.4.
- 2026-12-03: Ordered-statistic CFAR multiplier summed in order: Python added the bisection's
  `log1p` terms with `math.fsum`, C# first to last, so `alpha` differed in the last bit (129 of
  246 probed cases); Python now adds first to last, written in the conventions. Exact tests in
  both languages (Python's failing before; the C# one catches a reversed loop). Limitation, not
  fixed: `expm1`/`log1p` (Kahan's forms in C#, libm in Python) still differ by an ulp or two, so
  the thresholds are compared within tolerance; written in `docs/testing.md`.
  Python 14151 passed, 2 skipped; .NET 12194 passed; conformance 8930/8930 in both. Version
  2026.12.3.5.
- 2026-12-03: Python array dtypes in `dsp` (ADR 0709): ADR 0622 said no array argument took
  bools, strings or times as numbers, but a probe of all 720 ops (each numeric array swapped for
  bools, digit strings and an object `10**400`) flagged 220, 118 in `dsp`, whose `_vector`,
  `_taps`, `_sos` and several direct conversions had no dtype check. They now go through
  `sample_values`, `real_values` or a new `_reals`; the probe flags no `dsp` op. 18 more
  arguments in `test_numeric_arrays.py`, whose 155 bad cases all failed before. Python only; the
  other modules are in Next.
  Python 14324 passed, 2 skipped; .NET 12194 passed; conformance 8930/8930 in both. Version
  2026.12.3.6.
- 2026-12-03: Python array dtypes in `spectral` (ADR 0709): its `_vector` and cross-spectrum
  inputs now check with `sample_values`, and 31 direct conversions (frequencies, PSDs, offsets,
  bands, notches, harmonic heights and orders, windows) use `reals`, now shared in `_checks`.
  The probe flagged 53 `spectral` ops and now flags none; the cross-spectrum functions also
  accept object arrays of numbers, which they refused. 123 new bad cases, all failing before.
  Python only.
  Python 14461 passed, 2 skipped; .NET 12194 passed; conformance 8930/8930 in both. Version
  2026.12.3.7.
- 2026-12-03: Python array dtypes in `measurements` (ADR 0709): 14 sample and impulse-response
  conversions now check with `sample_values` first, and 11 direct conversions (dB levels and
  edges, offsets, noise figures, gains, powers, percents, MTFs) use `reals`. The probe flagged
  31 `measurements` ops; now only `lempel_ziv_complexity`'s bits take bools, which ADR 0709
  allows for every bit argument. 85 new bad cases, all failing before. Python only.
  Python 14556 passed, 2 skipped; .NET 12194 passed; conformance 8930/8930 in both. Version
  2026.12.3.8.
- 2026-12-03: `bit_errors` checks its bits: neither language checked that the two sequences
  held 0s and 1s, so `[0, 2]` against `[0, 2]` counted no errors and Python took digit strings
  and huge ints; both now refuse any other value, written in the conventions (Bits and symbols)
  and ADR 0709. Two new vectors, failing in both languages before.
  Python 14558 passed, 2 skipped; .NET 12196 passed; conformance 8932/8932 in both. Version
  2026.12.3.9.
- 2026-12-03: Python array dtypes in `channel` and `waveforms` (ADR 0709): the Farrow samples
  check with `sample_values`, and the Farrow delays, `color_noise`'s white samples and the
  waveform vectors use `reals`; 70 new bad cases, all failing before. The probe's last flags are
  bits taking bools, valid huge counts, and adapter artifacts (each refuses when called
  directly), so the dtype lead is closed. Python only.
  Python 14636 passed, 2 skipped; .NET 12196 passed; conformance 8932/8932 in both. Version
  2026.12.3.10.
- 2026-12-03: `os_cfar_2d` memory bounded: Python held every window of a row at once with a
  sorted copy (290 MB at a 3 x 2001 map, train (1, 1000); 62 MB in the new test, which failed
  before); rows now go in column blocks of about `2^16` cells, with thresholds equal bit for bit
  to before. A second test checks cells either side of the block edges against the definition;
  mutants of the block size and of the k-th pick each fail one. The cost half of the lead is a
  limitation (Not built). Python only.
  Python 14638 passed, 2 skipped; .NET 12196 passed; conformance 8932/8932 in both. Version
  2026.12.3.11.
- 2026-12-03: Python complex array dtypes in `channel` (ADR 0709 correction): the dtype probe
  had swapped only arrays the vectors gave as real, so arguments given only as complex were
  never tried; swapping those flagged 42 more ops. In `channel` every samples conversion now
  checks with `sample_values`, and so do `memory_polynomial`'s coefficients and `multipath`'s
  gains, which now take object arrays of numbers (they and `multipath`'s samples refused
  them). 120 new bad cases, 113 failing before, and two accept cases failing before. Python
  only. Python 14773 passed, 2 skipped; .NET 12196 passed; conformance 8932/8932 in both. Version
  2026.12.3.12.
- 2026-12-03: Python complex array dtypes in `sync` (ADR 0709 correction): the estimators'
  shared input, the carrier loop's symbols, Gardner's samples and the equalizers' samples,
  training and initial taps now check with `sample_values`; the probe flagged 17 `sync` ops.
  168 new bad cases, all failing before. Python only.
  Python 14962 passed, 2 skipped; .NET 12196 passed; conformance 8932/8932 in both. Version
  2026.12.3.13.
- 2026-12-03: Python complex array dtypes in `modulation` (ADR 0709 correction): the hard and
  LLR demappers' symbols and `fsk_demod_noncoherent`'s samples now check with `sample_values`;
  72 new bad cases, all failing before. Python only.
  Python 15043 passed, 2 skipped; .NET 12196 passed; conformance 8932/8932 in both. Version
  2026.12.3.14.
- 2026-12-03: Python complex array dtypes, last three (ADR 0709 correction): `evm`'s two
  sequences, `am_am_pm`'s input and output and `kay_frequency`'s samples now check with
  `sample_values`; 40 new bad cases, all failing before. The probe rerun on complex arrays
  flags no op, so the Next item is closed. Python only.
  Python 15088 passed, 2 skipped; .NET 12196 passed; conformance 8932/8932 in both. Version
  2026.12.3.15.
- 2026-12-03: Hodrick–Prescott trend (ADR 0710): `hodrick_prescott(samples, smoothing)` in
  `dsp` (C# `Dsp.HodrickPrescott`), solved through the cycle form `D₂ᵀ(I/λ + D₂D₂ᵀ)⁻¹D₂y` by
  banded `LDLᵀ` at a power-of-2 scale, so the matrix entries stay below 7 for any `λ`: about
  `10⁻¹⁴` from the exact answer at `λ = 10¹²`, where a dense solve was off by `10⁻⁴`. 19
  vectors from exact rational solves of `(I + λD₂ᵀD₂)t = x`, one checked by hand; mutants
  caught in both languages.
  Python 15139 passed, 2 skipped; .NET 12224 passed; conformance 8951/8951 in both. Version
  2026.12.3.16.
- 2026-12-03: Hodrick–Prescott accuracy recorded (ADR 0710, re-review): against exact solves the
  error grows with `n` at large `λ`, about `2·10⁻¹⁰` at `n = 200`, `λ = 10⁸` and `2·10⁻⁹` at
  `n = 400`, `λ = 10¹²`, since the solved matrix's condition is near `min(16λ, n⁴)`. Recorded as
  a limitation; the ADR had quoted only `n = 30`. Docs only.
  Python 15139 passed, 2 skipped; .NET 12224 passed; conformance 8951/8951 in both. Version
  2026.12.3.17.
- 2026-12-03: Prony's method (ADR 0711): `prony(samples, order)` in `spectral` and
  `Spectral.Prony`, returning `PronyModel(poles, amplitudes)`; forward least-squares linear
  prediction, poles from the companion matrix, amplitudes by a Vandermonde least-squares fit,
  both by Householder QR, ordered by angle then magnitude; 18 vectors from exact rational sums of
  chosen modes, one checked by hand. Mutants caught: Python 4 of 6, C# 4 of 4. Survivors: the
  `−π` rule (no multi-pole case found that lands on `−π`) and Python's zero-pivot check (NumPy
  raises its `ValueError` subclass anyway). Not built: a noise-robust variant.
  Python 15181 passed, 2 skipped; .NET 12248 passed; conformance 8969/8969 in both. Version
  2026.12.3.18.
- 2026-12-03: ESPRIT model of damped exponentials (ADR 0712): `esprit_model(samples,
  num_signals, order, *, total_least_squares=False)` in `spectral` and `Spectral.EspritModel`,
  returning Prony's `PronyModel`: the poles are ESPRIT's rotation eigenvalues, now computed by one
  helper that `esprit_frequencies` shares, and the order and amplitudes are Prony's, by one shared
  fit. 19 vectors from exact rational sums of chosen modes, one checked by hand; a noise test in
  each language checks it is far less biased than Prony. Mutants caught: Python 3 of 3, C# 3 of 3
  (the real-axis rule only after a C# test was added for it).
  Python 15215 passed, 2 skipped; .NET 12273 passed; conformance 8988/8988 in both. Version
  2026.12.3.19.
- 2026-12-03: LOWESS (ADR 0713): `lowess(samples, span, *, iterations=3)` in `dsp` and
  `Dsp.Lowess`, Cleveland's robust locally weighted line on uniform samples: windows of `span`
  samples, tricube weights, bisquare robustness passes at six median absolute residuals, an early
  stop when the fit is exact up to rounding on half the samples, at a power-of-2 scale. 21
  vectors from an exact rational evaluation (robustness weights rounded to 2^-256, since exact
  ones grow to 500 000-bit denominators), one checked by hand. Mutants caught: Python 6 of 7
  (the tie rule for the window is equivalent on uniform samples, now said in the ADR), C# 6 of 6;
  the early stop and the zero-weight fallback were caught only after a vector was added for each.
  Python 15255 passed, 2 skipped; .NET 12302 passed; conformance 9009/9009 in both. Version
  2026.12.3.20.
- 2026-12-03: Step response (ADR 0714): `step_response(samples, sample_rate, *, initial=None,
  final=None, settling_band=0.02, rise_low=0.1, rise_high=0.9)` in `measurements` and
  `Measurements.StepResponse`, returning rise time, settling time, overshoot, undershoot, peak and
  peak time; times interpolated on the straight line between samples, the first reach of each
  level for the rise, the last entry into the band for settling, NaN for an event that does not
  happen, at a power-of-2 scale. 24 vectors from an exact rational evaluation in the samples'
  own units, one checked by hand. Mutants caught: Python 15 of 15 (a start exactly on the low
  level only after a vector was added for it), C# 16 of 16.
  Python 15305 passed, 2 skipped; .NET 12332 passed; conformance 9033/9033 in both. Version
  2026.12.3.21.
- 2026-12-03: Step response without the power-of-2 scale (ADR 0714, re-review): scaling every
  value by the largest flushed a tiny step to 0 beside a huge sample, so `[1e-320, 1e300,
  2e-320]` divided by zero (`ZeroDivisionError` in Python). Now plain differences, halved only
  when one overflows, and a sample whose fraction of the step is not a double is refused with
  `invalid_argument`. Tests first in both languages, failing before the fix; 2 vectors added.
  Mutants caught: Python 4 of 4, C# 4 of 4 (a sample overflowing with the step finite only
  after a vector was added for it).
  Python 15309 passed, 2 skipped; .NET 12336 passed; conformance 9035/9035 in both. Version
  2026.12.3.24.
- 2026-12-03: Whittaker–Eilers smoother (ADR 0715): `whittaker_eilers(samples, smoothing, *,
  order=2)` in `dsp` (C# `Dsp.WhittakerEilers`), the trend minimising
  `Σ (x − t)² + λ Σ (D_d t)²` for difference orders 1 to 6, by ADR 0710's cycle form with a banded
  `LDLᵀ` of `d` subdiagonals. `hodrick_prescott` now calls it at order 2; 300 random cases were
  the same to the bit before and after. Orders above 6 are refused: at order 8 and `λ = 10⁸` the
  error was `4·10⁻⁶`. 22 vectors from exact rational solves of `(I + λD_dᵀD_d)t = x`, one checked
  by hand. Mutants: 10 of 11 killed in each language; the survivor (`n < d` for `n ≤ d`) is
  equivalent, since `n = d` leaves no difference rows.
  Python 15384 passed, 2 skipped; .NET 12376 passed; conformance 9057/9057 in both. Version
  2026.12.3.25.
- 2026-12-03: Pulse metrics (ADR 0716): `pulse_metrics(samples, sample_rate, *, base_level=None,
  top_level=None, low=0.1, mid=0.5, high=0.9)` in `measurements` (C# `Measurements.PulseMetrics`),
  returning rise time, fall time, width and the mid-level leading and trailing edges of one
  pulse, interpolated between samples; the top defaults to the sample farthest from the base, so
  negative pulses work too, and a runt that never reaches `high` gets NaN. The step response's
  fraction and first-reach code is now shared, with the same results. 25 vectors from an exact
  rational evaluation in the samples' own units, one checked by hand. Mutants: 11 of 12 killed in
  Python, 9 of 11 in C#; the survivors are equivalent (the trailing search starting at the top
  sample, which is never below a level, and C# without the `top == base` check, where the zero
  step throws the same exception).
  Python 15435 passed, 2 skipped; .NET 12413 passed; conformance 9082/9082 in both. Version
  2026.12.3.26.
- 2026-12-03: Step response and pulse metrics across a segment wider than a double (ADR 0714,
  re-review of ADR 0716): two fractions such as `2^1023` and `−2^1023` are doubles but the span
  between them is not, so the interpolation divided by infinity and put every crossing at the
  segment's start (a pulse's trailing edge 2 instead of 2.5, a settling time 1 instead of 1.2).
  The fraction along a segment is now taken from halves when the span overflows, in one helper
  for the rise, settling and both pulse edges; other results are bit for bit as before. Tests
  first in both languages; 2 vectors from the exact generators. Mutants: 3 of 3 killed in each
  language.
  Python 15439 passed, 2 skipped; .NET 12417 passed; conformance 9084/9084 in both. Version
  2026.12.3.27.
- 2026-12-03: State levels (ADR 0717): `state_levels(samples, *, bins=100)` in `measurements`
  (C# `Measurements.StateLevels`), IEEE 181's histogram mode levels of a two-state record: the
  centres of the fullest bins of the lower and upper halves of equal bins over the range, the
  halves split in integers, the middle bin of an odd count in neither, ties going outward, the
  span halved if it overflows. They feed `step_response` and `pulse_metrics` as given levels.
  `PulseMetrics` is now exported at the package top, as `StepResponse` is. 18 vectors from exact
  rational binning, one checked by hand. Mutants: 8 of 9 killed in Python, 9 of 9 in C#; the
  survivor (`bins < 1` for `bins < 2`) is equivalent, since one bin leaves an empty lower half
  and `max` raises `ValueError` itself.
  Python 15473 passed, 2 skipped; .NET 12443 passed; conformance 9102/9102 in both. Version
  2026.12.3.28.
- 2026-12-03: Pulse train metrics (ADR 0718): `pulse_train_metrics(samples, sample_rate, *,
  base_level=None, top_level=None, low=0.1, mid=0.5, high=0.9)` in `measurements` (C#
  `Measurements.PulseTrainMetrics`), returning the rising and falling mid-level edges with
  hysteresis (an edge ends when the far reference level is reached, timed at the last mid
  crossing before it), the period from the rising edges, the mean width and the duty cycle.
  Levels default to the state levels (ADR 0717). Named after `pulse_metrics`, since
  `pulse_train` is the waveform generator. 30 vectors from exact rationals in the samples' own
  units, one checked by hand. Mutants: 12 of 12 killed in each language, after adding cases for
  a sample exactly on the low and high levels, a record starting on the mid level and one
  level given. ADR 0717 notes its re-review: a fuzz of 3926 records against exact binning, every
  level within 4.5e-16 of the range.
  Python 15532 passed, 2 skipped; .NET 12488 passed; conformance 9132/9132 in both. Version
  2026.12.3.29.
- 2026-12-03: State levels by the histogram mean (ADR 0719): `state_levels(..., method="mean")`
  (C# `StateLevelMethod.Mean`), each level the mean bin centre of its half's samples, from
  integer sums and one rounded division, so both languages agree; `"mode"` stays the default.
  7 vectors added from exact rationals, one checked by hand (ADR 0717's hand case gives 0.15
  and 0.95). Mutants: 5 of 5 killed in each language.
  Python 15544 passed, 2 skipped; .NET 12499 passed; conformance 9139/9139 in both. Version
  2026.12.3.30.
- 2026-12-03: Whittaker–Eilers weights (ADR 0720): `whittaker_eilers(..., weights=...)` and a
  C# overload, the trend minimising `Σ w(x − t)² + λ Σ (D_d t)²`, a weight of 0 a gap filled from
  its neighbours, solved directly as `(W + λD_dᵀD_d)t = Wx` (divided by `λ` above 1) by the
  banded `LDLᵀ`, now one helper shared with the unweighted form, which did not change (400
  random cases the same to the bit). 11 vectors added from exact rational solves, one checked by
  hand. Mutants: 8 of 8 killed in Python, 9 of 9 in C#; one equivalent (the `λ` switch point).
  Python 15589 passed, 2 skipped; .NET 12522 passed; conformance 9150/9150 in both. Version
  2026.12.3.31.
- 2026-12-03: Re-review of ADR 0720: weights lost against `λD_dᵀD_d` in doubles (`10⁻²⁰⁰` at
  `λ = 1`, or 1 at `λ = 10³⁰⁰`) left a zero pivot, so Python raised `ZeroDivisionError` and C#
  returned NaN. A pivot not above 0 now raises `ValueError` / `ArgumentException` in the weighted
  solve only; the unweighted form is unchanged. Tests first in both languages, 1 vector added;
  mutants 2 of 2 killed in each. The accuracy at large `λ/w` is a limitation, measured in
  ADR 0720, not fixed (fixed later by ADR 0721).
  Python 15593 passed, 2 skipped; .NET 12526 passed; conformance 9151/9151 in both. Version
  2026.12.3.32.
- 2026-12-03: Whittaker–Eilers weights by least-squares QR (ADR 0721): the weighted trend is now
  the least-squares solution of `[√(W/λ); D_d]t = [√(W/λ)y; 0]` by banded Givens rotations, not
  ADR 0720's normal equations, so its error no longer grows with `λ/w`: order 3 at `λ = 10¹⁵` from
  15 to `5·10⁻¹⁴`, order 4 at most `3·10⁻¹³` up to `λ = 10³⁰⁰`, which used to raise. ADR 0720's
  limitation is fixed and its singular raise gone; `√(w/λ)` above `2¹⁰⁰⁰` raises. Tests first (6
  failed on the old solve), 3 vectors added, 1 error vector added, 1 removed. Mutants: 9 of 11
  killed in Python, 9 of 9 in C#; two equivalent (skipping a zero row, an unreachable guard).
  Python 15600 passed, 2 skipped; .NET 12532 passed; conformance 9154/9154 in both. Version
  2026.12.3.34.
- 2026-12-03: Pulse train transition times (ADR 0722): `PulseTrainMetrics` gains `rise_times`
  and `fall_times`, one per edge, from the last crossing of the level the edge leaves to its
  crossing of the far level, with ADR 0718's hysteresis and level rules; NaN for a first edge
  already under way. Tests first in both languages; every vector case gains the two fields,
  6 cases added, from exact rationals, one checked by hand. Mutants: 12 of 14 killed in Python,
  8 of 8 in C#; two equivalent (a crossing on the level moved to the adjacent segment, the same
  instant). Python 15615 passed, 2 skipped; .NET 12544 passed; conformance 9160/9160 in both.
  Version 2026.12.3.35.
- 2026-12-03: Whittaker–Eilers weights re-review (ADR 0723). A row now stops rotating once the
  rest of it is zero, so the weighted solve is `O(n·d²)` as ADR 0721 said, not `O(n²·d)`
  (40000 samples in Python from about 3 minutes to under a second). A weighted trend beyond the
  largest double now raises, where Python warned and C# returned infinity. C# reports the
  too-large error against `weights`, not an internal `w`. ADR 0721's bound and accuracy claims
  corrected. Limitation, not fixed: `√(w/λ)` below `2^−1022` keeps only part of its bits, so the
  trend can lose digits (`2·10⁻⁸` at order 1 with weights near `5·10⁻³²⁴` against `λ` near the
  largest double). Tests first (Python ones failed), 1 vector added. Mutants: 3 of 4 killed in
  Python, 5 of 5 in C#; one survives (an exact zero inside a row would need to be built).
  Python 15618 passed, 2 skipped; .NET 12547 passed; conformance 9161/9161 in both. Version
  2026.12.3.36.
- 2026-12-03: Whittaker–Eilers subnormal square-root ratios (ADR 0724), ADR 0723's limitation
  fixed. Both blocks of the least-squares system are scaled by `2^k`, which leaves the trend
  alone, so every `√(w/λ)` is normal, and the rotations never form a cosine or sine: each product
  divides its larger factor by `ρ`. The weighted mean case is now `37/21` to `10⁻¹⁶`, from
  `2·10⁻⁸`; normal-range cases unchanged to rounding. Tests first (all failed before), 4 vectors
  added from exact solves or by hand. Mutants: 8 of 8 killed in Python after a boundary test was
  added, 6 of 6 in C#.
  Python 15626 passed, 2 skipped; .NET 12553 passed; conformance 9165/9165 in both. Version
  2026.12.3.37.
- 2026-12-03: Whittaker–Eilers and Hodrick–Prescott trends beyond the doubles (ADR 0725). The
  unweighted form now raises, as the weighted one does since ADR 0723, when the trend
  extrapolates past the largest double; Python returned infinity with an overflow warning and C#
  returned infinity. Tests first (all failed), 2 vectors added from the least-squares line by
  hand. Mutants: 2 of 2 killed in Python, 1 of 1 in C#.
  Python 15630 passed, 2 skipped; .NET 12557 passed; conformance 9167/9167 in both. Version
  2026.12.3.38.
- 2026-12-03: Whittaker–Eilers leave-one-out cross-validation (ADR 0726). `whittaker_eilers_cv`
  and C# `Dsp.WhittakerEilersCv` give Eilers's score `√(mean(((x − t)/(1 − h))²))` for one
  smoothing, the caller scanning for the smallest. `1 − h_ii` comes straight from the cycle
  form's band of `A⁻¹` by Takahashi's recurrence, so it keeps its digits at small `λ`, in
  `O(n·d²)`. The banded `LDLᵀ` is split into factor and solve, unchanged to the bit. Tests first
  in both languages; 42 vectors from exact leave-one-out refits, two by hand. Mutants: 11 of 11
  killed in Python, 10 of 10 in C# after a message check was added.
  Python 15714 passed, 2 skipped; .NET 12609 passed; conformance 9209/9209 in both. Version
  2026.12.3.39.
- 2026-12-07: LOWESS where few samples weigh (ADR 0727). The local line went through a rounded
  weighted mean, so a window with one weighing sample divided rounding residues:
  `lowess([39, −57, 2, −3, −3, −3, −1, −1], 5, iterations=1)` gave `−2·10¹⁶` for `−3`, in both
  languages. The count of samples with weight above 0 now picks line, value or sample, and the
  line comes from Givens rotations of `√w (1, d | x)`: worst error against exact fits `4·10⁻¹⁵`
  of scale (was `1.5·10¹⁴`), `10⁻¹⁴` with weight ratios to `10⁴⁰`. Tests first in both
  languages; 2 vectors from the exact generator. Mutants: 8 of 9 killed in Python (the survivor
  equivalent), 7 of 7 in C#.
  Python 15717 passed, 2 skipped; .NET 12612 passed; conformance 9211/9211 in both. Version
  2026.12.7.0.
- 2026-12-07: LOESS (ADR 0728). `lowess` and C# `Dsp.Lowess` take `degree`, 0, 1 or 2, default
  1: the same Givens solve with columns `1, d, d²`, the degree capped at one less than the count
  of weighing samples. Degree 1 unchanged to the bit. Against exact fits: `8·10⁻¹⁵` of scale at
  degree 2, `1.1·10⁻¹⁵` at 0. Limitation recorded, not fixed: where at most `degree + 1`
  samples weigh, a weight crossing 0 moves the fit by a finite step, so a robustness argument
  exactly ±1 that rounds inside changes the result. Tests first in both languages; 12 vectors
  from the exact generator, two by hand. Mutants: 5 of 5 killed in each language.
  Python 15741 passed, 2 skipped; .NET 12634 passed; conformance 9223/9223 in both. Version
  2026.12.7.1.
- 2026-12-07: LOWESS beyond the doubles (ADR 0729). Where the local fit extrapolates past the
  largest double, `lowess` and C# `Dsp.Lowess` raise `invalid_argument` instead of returning
  infinity (Python with an overflow warning). Found by the review of ADRs 0724–0727, whose
  other leads are now Next item 1. Tests first in both languages, bracketing the edge from the
  exact generator; 2 vectors. Mutants: 1 of 1 killed in each language.
  Python 15744 passed, 2 skipped; .NET 12637 passed; conformance 9225/9225 in both. Version
  2026.12.7.2.
- 2026-12-07: LOWESS rotations without hypot (ADR 0730). The Givens rotations take
  `√(a² + b²)` in both languages: the scaled entries cannot overflow or underflow. C# is 1.8
  times faster (span 300, N = 10⁵: 5.3 s to 2.9 s), and Python and C# now agree to the bit on
  2386 random cases, where `hypot`'s rounding split them by up to `1.7·10⁻¹⁵` of scale.
  ADR 0727's speed claim corrected. No new test: speed and rounding only; vectors unchanged.
  Mutants: 1 of 1 killed in each language.
  Python 15744 passed, 2 skipped; .NET 12637 passed; conformance 9225/9225 in both. Version
  2026.12.7.3.
- 2026-12-07: ADR text corrected from the review of ADRs 0724–0727, each claim checked first.
  ADR 0724: `k` is 0 only from `top = 900`, the largest scaled entry is below `2^1001` (not
  `2^901`) above that, and the smallest can be `2^−154` for `top < 5`; every entry is still
  normal, so no result changes. ADR 0726: its accuracy figures are at `n = 30` and grow with
  `n` at high order and large `λ`; at `n = 120`, `λ = 10¹²`, order 6, the score is off by
  `1.5·10⁻³` against a 90-digit reference, as the trend is. Docs only.
  Python 15744 passed, 2 skipped; .NET 12637 passed; conformance 9225/9225 in both. Version
  2026.12.7.4.
- 2026-12-07: Whittaker–Eilers and Hodrick–Prescott above `λ = 1` by seminormal equations
  (ADR 0731): `(I/λ + D_dD_dᵀ)z = D_dy` is solved as `RᵀRz`, `R` from Givens rotations of
  `[D_dᵀ; I/√λ]`, instead of `LDLᵀ` of the formed matrix, which rounds `I/λ` away. Against
  exact solves: `n = 400`, `λ = 10¹²`, order 2 from `3.7·10⁻¹⁰` to `5.2·10⁻¹³` of scale;
  `n = 2000` from `4.6·10⁻⁸` to `3.4·10⁻¹²`; order 6, `n = 120` from `4.4·10⁻⁴` to `2.3·10⁻¹⁰`.
  Polynomials below the order still come back exactly; 2 to 4 times slower. Python and C#
  bit-identical on 1500 random cases. Tests first: 3 new vectors and `max_order` tightened,
  all failing in both languages before. Mutants: 6 of 6 killed in each language.
  Python 15747 passed, 2 skipped; .NET 12640 passed; conformance 9228/9228 in both. Version
  2026.12.7.5.
- 2026-12-07: LOWESS at the largest double (ADR 0732), from the review of ADRs 0728–0730:
  constant data `M` raised "the fit exceeds the largest double" in both languages, since the
  rotations round the scaled fit up to 3 ulps past `1 − 2⁻⁵³`. A fit past `M` by at most
  `2⁻⁴⁶` of it, within LOWESS's rounding, now returns `±M`; further past still raises. Tests
  first in both languages (constant `±M`, N 2 to 12, every span, degrees 0 to 2), 2 vectors by
  hand; the review's text corrections to ADRs 0729 and 0730 made. Mutants: 3 of 3 killed in
  each language; 2000 random near-`M` cases bit-identical or raising together.
  Python 15752 passed, 2 skipped; .NET 12645 passed; conformance 9230/9230 in both. Version
  2026.12.7.6.
- 2026-12-07: Whittaker–Eilers after ADR 0731 measured, no code change: the cross-validation
  score's error is cancellation in `1 − h`, which no factor tried removes (Next 1 has the
  figures); the seminormal trend holds `5·10⁻¹⁰` to `3·10⁻⁹` at orders 7 to 10. ADR 0732's
  one long line rewrapped.
  Python 15752 passed, 2 skipped; .NET 12645 passed; conformance 9230/9230 in both. Version
  2026.12.7.7.
- 2026-12-07: LOWESS at positions (ADR 0733): `lowess(..., positions=)` and a C# overload;
  Cleveland's sliding window, tricube weights of the distances, rows scaled by the largest
  weighing offset, the degree capped by distinct weighing positions and by a pivot rounded to
  0. Against exact fits `8.6·10⁻¹⁶` of scale without passes, `5.7·10⁻¹⁵` with them; degree 2
  resting on three positions `g` apart loses about `4ε/g` (a limitation, in Next). Parity on
  1500 random cases found a weightless row's offset overflowing to NaN, fixed with tests first;
  bit-identical since. 15 vectors by the exact generator and 3 bad arguments (it said 18
  vectors); mutants: 8 of 9 killed in Python
  and 9 of 10 in C#, the tie rule equivalent.
  Python 15804 passed, 2 skipped; .NET 12679 passed; conformance 9248/9248 in both. Version
  2026.12.7.8.
- 2026-12-07: LOWESS's rounding at the largest double grows with the span (ADR 0734), from the
  review of ADRs 0731–0732: constant `±M` raised from span 2000 in both languages, the
  overshoot growing as about `3√k` to `5√k` ulps; the tolerance is now `2⁻⁴⁶ + k·2⁻⁵²`
  (exact). Tests first in both languages (spans 2000 and 3000), and a case past `M` by
  `2.0·10⁻¹⁴` that still raises, with one `1.2·10⁻¹⁴` past that returns `M`; 2 vectors by the
  exact generator. Mutants: 2 of 2 killed in each language.
  Python 15810 passed, 2 skipped; .NET 12685 passed; conformance 9250/9250 in both. Version
  2026.12.7.9.
- 2026-12-07: Whittaker–Eilers vectors at large `λ`, from the review of ADRs 0731–0732, which
  found the `I/√λ` rows could be dropped from `λ = 10¹³` unnoticed: `long_huger_lam`
  (`λ = 10¹⁴`, order 2), `fourth_order_huge_lam` (`λ = 10¹³`, order 4) and `largest_lam`
  (`λ = M`), by the exact generator; the mutant now fails the first two in both languages, and
  is equivalent at `λ = M`. ADR 0731's figure at `λ = M` given its `n`; no code change.
  Python 15813 passed, 2 skipped; .NET 12688 passed; conformance 9253/9253 in both. Version
  2026.12.7.10.
- 2026-12-07: LOWESS takes an interpolating fit at the sample's own position (ADR 0735), fixing
  ADR 0733's limitation where the fit interpolates: with no more distinct weighing positions
  than coefficients, the fit is the degree 0 fit of the rows at the sample's position, rotated
  alone. Positions `0, g, 0.5, 1` now give the samples for `g` down to `10⁻²⁰⁰` (from `4ε/g`
  lost, order 1 at `10⁻²⁰`); a row weighing `10⁻²⁶` no longer costs `4·10⁻⁹`. Least-squares
  fits with a close pair: `5·10⁻¹⁴` at most but for ill-conditioned ones. Tests first in both
  languages, 3 vectors; mutants: 5 of 5 killed in each language; bit-identical on 1500 cases.
  Python 15822 passed, 2 skipped; .NET 12697 passed; conformance 9256/9256 in both. Version
  2026.12.7.11.
- 2026-12-07: LOWESS on uniform samples near a robustness weight of 0 measured, no code change
  (Next 2 of ADR 0735): on uniform samples a window interpolates only at spans to `degree + 2`,
  where every fit is its sample and no pass runs, or where robustness weights of 0 leave
  `degree + 1` samples weighing. Against the exact generator: 1500 random cases with outliers,
  `7·10⁻¹⁵` of scale at most; 60 cases with one sample bisected to the bisquare's edge (weight
  near `10⁻³²`) and another far out, `1.1·10⁻¹⁵`. ADR 0735's rule stays at positions.
  Python 15822 passed, 2 skipped; .NET 12697 passed; conformance 9256/9256 in both. Version
  2026.12.7.12.
- 2026-12-07: Discrete wavelet transform (ADR 0736): `dwt(samples, wavelet)` returning
  `Dwt(approximation, detail)` and `idwt(approximation, detail, wavelet)` in `dsp` (C#
  `Dsp.Dwt`, `Dsp.Idwt`, enum `Wavelet`), one level, orthonormal, periodic, `"haar"` and
  `"db2"`. Inputs scaled by a power of 2, so a partial sum past the doubles doesn't overflow and
  a power of 2 scales the result exactly. Tests first in both languages; 18 vectors, by a
  `decimal` generator at 40 digits; mutants: Python 7 of 8 killed (a 1-ulp change of one tap
  is below every tolerance), C# 6 of 6. The LOWESS review of ADRs 0733–0735 to Next 1.
  Python 15869 passed, 2 skipped; .NET 12739 passed; conformance 9274/9274 in both. Version
  2026.12.7.13.
- 2026-12-07: LOWESS at positions rotates the constant column last (ADR 0737), from the
  review of ADRs 0733–0735: the rows are `√w (v, …, v^g, 1 | x)`, so the fit is `b_g/r_gg` with
  no back-substitution, and lower degrees are rotated afresh where few positions weigh. A close
  triple in a least-squares degree 2 fit was off by `0.05` at `g = 10⁻¹⁶` and lost the degree
  at `10⁻¹⁰⁰`; now exact to rounding, and random clustered cases `9·10⁻¹⁵` from `1.6·10⁻²`.
  Python 13–15% faster. A curvature resting on a close cluster far from the sample stays a
  limitation (Next 1). Tests first in both languages; 5 vectors by the exact generator, 3 of
  them from a search for inputs that kill mutants; mutants 7 of 8 killed in each language,
  the pivot check equivalent; bit-identical on 1500 cases.
  Python 15880 passed, 2 skipped; .NET 12750 passed; conformance 9279/9279 in both. Version
  2026.12.7.14.
- 2026-12-07: LOWESS at positions counts distinct positions for the interpolating fit
  (ADR 0738), from the review of ADRs 0733–0735: an offset that underflowed to 0 joined the
  sample's own position, so positions `[0, 5e-324, 4, 8]` at degree 2 gave the mean of the two
  near samples, `0`, where the parabola interpolates and the exact fit is `1`. The rule now
  counts weighing positions and fits the rows at `p[i]`; least-squares fits keep `m`. Random
  cases with subnormal gaps: `3·10⁻¹⁵` from `0.5`; ADR 0737's runs unchanged; bit-identical on
  1500 cases. Tests first in both languages; 4 vectors by the exact generator, two found by a
  search that kills mutants; mutants 4 of 4 in each language.
  Python 15888 passed, 2 skipped; .NET 12758 passed; conformance 9283/9283 in both. Version
  2026.12.7.15.
- 2026-12-07: LOWESS test gaps from the review of ADRs 0733–0735, no code change. Half scale
  taken for every window survived: positions `[0, 5e-324, 1e-323, 1.5e-323]`, span 2, degree 0
  now pin each sample, where halving joins 0 and `5e-324` (vector
  `positions_subnormal_not_halved`). ADR 0734's `k·2⁻⁵²` as `k·2⁻⁵⁰` survived: span 200,
  degree 1, a sample lowered among 199 at `M`, exact line `4.7·10⁻¹⁴` past `M` (returns `M`)
  and `1.2·10⁻¹³` (raises), either side of `5.9·10⁻¹⁴` (vector `just_past_the_rounding_long`).
  Exact values from the generator; both mutants killed in both languages.
  Python 15893 passed, 2 skipped; .NET 12763 passed; conformance 9285/9285 in both. Version
  2026.12.7.16.
- 2026-12-07: LOWESS doc fixes from the review of ADRs 0733–0735, no code change: ADR 0735's
  speed "as before" against ADR 0733's 1.3 s at degree 2 corrected; the ADR 0733 entry's
  "18 vectors" are 15 and 3 bad arguments; the docstring, the C# summary and the conventions
  heading now cite ADRs 0733 to 0738; `positions_pivot_rounded_to_zero`'s source says it pins a
  limitation, the line where the exact parabola gives the samples.
  Python 15893 passed, 2 skipped; .NET 12763 passed; conformance 9285/9285 in both. Version
  2026.12.7.17.
- 2026-12-07: LOWESS positions' argument checks, from the review of ADRs 0733–0735: C# checked
  each position finite and in order in one pass, so `[1, 0, nan]` was "nondecreasing" there and
  "finite" in Python; it now checks every position finite first. Tests first; mutants found two
  more gaps, a first pair out of order and `−∞` first (in order, not finite), now tested. Six
  vectors: an infinite position, too many, none, decreasing then NaN, decreasing first, `−∞`
  first. Empty positions still read "non-empty" in Python and "one value per sample" in C#.
  Python 15902 passed, 2 skipped; .NET 12770 passed; conformance 9291/9291 in both. Version
  2026.12.7.18.
- 2026-12-07: LOWESS at positions rotates the own position's rows only where the fit
  interpolates (`q − 1 ≤ degree`, ADR 0738), in a second loop over those samples, and Python's
  `_givens` divides by `np.divide(..., where=)`; bit-identical to the code before on 3000 random
  cases and to C# on 1500. `N = 10⁵`, span 31, 3 passes, at low priority, old and new
  interleaved: Python at positions 1.23 to 1.06 s at degree 1 and 1.64 to 1.27 s at degree 2,
  uniform 7–10% faster; C# 0.72 to 0.70 s and 0.62 to 0.58 s. Mutants 3 of 3 in Python (one by a
  vector only) and 2 of 2 in C#.
  Python 15902 passed, 2 skipped; .NET 12770 passed; conformance 9291/9291 in both. Version
  2026.12.7.19.
- 2026-12-07: C# LOWESS takes a window's offsets and weights at positions once, for every solve
  and the own-position rotation, and the tricube of an interior window at the indices once per
  call; Python already did both. Bit-identical to Python on 1500 random cases. `N = 10⁵`, span
  31, 3 passes, at low priority, old and new interleaved: at positions 0.69 to 0.57 s at degree 1
  and 0.57 to 0.46 s at degree 2; uniform unchanged at degree 1 (0.52 s), 0.51 to 0.44 s at
  degree 2. Mutants: an interior window taken everywhere, a scale of `k/2 + 1` and the own rows
  at weight 1 are killed; `max(k/2, k − 1 − k/2)` equals `k/2` and was simplified to it.
  Python 15902 passed, 2 skipped; .NET 12770 passed; conformance 9291/9291 in both. Version
  2026.12.7.20.
- 2026-12-07: C# LOWESS rotates each row into nine scalars (one struct, inlined, with the column
  count constant at each call) instead of spans, in the same order of operations. Bit-identical
  to Python on 1500 random cases at positions and 1500 uniform. `N = 10⁵`, span 31, 3 passes, at
  low priority, old and new interleaved: uniform 0.50 to 0.20 s at degree 1 and 0.46 to 0.31 s
  at degree 2; at positions 0.59 to 0.39–0.42 s and 0.48 to 0.38 s. Without the constant count,
  uniform degree 1 was 14% slower. Mutants: a rotation's sign, the back-substitution's `R₀₂`
  term, the degree 1 pivot, the last `b` and the column count are killed; the degree 2 pivot
  check is equivalent (ADR 0737). The C# parity checks behind the last three entries had run a
  probe that read nothing, so they compared no case; rerun with a probe that must answer every
  case, each of the four commits is bit-identical to Python at positions and uniform.
  Python 15902 passed, 2 skipped; .NET 12770 passed; conformance 9291/9291 in both. Version
  2026.12.7.21.
- 2026-12-07: the Whittaker–Eilers trend takes orders up to 10 (ADR 0739, amending ADR 0715);
  the cross-validation score keeps 6. Measured against the generator's exact rational solve at
  `λ` from `10⁻³` to `10¹²`: at `n = 120`, `λ = 10¹²`, order 10 is off by `5.8·10⁻⁹` of scale
  unweighted and `2.4·10⁻⁸` weighted, against `1.7·10⁻⁹` and `3.0·10⁻¹⁰` at order 6; order 12
  weighted is `5.9·10⁻⁷`, and from order 16 the `λ ≤ 1` path degrades. Only the check changed in
  both languages. Tests first: orders 7 and 10 keep polynomials, orders 8 and 10 match the exact
  solve, order 11 is refused. Vectors: `order_too_high` is now order 11; new exact cases at order
  10 (`λ = 10³`, `λ = 0.5`, weighted with a gap) and order 7 at `n = 120`, `λ = 10⁸`. Mutants:
  limits of 6, 9 and 11 are killed in both languages.
  Python 15918 passed, 2 skipped; .NET 12776 passed; conformance 9295/9295 in both. Version
  2026.12.7.22.
- 2026-12-07: DWT inverse scaling tested, from the review of ADR 0736: `db2_inverse_big`'s
  source said its partial sums went past the doubles, but they reach 0.9955 of the largest
  double, so taking `idwt`'s scaling out passed every test and vector in Python. Its source is
  corrected, and the new `db2_inverse_overflow` (`a = d = [BIG, −BIG/2]`, `h₀a₀ + g₀d₀` is
  1.27 BIG, the result 0.92 BIG, decimal at 40 digits) kills that mutant in both languages.
  Python 15919 passed, 2 skipped; .NET 12777 passed; conformance 9296/9296 in both. Version
  2026.12.7.23.
- 2026-12-07: the DWT scales only where a sum could leave the doubles (ADR 0740, amending ADR
  0736), from the review of ADR 0736: scaling every input by the largest magnitude's exponent
  lost coefficients far above the subnormals beside a large sample (`dwt([1e308, 1e308, 1e-300,
  1e-300], "haar")` gave `a₁ = 0` for `1.41·10⁻³⁰⁰`). Now `s = min(e, 0) + max(e − 1022, 0)`:
  up to `[1, 2)` below 1, down by 1 from `2^1023` (partial sums are at most `Σ|h| = 1.673`
  times the largest magnitude), else none. Tests first: three wide-range vectors with `abs`
  tolerance 0 failed in Python before the fix; `db2_tiny` is now exact, which needs the
  scale-up. Mutants: the old scaling, no scale-down, no scale-up and `min(e, −1)` killed in both
  languages (Python 4 of 5, C# 3 of 3); a threshold of 1021 is equivalent (ADR 0740).
  Python 15922 passed, 2 skipped; .NET 12780 passed; conformance 9299/9299 in both. Version
  2026.12.7.24.
- 2026-12-07: DWT wavelet-name check tested, from the review of ADR 0736: no test reached
  Python's `wavelet must be a name`; without it a 0-d array `np.array("haar")` was accepted, as
  it equals `"haar"` elementwise. Now tested, with `None`, `2` and `b"haar"`; the mutant that
  drops the check is killed. `dwt.haar_hand`'s source no longer says "by hand": the generator
  sums it in `decimal`.
  Python 15926 passed, 2 skipped; .NET 12780 passed; conformance 9299/9299 in both. Version
  2026.12.7.25.
- 2026-12-07: Multilevel discrete wavelet transform (ADR 0741): `dwt_multilevel(samples,
  wavelet, levels)` returns `[a_L, d_L, …, d_1]`, coarsest first, and
  `idwt_multilevel(coefficients, wavelet)` inverts it (C# `Dsp.DwtMultilevel`, returning
  `double[][]`, and `Dsp.IdwtMultilevel`). Each level is `dwt` or `idwt` exactly; a level past
  the doubles before the last is refused, the last may be `±inf` as one level's may
  (limitation in the ADR). Tests first; 26 vectors computed in `decimal` carried from level to
  level and rounded once. Mutants: Python 8 of 8, C# 8 of 8, after message checks for the
  length rules, which a later level would otherwise refuse less clearly.
  Python 15992 passed, 2 skipped; .NET 12831 passed; conformance 9325/9325 in both. Version
  2026.12.7.27.
- 2026-12-07: Whittaker–Eilers review leads of ADR 0739: the ADR now says its "10 times order
  6" holds only in its table (order 10 is 160 times order 6 with gaps at `λ = 10¹⁴`, worst of
  2340 exact cases `7.4·10⁻⁷`) and that `1.2·10⁻¹²` at `λ ≤ 10³` is unweighted. New tests in both
  languages at `n = d + 1`, where Sherman–Morrison gives the solve in closed form, orders 7, 8
  and 10, weighted and not, `λ` to `10¹²`, within `10⁻¹³`; Python's weighted exact solve now
  covers orders 1 to 10 (worst `8.3·10⁻¹³`). Vector `max_order`'s source and the suite's
  description no longer stop at order 6 and ADR 0731.
  Python 16046 passed, 2 skipped; .NET 12839 passed; conformance 9325/9325 in both. Version
  2026.12.7.28.
- **The Hampel filter's κ is the nearest double** (ADR 0742): `1/Φ⁻¹(3/4)` in decimal is
  1.48260221850560186…, so `κ` is now `1.4826022185056018`; the old `1.482602218505602` (from
  `NormalDist.inv_cdf`) was one ulp high and kept a sample whose deviation lay between the two.
  Tests first; vectors `kappa_above` and `kappa_below` decided in decimal; the generator now
  computes `κ` in decimal.
  Python 16049 passed, 2 skipped; .NET 12842 passed; conformance 9327/9327 in both. Version
  2026.12.7.29.
- **ADR 0741 review gaps** (2026-12-07): tests for the huge-`levels` guards (C# shifts by
  `levels mod 32`, so without its guard 32 and 34 reached a later level's odd-length refusal;
  Python without its guard raised `OverflowError`), and for an intermediate detail past the
  doubles, which is returned as `inf` (only an approximation feeds the next level, so only it is
  refused; the conventions, ADR 0741 and the message now say so). C# message checks for bad
  samples. Mutants 4 of 4 (the guards in both languages, the empty and length checks in C#).
  Python 16054 passed, 2 skipped; .NET 12846 passed; conformance 9327/9327 in both. Version
  2026.12.7.31.
- **Multilevel wavelet transform scales once** (ADR 0743), from the review of ADR 0741: each
  level rounded to the subnormals before the next read it (haar of `[7·2⁻¹⁰⁷⁴, 0, …]`, 3 levels,
  gave `3·2⁻¹⁰⁷⁴` for the exact `2.47`); now both directions scale the input once so its largest
  magnitude below 1 is in `[1, 2)`, and each output back, rounding once; bit-identical elsewhere.
  Tests first; three subnormal vectors rounded once in decimal, kept off ties; mutants 4 of 4
  (two exponent mutants equivalent). The review of ADR 0741 is done.
  Python 16058 passed, 2 skipped; .NET 12850 passed; conformance 9330/9330 in both. Version
  2026.12.7.32.
- **Wavelet denoising** (ADR 0744): `wavelet_denoise` / `Dsp.WaveletDenoise` shrinks every
  detail of `dwt_multilevel` by one threshold, soft or hard, keeps the approximation and
  inverts; the noise is `κ·median(|d_1|)` (the even-count median halved first, so it cannot
  overflow), the threshold `noise·√(2 ln N)` unless given. Found on the way: the Hampel filter's
  `κ` was 1 ulp high (ADR 0742). Tests first; 11 value vectors computed in decimal and kept off
  the threshold, 8 error vectors (corrected 2026-12-07; first written as 19 vectors); mutants
  17 of 17.
  Python 16105 passed, 2 skipped; .NET 12887 passed; conformance 9349/9349 in both. Version
  2026.12.7.33.
- **C# `Idwt` refuses arrays whose samples would not fit** (ADR 0736 amended), from its review:
  `2·half` wrapped past `int.MaxValue` at `2³⁰` coefficients and the allocation threw
  `OverflowException`; now `ArgumentException` before anything is read or allocated. The test
  could not be watched failing safely (it passes an oversized span over a one-element array).
  Python 16105 passed, 2 skipped; .NET 12888 passed; conformance 9349/9349 in both. Version
  2026.12.7.34.
- **Next tidied** (2026-12-07): the ADR 0733–0735, 0724–0727 and 0607–0620 review items held
  only finished leads and three open ones, now under Not built (LOWESS's far cluster, LOWESS
  speed, Eberhardt's index unconfirmed). No code changed.
  Python 16105 passed, 2 skipped; .NET 12888 passed; conformance 9349/9349 in both. Version
  2026.12.7.35.
- **Wavelet denoising computes on scaled samples** (ADR 0745), from the review of ADR 0744:
  subnormal finest details were rounded before the median (haar of `(3, 0, 7, 0, 13, 0, 1, 0)`
  ulps gave `λ = 8` ulps for the exact `10.7` and kept a detail 14% below it), and an infinite
  detail with a given threshold was refused naming `coefficients`. Now the transform, median,
  noise, threshold, shrinkage and inverse run on the samples scaled into `[1, 2)`, scaled back
  once, so `2^k·x` gives `2^k` times the result to the bit; the even median is `(lo + hi)/2`;
  `−0` is reported as 0; no intermediate level is refused. The generator settles Haar's exact
  ties half to even (1 ulp off before). Tests first; 8 new vectors; mutants 12 of 12.
  Python 16136 passed, 2 skipped; .NET 12919 passed; conformance 9357/9357 in both. Version
  2026.12.7.36.
- 2026-12-07: Whittaker–Eilers cross-validation with weights (ADR 0746, amending ADR 0726):
  `whittaker_eilers_cv(..., weights=...)` and C# `Dsp.WhittakerEilersCv(samples, smoothing,
  weights, order)` score `√(Σ w e² / Σ w)` over the samples with a weight above 0, each left out
  and predicted by the weighted trend of the rest. From the weighted QR's `R`: Takahashi's
  recurrence on `diag(R)·Σ·diag(R)`, each error by whichever of the direct and the `P·t` forms
  cancels less, the first half of the samples from the reversed pass. Within `3·10⁻¹³` of exact
  refits at `n = 16` with ordinary weights; weights over 12 decades `6.6·10⁻⁸` at order 6,
  `λ = 10¹⁰`. More than `order` weights must be above 0. Tests first (53 failed before), 31
  value and 6 error vectors, mutants 18 of 18 after a test for the rule's own message.
  Python 16227 passed, 2 skipped; .NET 12973 passed; conformance 9394/9394 in both. Version
  2026.12.7.37.
- 2026-12-07: wavelet denoising scales its top to `2^960` (ADR 0747, amending ADR 0745), from
  the review of ADR 0745: scaled into `[1, 2)`, a sample `2^−60` beside a top near `2^1000` was
  subnormal, came back `4·10⁻⁵` off and a hard threshold 3% under its detail removed it; ADR
  0744's code got both right. The top now lies in `[2^960, 2^961)`, room for every coefficient
  (at most `√N` times it) and a sample `2^1982` below it still normal; `2^k·x` still gives `2^k`
  times the result. Tests for ADR 0745's surviving mutants (the scale from `max(x)` or `x[0]`, the
  given threshold reported after scaling). The generator's tie snap, which never fired, is now a
  check. A denoised sample past the doubles is `inf` (Python warns), now in the docstrings. Tests
  first, 6 new vectors, mutants 10 of 10.
  Python 16240 passed, 2 skipped; .NET 12986 passed; conformance 9400/9400 in both. Version
  2026.12.7.40.
- 2026-12-07: the LOWESS span from a fraction (ADR 0748): `lowess_span(fraction, length)` and C#
  `Dsp.LowessSpan` give `floor(f·n + 2⁻²³)` in exact arithmetic, at least 2 and at most `n`, so
  that the double `0.3` of 10 is 3 where a plain floor gives 2; C# exact in `UInt128`. A separate
  function: `lowess` is unchanged. Tests first, 27 vectors, mutants 15
  of 18: the cap at `n` and the subnormal branch never bind and are gone; the C# cut at
  `2⁻⁶⁷` is equivalent anywhere from about `2⁻³²` down.
  Python 16293 passed, 2 skipped; .NET 13039 passed; conformance 9427/9427 in both. Version
  2026.12.7.41.
- 2026-12-07: wavelet denoising's scale pinned by tests (ADR 0749, correcting ADR 0747), from
  the review of ADR 0747: the tests passed with the scaled top anywhere from `2^40` to `2^1020`
  (six levels of `−0.9·BIG` do not overflow at `2^1020`, as ADR 0747 said); twenty levels on
  `2^20` samples and a sample `2^−1981` below the top now pin it to about `[2^959, 2^1013]`. Also
  tested: a given threshold that overflows when scaled, the largest magnitude last. ADR 0747's
  account corrected: ADR 0745's code got the hard decisions right and only the values wrong
  (`3.8·10⁻⁵`, not the `2.4·10⁻⁶` the test comments said); the bound is `2^994`. No code change.
  3 new vectors, mutants 9 of 9.
  Python 16300 passed, 2 skipped; .NET 13046 passed; conformance 9430/9430 in both. Version
  2026.12.8.2.
- 2026-12-08: weighted Whittaker–Eilers cross-validation drops the gaps at either end (ADR 0750),
  from the review of ADR 0746: with weights 1 on samples 4 to 10 of 20, order 6, `λ = 10¹⁰`, the
  score was 0.0213 for the exact 0.00272, and up to 8 times off elsewhere, because `R`'s rows over
  the gaps lost the digits. Dropping end gaps is exact: the trend over them continues the
  polynomial through its neighbours, and they add nothing to the score. Tests first, 3 vectors,
  mutants 5 of 5.
  Python 16307 passed, 2 skipped; .NET 13053 passed; conformance 9433/9433 in both. Version
  2026.12.8.3.
- 2026-12-08: weighted Whittaker–Eilers cross-validation lowers a smoothing above `2⁶⁰⁰` times the
  largest weight to it (ADR 0751), from the review of ADR 0746: weights `10⁻³¹⁰` at `λ = 1` raised
  "singular in doubles", as `R`'s two blocks lay `2^515` apart and the recurrence overflowed. The
  trend there is the weighted polynomial fit, so the change is far below rounding. Tests first, 2
  vectors, mutants 6 of 6.
  Python 16315 passed, 2 skipped; .NET 13059 passed; conformance 9435/9435 in both. Version
  2026.12.8.4.
- 2026-12-08: weighted Whittaker–Eilers cross-validation sums its mean from mantissas and
  exponents (ADR 0752), from the review of ADR 0746: samples near `10⁻¹⁶⁰` with one of 1 weighted
  `10⁻³¹⁵` scored `4·10⁻⁹` off, as every real term was subnormal. The samples' power of 2 now
  comes from the weighted samples only: a gap's sample changed the last bit in 25 of 200 seeds,
  and `10³⁰⁰` at a gap beside samples near `10⁻³⁰⁰` gave 0. Tests first, 3 vectors, mutants 9 of
  10 (the survivor, a redundant zeroing, removed).
  Python 16363 passed, 2 skipped; .NET 13064 passed; conformance 9438/9438 in both. Version
  2026.12.8.5.
- 2026-12-08: weighted Whittaker–Eilers cross-validation solves each refit directly (ADR 0753),
  from the review of ADR 0746: with weights over many decades both of ADR 0746's error forms
  cancelled, up to 5 times off (13 samples, every fourth weight `10⁸`, the rest `10⁻⁸`, order 6,
  `λ = 10⁶`). Now forward and backward Givens sweeps leave triangles over each window, solved
  with the samples inside it: worst `5·10⁻¹²` against exact refits over `10^±8` weights, no worse
  anywhere measured; the recurrence, the second form and the reversed pass removed. `O(n d³)`:
  order 6 about twice as slow. Tests first, 3 vectors, mutants 13 of 13.
  Python 16377 passed, 2 skipped; .NET 13072 passed; conformance 9441/9441 in both. Version
  2026.12.8.6.
- 2026-12-08: every `pytest.approx` that gives `rel` gives `abs` too (563 calls in 249 test
  files, `abs=0`), from the lead found in ADR 0752: the default `abs = 1e-12` made nine tests of
  values from `10⁻¹²` down to `2·10⁻³⁰⁰` vacuous, and 242 more of values near 1 checked `1e-12`
  where they stated as little as `1e-15`. A run that recorded each approx found them; with
  `abs=0` only one failed, `horn_overlap(y, x)` held to `1e-15` against a reference in doubles,
  now the exact symmetry it meant. `tests/test_approx_rule.py` enforces the rule (it fails on
  the old tests); `docs/testing.md` says why. No code change.
  Python 16378 passed, 2 skipped; .NET 13072 passed; conformance 9441/9441 in both. Version
  2026.12.8.7.
- 2026-12-08: weighted Whittaker–Eilers cross-validation checks its arguments in the same order
  in both languages, the last lead of the review of ADR 0746: C# checked the weights' length and
  signs before the samples and their length, so a call with bad samples and bad weights named
  the weights in C# and the samples in Python. Both now check order, smoothing, the samples, then
  the weights. A test in each names the first bad argument (the C# one fails on the old code);
  mutants 3 of 3. No change to any result.
  Python 16379 passed, 2 skipped; .NET 13073 passed; conformance 9441/9441 in both. Version
  2026.12.8.8.
- 2026-12-08: unweighted Whittaker–Eilers cross-validation solves each refit directly (ADR 0754),
  the top of Next: the score is the weighted one with every weight 1, solved as in ADR 0753, as
  `1 − h_ii` from Takahashi's recurrence cancelled terms of `Z`'s size. Against exact rationals:
  `1.1·10⁻⁶` to `3.6·10⁻¹³` at n = 60, order 6, `λ = 10¹²`; `2.9·10⁻⁸` to `1.7·10⁻¹³` at the
  polynomial limit, n = 200, order 3. The recurrence is gone from both languages, and so is ADR
  0751's lowering of the smoothing: its mutants survived, and over 450 extreme settings it
  changed nothing beyond `2·10⁻¹³`. 3 vectors (the old code fails two in both languages);
  polynomial-limit tests in both against exact fits; the vectors' loosened tolerance at orders
  5 and 6 is back to the default; the generator's exact solve keeps to the band. Cost `O(n d³)`:
  order 6 on 10000 samples takes 4.5 s in Python (0.27 s before). Mutants 2 of 2 killed, 2 of 2
  survivors removed as dead code.
  Python 16391 passed, 2 skipped; .NET 13079 passed; conformance 9444/9444 in both. Version
  2026.12.8.9.
- 2026-12-08: Whittaker–Eilers cross-validation takes orders up to 10, as the trend does
  (ADR 0755): with each refit solved directly (ADRs 0753, 0754), orders 7 and 8 are within
  `7·10⁻¹³` of exact refits and order 10 within `1.3·10⁻¹¹`. 12 vectors at orders 7, 8 and 10,
  weighted and not; a Python test at orders 7 to 10; mutants 4 of 4. Next item 1,
  scale-invariant measures, is closed: its last lead (the `expm1` callers) was already done.
  Python 16419 passed, 2 skipped; .NET 13091 passed; conformance 9456/9456 in both. Version
  2026.12.8.10.
- 2026-12-08: Daubechies 3 to 10 for the wavelet transforms (ADR 0756): `"db3"` to `"db10"`
  (C# `Wavelet.Db3` to `Db10`), extremal phase. The taps are the same double literals in both
  languages, the nearest doubles of a spectral factorization that the generator computes at
  80 digits with the standard library: orthonormal to `10⁻⁷⁸`, with N vanishing moments. ADR
  0740's scaling holds while `Σ|h| < 3` (db10 is 2.53): a probe of 78148 coefficients near the
  largest double found none wrong. 32 vectors, the impulse ones exact; moment, energy and
  scaling tests in both languages; mutants 7 of 7.
  Python 16508 passed, 2 skipped; .NET 13138 passed; conformance 9488/9488 in both. Version
  2026.12.8.11.
- 2026-12-08: Stationary wavelet transform (ADR 0757): `swt` and `iswt` (C# `Dsp.Swt`,
  `Dsp.Iswt`), every coefficient kept at every level, the taps spread `2^(l−1)` apart; the
  inverse is the transpose with halved taps, exact since `HᵀH + GᵀG = 2I`, scaled as the
  multilevel pair. 28 vectors against exact `decimal` sums; inversion, weighted energy, exact
  shift invariance and level 1 against `dwt` tested in both; mutants 13 of 13.
  Python 16604 passed, 2 skipped; .NET 13194 passed; conformance 9516/9516 in both. Version
  2026.12.8.12.
- 2026-12-08: Translation-invariant wavelet denoising (ADR 0758): `wavelet_denoise(...,
  stationary=True)` (C# `stationary: true`) shrinks the details of `swt` and inverts with
  `iswt`, which equals Coifman and Donoho's cycle spinning; the noise from all `N` finest
  details. 13 vectors against an exact stationary transform; cycle spinning to `10⁻¹⁴` and exact
  shift invariance tested in both; mutants 6 of 6. Symlets examined and left out (Next).
  Python 16627 passed, 2 skipped; .NET 13212 passed; conformance 9527/9527 in both. Version
  2026.12.8.13.

- **Wavelet packet transform (ADR 0759).** `wpt` and `iwpt` (C# `Dsp.Wpt`, `Dsp.Iwpt`): every
  node, detail as well as approximation, split by `dwt`, giving `2^L` equal bands, in natural
  order or frequency order (the Gray code of natural); the inverse joins neighbours by `idwt`.
  Scaled as the multilevel pair; any node past the doubles before the last level is refused.
  35 vectors against the exact transform in `decimal`; tests in both languages for inversion,
  energy, each split equal to `dwt`, nodes 0 and 1 equal to `dwt_multilevel`'s coarsest, the
  Gray code, and a tone landing in its band. 106 Python tests fail on the old code; mutants 14
  of 14. Python 16733 passed, 2 skipped; .NET 13281 passed; conformance 9562/9562 in both. Version
  2026.12.8.14.
- **Two-dimensional discrete wavelet transform (ADR 0760).** `dwt2` and `idwt2` (C#
  `Dsp.Dwt2`, `Dsp.Idwt2`): one level, `dwt` along each row then down each column, giving an
  approximation and horizontal, vertical and diagonal details; the inverse by `idwt` down the
  columns then along the rows. The input scaled once below `2^1021`, so a second pass's
  partial sums cannot leave the doubles while the result does not (`dwt`'s limit could: a
  db10 vector shows it). 27 vectors against the exact transform in `decimal`; tests in both
  languages for inversion, energy, equality with `dwt` by rows then columns, an outer
  product naming the details, and subnormals rounded once. 75 Python tests fail on the old
  code; mutants 17 of 17; a review fix to ADR 0759's wording.
  Python 16811 passed, 2 skipped; .NET 13354 passed; conformance 9589/9589 in both. Version
  2026.12.8.15.
- **Multilevel two-dimensional discrete wavelet transform (ADR 0761).** `dwt2_multilevel` and
  `idwt2_multilevel` (C# `Dsp.Dwt2Multilevel`, `Dsp.Idwt2Multilevel`): `dwt2` repeated on the
  approximation, the details coarsest first; the inverse by `idwt2` level by level. Scaled
  once as the 1-D multilevel pair, so no level rounds to the subnormals; an approximation past
  the doubles before the last level refused. The C# runner now decodes lists of 2-D arrays.
  28 vectors against the exact transform in `decimal`, two of them subnormal cases where
  rounding level 1 first changes the result; tests in both languages for inversion, energy,
  exact equality with `dwt2` level by level, shapes and the rules. 67 Python tests fail on
  the old code; mutants 20 of 20.
  Python 16880 passed, 2 skipped; .NET 13420 passed; conformance 9617/9617 in both. Version
  2026.12.8.16.
- **Two-dimensional stationary wavelet transform (ADR 0762).** `swt2` and `iswt2` (C#
  `Dsp.Swt2`, `Dsp.Iswt2`): at each level `swt`'s sums, the taps `2^(l−1)` apart, along each row
  of the last approximation then down each column, every array the samples' shape; the inverse
  by `iswt`'s halved-tap sums down the columns then along the rows. Each level scaled as
  `dwt2`, the whole as the multilevel pair. 31 vectors against the exact transform in
  `decimal`, among them partial sums past the doubles with a finite result in both directions
  and subnormal cases where rounding level 1 first changes the result; tests in both
  languages for inversion, weighted energy, level 1 equal to `dwt2` at the even places and to
  `swt` by rows then columns, and exact shift invariance. 86 Python tests fail on the old
  code; mutants 24 of 24.
  Python 16966 passed, 2 skipped; .NET 13503 passed; conformance 9648/9648 in both. Version
  2026.12.8.17.
- **Two-dimensional wavelet denoising (ADR 0763).** `wavelet_denoise2` (C#
  `Dsp.WaveletDenoise2`): `dwt2_multilevel` or, with `stationary`, `swt2`, every horizontal,
  vertical and diagonal detail shrunk soft or hard, the approximation kept, then the inverse;
  the noise from the finest diagonal detail alone, the universal threshold with `N = R·C`,
  scaled as `wavelet_denoise`, whose shared steps are now one helper in each language. 35
  vectors against an exact `decimal` 2-D transform; tests in both languages for the transform
  shrunk and inverted, cycle spinning over all `4^L` shifts, exact shift invariance, exact
  power-of-2 scaling and the largest double. 66 Python tests fail on the old code; mutants 16
  of 16.
  Python 17032 passed, 2 skipped; .NET 13562 passed; conformance 9683/9683 in both. Version
  2026.12.8.18.
- **Analog modulation (ADR 0764).** `am_modulate`, `am_demodulate`, `fm_modulate`,
  `fm_demodulate`, `pm_modulate` and `pm_demodulate` (C# `Modulation`), at complex baseband:
  AM with carrier and its envelope detector, FM with the phase reduced by its exact remainder
  and a discriminator that scales each sample by a power of 2 and is its exact inverse, PM and
  its principal-angle detector; zeros and signed zeros give 0, half turns `+π`. 58 vectors from
  fractions and 60-digit decimal; round trips, carrier-phase independence, exact power-of-2
  invariance and the argument rules tested in both. 96 Python tests fail on the old code;
  mutants 18 of 18.
  Python 17128 passed, 2 skipped; .NET 13647 passed; conformance 9741/9741 in both. Version
  2026.12.8.19.
- **Single-sideband AM (ADR 0765).** `ssb_modulate` and `ssb_demodulate` (C# `Modulation`,
  `Sideband`): the upper sideband as the analytic signal, the lower as its conjugate, empty
  messages allowed and a Hilbert part past the doubles refused; coherent detection
  `I·cos φ + Q·sin φ` at a given carrier phase. 19 vectors from a 70-digit decimal DFT; the
  conjugate relation, the vanishing opposite sideband and the coherent round trip tested in
  both. 13 Python tests fail on the old code; mutants 11 of 11.
  Python 17160 passed, 2 skipped; .NET 13674 passed; conformance 9760/9760 in both. Version
  2026.12.8.20.
- **Wavelet results past the doubles without a warning (ADR 0766).** ADR 0685's rule had
  lapsed: `dwt`, `idwt`, `swt`, `iswt`, `dwt2`, `idwt2`, `swt2`, `iswt2` and everything built on
  them raised NumPy's overflow warning, and in 11 invalid vectors that warning, under
  warnings-as-errors, replaced the expected refusal. Eight guards added; every Python
  `RuntimeWarning` now fails its test and the vectors run with every warning an error. 33
  Python tests fail on the old code; mutants 8 of 8.
  Python 17160 passed, 2 skipped; .NET 13674 passed; conformance 9760/9760 in both. Version
  2026.12.8.21.
- **AM depth and FM deviation, am_depth and fm_deviation (ADR 0767).** The envelope's
  `(E_max − E_min)/(E_max + E_min)` on power-of-2-scaled samples, so no envelope overflows;
  half the spread of the discriminator's angles times `fs`, so a carrier offset leaves it
  alone. 25 vectors from exact squares, products and decimal roots and angles; the modulators'
  index and deviation recovered, power-of-2 invariance tested in both. 40 Python tests fail on
  the old code; mutants 14 of 15, the 15th equivalent.
  Python 17202 passed, 2 skipped; .NET 13711 passed; conformance 9785/9785 in both. Version
  2026.12.8.22.
- **PM deviation, pm_deviation (ADR 0768).** Half the spread of the phase unwrapped by summing
  the discriminator's angles left to right, so deviations past π are measured; a carrier offset
  is the caller's to remove. 12 vectors from decimal angles summed in decimal; the deviation of
  `pm_modulate` recovered up to 10 rad and power-of-2 invariance tested in both. 20 Python tests
  fail on the old code; mutants 13 of 13.
  Python 17222 passed, 2 skipped; .NET 13727 passed; conformance 9797/9797 in both. Version
  2026.12.8.23.
- **BPSK, bpsk_map, bpsk_demap_hard and bpsk_demap_llr (ADR 0769).** `1 − 2·b` as complex
  samples with Q = +0; the sign of I, a NaN in either part refused; the shared max-log demapper
  on ±1, exact for two points, `4·Re(y)/N0`. `qpsk_ber_theory` serves BPSK too. 21 vectors from
  exact fractions; BPSK added to the soft-demapping tests in both. 30 Python tests fail on the
  old code; mutants 12 of 13, the 13th equivalent.
  Python 17252 passed, 2 skipped; .NET 13751 passed; conformance 9818/9818 in both. Version
  2026.12.8.24.
- **Differential PSK, dbpsk_modulate, dqpsk_modulate, dbpsk_demodulate and dqpsk_demodulate
  (ADR 0770).** A reference symbol 1, then DBPSK times `1 − 2·b` and DQPSK turned by a Gray step
  of quarter turns, the symbols exact from a table with +0 zero parts; detection on
  `y[n]·conj(y[n−1])` from power-of-2-scaled samples, DQPSK by comparing `|re|` and `|im|`, a
  tie to the lower step. 25 vectors from integer quarter-turn counts and exact fractions;
  round trips under any phase and scale, a phase drift and the plain product tested in both. 18
  Python tests fail on the old code; mutants 19 of 19.
  Python 17295 passed, 2 skipped; .NET 13786 passed; conformance 9843/9843 in both. Version
  2026.12.8.25.
- **DBPSK BER theory, dbpsk_ber_theory (ADR 0771).** `½·exp(−Eb/N0)` for the differential
  detector in AWGN, Eb/N0 from dB as for the other curves. 11 vectors in 60-digit decimal; the
  limits, binary noncoherent FSK at twice the Eb/N0 and a Monte-Carlo run through the DBPSK
  modem tested in both. 2 Python tests fail on the old code; mutants 6 of 6.
  Python 17308 passed, 2 skipped; .NET 13799 passed; conformance 9854/9854 in both. Version
  2026.12.8.26.
- **π/4-DQPSK, pi4_dqpsk_modulate and pi4_dqpsk_demodulate (ADR 0772).** Steps of ±π/4 and
  ±3π/4 from the IS-54 table, symbols from an eight-point table with `√½` correctly rounded and +0
  zero parts; detection by the signs of `Im z` and `Re z` on the scaled differential product.
  13 vectors; round trips at any phase and scale, a drift and the plain product tested in both.
  8 Python tests and 13 vectors fail on the old code; mutants 11 of 11.
  Python 17329 passed, 2 skipped; .NET 13816 passed; conformance 9867/9867 in both. Version
  2026.12.8.27.
- **DQPSK BER theory, dqpsk_ber_theory (ADR 0773).** Gray DQPSK and π/4-DQPSK with the
  differential detector in AWGN, without Marcum Q: Simon and Divsalar's integral simplifies to
  `(1/4π)∫ exp(−γ(2 + √2 sin θ))/(√2 + sin θ) dθ`, taken by the trapezoid rule on 4096 steps.
  14 vectors from Marcum's Q and I0 as positive series in 90-digit decimal. Monte-Carlo runs
  through both modems land within 1 %. 3 Python tests fail on the old code; mutants 9 of 10, the
  10th equivalent.
  Python 17346 passed, 2 skipped; .NET 13833 passed; conformance 9881/9881 in both. Version
  2026.12.8.28.
- **Differential 8-PSK, d8psk_modulate and d8psk_demodulate (ADR 0774).** Gray labels to
  eighth-turn steps as for 8-PSK, symbols from the exact eight-point table; detection by the 8-PSK
  atan2 sector on the scaled product, `+0` added so a zero product decides 000. 14 vectors, the
  detections from the largest projection in 60-digit decimal. Round trips, a drift and equality
  with `psk8_demap_hard` tested in both. 9 Python tests fail on the old code; mutants 12 of 12.
  Python 17369 passed, 2 skipped; .NET 13852 passed; conformance 9895/9895 in both. Version
  2026.12.8.29.
- **4-PAM, pam4_map, pam4_demap_hard and pam4_demap_llr (ADR 0775).** Gray pairs to
  `(1 − 2·b0)·(3 − 2·b1)/√5`, one axis of 16-QAM at energy 1, imaginary part +0; hard decision on
  Re y against 0 and `2/√5`, Q ignored and a NaN refused; the shared max-log demapper on the four
  levels. `qam16_ber_theory` serves 4-PAM too. 18 vectors in a new generator, the LLRs in 60-digit
  decimal against the exact levels. The soft-demapping tests run 4-PAM in both, with equality to
  16-QAM's I bits and a Monte-Carlo run against `qam16_ber_theory`. 18 vectors fail on the old
  code; mutants 15 of 15.
  Python 17398 passed, 2 skipped; .NET 13874 passed; conformance 9913/9913 in both. Version
  2026.12.8.30.
- **256-QAM, qam256_map, qam256_demap_hard and qam256_demap_llr (ADR 0776).** Eight bits, each
  axis `(1 − 2a)·(8 + (1 − 2b)·(4 + (1 − 2c)·(3 − 2d)))/√170`, the 64-QAM Gray pattern one level
  deeper; hard decision on `|v|` against `k/√170`, 0 on a threshold; the shared max-log demapper
  on the 256 points. 15 vectors in a new generator, the LLRs over all 256 exact points in 60-digit
  decimal. Gray neighbours, the nearest point, the LLR sign and ties tested in both. 15 vectors
  fail on the old code; mutants 20 of 20. BER and SER theory not yet.
  Python 17428 passed, 2 skipped; .NET 13895 passed; conformance 9928/9928 in both. Version
  2026.12.8.31.
- **256-QAM BER and SER theory, qam256_ber_theory and qam256_ser_theory (ADR 0777).** Exact Gray
  256-QAM in AWGN, `r = √(4·Eb/N0/85)`. The BER is a 13-term erfc sum over 64, its coefficients
  counted from the 16-PAM decision intervals (the same count reproduces 64-QAM's). The SER is
  `p·(2 − p)` with `p = (15/16)·erfc(r)`. There are 20 vectors from −20 to 24 dB, checked in the
  generator against the Gaussian integrated over the decision intervals. Tested in both: a
  Monte-Carlo run through the modem, the limits, and the order against 64-QAM. The 20 vectors fail
  on the old code; mutants 10 of 10, after adding low-Eb/N0 points for the last term.
  Python 17450 passed, 2 skipped; .NET 13917 passed; conformance 9948/9948 in both. Version
  2026.12.8.32.
- **D8PSK error rates, d8psk_ser_theory and d8psk_ber_theory (ADR 0778).** The differential
  detector in AWGN: `Ps = 2·F(π/8)` and `Pb = ⅔·(F(π/8) + F(3π/8))`, with `F` Pawula's
  differential phase tail by Simpson on 4096 panels, exact at `Es/N0 = 0`. 18 vectors in a new
  generator come from the Fourier series of the phase difference, which must first reproduce the
  DQPSK vectors from Marcum's Q to 1e-11. Tested in both: a Monte-Carlo run through the modem, the
  limits, and the curve's place against 8-PSK and DQPSK. 18 vectors and 2 tests fail on the old
  code; mutants 12 of 12.
  Python 17470 passed, 2 skipped; .NET 13937 passed; conformance 9966/9966 in both. Version
  2026.12.9.0.
- **8-PAM, pam8_map, pam8_demap_hard and pam8_demap_llr (ADR 0779).** Three bits to
  `(1 − 2a)·(4 + (1 − 2b)·(3 − 2c))/√21`, one axis of 64-QAM at energy 1; hard decision on `|Re y|`
  against `k/√21`, 0 on a threshold; the shared max-log demapper on the eight points;
  `qam64_ber_theory` serves its BER. 18 vectors in a new generator, the LLRs in 60-digit decimal
  against the exact levels. Tested in both: the soft-demapping properties, Gray neighbours, ties,
  equality with 64-QAM's I bits, and a Monte-Carlo run at 12 dB. 18 vectors fail on the old code;
  mutants 21 of 21.
  Python 17499 passed, 2 skipped; .NET 13959 passed; conformance 9984/9984 in both. Version
  2026.12.9.1.
- **MSK, msk_modulate, msk_demodulate and msk_ber_theory (ADR 0780).** Binary CPFSK at `h = ½`,
  exactly `fsk_modulate(bits, 2, sps, 0.5)`; a coherent detector with the half-sine matched filter
  at each symbol boundary, I at even boundaries and Q at odd, and the bits from neighbouring
  decisions; `msk_ber_theory` is `2p(1 − p)`, `p = ½·erfc(√(Eb/N0))`. 33 vectors in a new
  generator, erfc from its series in 80-digit decimal. Tested in both: equality with FSK, round
  trips, the phase-π case, two bit errors from each boundary, ties, `Q < Pb < 2Q` and a Monte-Carlo
  run at 6 dB. 33 vectors fail on the old code; mutants 20 of 20.
  Python 17546 passed, 2 skipped; .NET 14006 passed; conformance 10017/10017 in both. Version
  2026.12.9.2.
- **Offset QPSK, oqpsk_modulate and oqpsk_demodulate (ADR 0781).** QPSK's symbols with
  rectangular pulses, Q half a symbol after I, `n·sps + sps/2` samples (none for no bits); an
  integrate-and-dump detector on each rail, 0 deciding bit 0; `qpsk_ber_theory` serves its BER.
  21 vectors in a new generator. Tested in both: the rails against `qpsk_map`, the half symbols at each end, the unit
  envelope, round trips, plain QPSK read as OQPSK going wrong, ties and a Monte-Carlo run at 6 dB.
  21 vectors fail on the old code; mutants 20 of 20.
  Python 17578 passed, 2 skipped; .NET 14038 passed; conformance 10038/10038 in both. Version
  2026.12.9.3.
- **16-PSK, psk16_map, psk16_demap_hard and psk16_demap_llr (ADR 0782).** Four bits, MSB first,
  to `e^{jπp/8}` with the Gray label `p ⊕ (p >> 1)`; hard decision on the angle in sixteenths,
  0 deciding `0000`; the shared max-log demapper on the 16 points. 17 vectors in a new generator. Tested in both: the
  positions, Gray neighbours across the wrap, the first three bits against 8-PSK, the nearest
  point, edges and signed zeros, the LLR sign, scaling and max-log bound, and a Monte-Carlo SER at
  18 dB. 17 vectors fail on the old code; mutants 16 of 16.
  Python 17604 passed, 2 skipped; .NET 14063 passed; conformance 10055/10055 in both. Version
  2026.12.9.4.
- **16-PSK error rates, psk16_ser_theory and psk16_ber_theory (ADR 0783).** Gray 16-PSK in AWGN
  with `Es = 4·Eb`: `Ps = 2·T(π/16)`, and `Pb = T₁/2 + T₃/2 + (T₉ + T₁₁ − T₁₃ − T₁₅)/4` from the
  sector probabilities weighed by the Gray distances, with the shared Pawula tail. 24 vectors in a
  new generator, which integrates the phase density over each sector and counts the distances by
  brute force. Tested in both: the limits, the bounds, the order against 8-PSK, the
  nearest-neighbour approximation, and Monte-Carlo runs at 2 and 12 dB. 24 vectors fail on the
  old code; mutants 16 of 16.
  Python 17634 passed, 2 skipped; .NET 14094 passed; conformance 10079/10079 in both. Version
  2026.12.9.5.
- **16-PSK carrier phase and loop, psk16_phase_offset, psk16_block_phases and
  psk16_carrier_tracking (ADR 0784).** The carrier phase is `arg(Σ z¹⁶)/16`, in
  `(−π/16, π/16]`. The block phases unwrap in steps of π/8. The decision-directed loop decides
  on a 16-point table built from correctly rounded square roots. 22 vectors in a new generator.
  Tested in both:
  - the range, the modulus and the edges;
  - the scale;
  - 8-PSK read as 16-PSK;
  - the block ramp;
  - the detector's sine;
  - the exact lag, the integrator, and tracking at 30 dB;
  - the lock to π/8.

  22 vectors and 29 tests fail on the old code; mutants 18 of 18.
  Python 17685 passed, 2 skipped; .NET 14138 passed; conformance 10101/10101 in both. Version
  2026.12.9.6.
- **16-PSK decisions in the equalizers (ADR 0785).** `decision="psk16"` is accepted by the LMS,
  RLS and decision-feedback equalizers, with the reference `psk16_map(psk16_demap_hard(y))`. The
  pilots correct slips in steps of π/8. 5 vectors were added to the equalizer and DFE generators.
  Tested in both:
  - the decisions near and off the points;
  - RLS against the DFE;
  - a π/8 slip, and larger slips;
  - the phase loop through an echo at 32 dB.

  5 vectors and 8 tests fail on the old code; mutants 8 of 8.
  Python 17696 passed, 2 skipped; .NET 14151 passed; conformance 10106/10106 in both. Version
  2026.12.9.7.
- **16-PSK in the link (ADR 0786).** `modulation="psk16"` in `qpsk_link`: power 16 for the coarse
  frequency (`|f| < Rs/32`), `psk16_block_phases`, the preamble picking the multiple of π/8, the
  16-PSK carrier loop, decisions and theory, and the equalizers deciding 16-PSK. Three link configs
  in `vectors/links/`, compared across the languages. Tested in both:
  - no errors without noise;
  - the coarse range;
  - the BER at 14 dB against the theory;
  - the carrier loop, and the π/8 ambiguity;
  - an echo through the decision-feedback equalizer;
  - the rate scaling, and bad names.

  10 Python and 10 C# tests fail on the old code; mutants 18 of 18.
  Python 17707 passed, 2 skipped; .NET 14164 passed; conformance 10106/10106 in both. Version
  2026.12.9.8.
- **256-QAM carrier loop, qam256_carrier_tracking (ADR 0787).** The shared decision-directed
  recurrence with each part decided as `qam256_demap_hard` decides it and mapped back as
  `qam256_map` maps it. 6 vectors were added to the carrier loop generator, with the ties by hand
  and off the axes. Tested in both:
  - one symbol and an inner point by hand;
  - the decisions against the mapped hard decisions, ties included;
  - the integrator, tracking at 34 dB and the lock to a multiple of π/2;
  - the mean slope, and bad arguments.

  6 vectors, 12 Python and 8 C# tests fail on the old code; mutants 16 of 16.
  Python 17734 passed, 2 skipped; .NET 14178 passed; conformance 10112/10112 in both. Version
  2026.12.9.9.
- **256-QAM decisions in the equalizers (ADR 0788).** `decision="qam256"` in `lms_equalizer`,
  `rls_equalizer` and `dfe_equalizer`, the reference `qam256_map(qam256_demap_hard(y))`; the pilots
  correct slips in steps of π/2. 4 vectors were added to the equalizer and DFE generators, the
  decision built there from the bit rules and the PAM-16 rule, the ties by hand. Tested in both:
  - the decisions near and off the points, ties included;
  - RLS against the DFE;
  - a quarter turn the decisions cannot see, undone by the pilots;
  - the phase loop through an echo at 40 dB with no symbol errors, where the 64-QAM decision and
    the taps alone fail;
  - bad decision names.

  4 vectors, 5 Python and 5 C# tests fail on the old code; mutants 8 of 8.
  Python 17746 passed, 2 skipped; .NET 14190 passed; conformance 10116/10116 in both. Version
  2026.12.9.10.
- **256-QAM in the link (ADR 0789).** `modulation="qam256"` in `qpsk_link`, every part as 16-QAM
  and 64-QAM have it: power 4 for the coarse frequency, `qpsk_block_phases`, the preamble picking
  the multiple of π/2, the 256-QAM carrier loop, decisions and theory, and the equalizers deciding
  256-QAM; C# code 8. The blind estimates need 2000 symbols, or the carrier loop, before the outer
  points decide right. Three link configs compared across the languages, 19 dB giving 291 and 309 errors against 234 from theory (the blind phase estimate's loss).
  Tested in both:
  - noiseless offsets over 2000 symbols, and a short frame that needs the loop;
  - the coarse range, the BER, the loop and the π/2 ambiguity;
  - an echo through the DFE that the linear equalizer cannot span;
  - rate scaling and bad names.

  11 Python and 11 C# tests fail on the old code; mutants 12 of 13; the π/4 step survives,
  equivalent wherever 256-QAM decides (it changes the preamble's pick only past π/8, eight times
  what the outer points allow).
  Python 17759 passed, 2 skipped; .NET 14205 passed; conformance 10116/10116 in both. Version
  2026.12.9.11.

- **8- and 16-FSK in the link (ADR 0790).** `modulation="fsk8"` and `"fsk16"` in `qpsk_link`:
  `k = log2 M` bits per symbol, everything else as 2- and 4-FSK have it (ADR 0057);
  `samples_per_symbol` at least `M`; C# codes 9 and 10. Three link configs compared across the
  languages: 8-FSK at 5 dB gives 764 and 845 errors against 773 from theory, 16-FSK at 4 dB 1377
  and 1378 against 1300.
  Tested in both: noiseless delays at 8 to 32 samples per symbol, carrier and clock offsets, the
  BER against theory, and rejected samples per symbol, loops, equalizer and names.

  19 Python and 19 C# tests fail on the old code; mutants 10 of 10.
  Python 17784 passed, 2 skipped; .NET 14230 passed; conformance 10116/10116 in both. Version
  2026.12.9.12.

- **Seventh-order intermodulation and IP7 (ADR 0791).** `two_tone_ip7` and
  `Measurements.TwoToneIp7`: the products `4f₁ − 3f₂` then `4f₂ − 3f₁`, grouped as IP3 and IP5
  group theirs, and `ip7_db = 10·log10 P_t − worst_imd_dbc/6`. 9 vectors in a new generator, the
  expansions of `x + a₇x⁷` on two cosines and `x + a₇|x|⁶x` on two exponentials worked exactly in
  fractions there. Tested in both: the intercept against the expansion (products
  `(35/64)a₇A⁷`, tones `A(1 + (1225/64)a₇A⁶)`), the textbook `A_IP7⁶ = 64/(35|a₇|)` at small
  drive, a quintic making no seventh-order products, the complex envelope, a linear input, and
  rejected tones.

  13 Python tests fail on the old code and the C# tests do not build on it; mutants 9 of 9.
  Python 17806 passed, 2 skipped; .NET 14250 passed; conformance 10125/10125 in both. Version
  2026.12.9.13.

- **Noise figure by the cold-source method (ADR 0792).** `noise_figure_cold_source(output_power,
  gain_db, bandwidth, *, source_temperature=290.0)` and `Measurements.NoiseFigureColdSource`: the
  output noise of a device whose gain and noise bandwidth are known, `T_e = P/(k·B·G) − T_s` with
  `k = 1.380649e-23 J/K`, `F = 1 + T_e/290`, returned as a `ColdSourceNoiseFigure`. 23 vectors in a
  new generator, worked in exact fractions there. Tested in both: simulated devices from 0 to
  12000 K behind sources from 0 to 300 K and gains from −3 to 63.5 dB, the textbook 3 dB
  amplifier at about −81 dBm, the default source at `T₀`, agreement with the Y-factor method on
  the same device, `F` below 1 returned, and rejected arguments (underflowed and overflowed gains
  among them).

  80 Python tests fail on the old code and the C# tests do not build on it; mutants 13 of 15, the two
  survivors equivalent: a zero `k·B·G` makes `F` infinite in C#, and Python's `log10` rejects `F ≤ 0`
  itself.
  Python 17909 passed, 2 skipped; .NET 14353 passed; conformance 10148/10148 in both. Version
  2026.12.9.14.

- **Second-stage correction of the Y-factor noise figure (ADR 0793).**
  `noise_figure_y_factor_corrected(hot_power, cold_power, receiver_hot_power,
  receiver_cold_power, enr_db, *, cold_temperature=290.0)` and
  `Measurements.NoiseFigureYFactorCorrected`: the chain and the receiver alone measured with the
  same source, each pair's `F` by the Y-factor formula (now one shared function in each
  language), the device's gain `G₁ = (hot − cold)/(receiver_hot − receiver_cold)`, and
  `T₁ = T₁₂ − T₂/G₁`, returned as a `CorrectedNoiseFigure` with the gain and both measured noise
  factors. 24 vectors in a new generator, from the noise temperatures' definitions in exact
  fractions. Tested in both: simulated chains over device and receiver temperatures, gains and
  three sources, recovering the device, its gain, the receiver and Friis' sum; the parts against
  `noise_figure_y_factor`; the 5.5 dB the correction removes from a 3 dB amplifier before a 2000 K
  receiver; `F` below 1 returned; and rejected arguments and measurements, each argument's name
  in its error.

  129 Python tests fail on the old code and the C# tests do not build on it; mutants 15 of 16,
  the survivor equivalent: Python's `log10` rejects `F₁ = 0` itself.
  Python 18062 passed, 2 skipped; .NET 14506 passed; conformance 10172/10172 in both. Version
  2026.12.9.15.

- **The Y-factor noise figure across a spectrum (ADR 0794).**
  `noise_figure_y_factor_spectrum(hot_psd, cold_psd, enr_db, *, cold_temperature=290.0)` and
  `Measurements.NoiseFigureYFactorSpectrum` (two overloads in C#: one ENR, or one per bin): the
  Y-factor formula in every bin of two spectra taken with the source hot and cold, through the
  same shared function as the scalar call, so each bin equals it exactly; a bin's error names the
  bin. Returned as a `NoiseFigureSpectrum` of arrays. 16 vectors in a new generator, from the
  noise temperature's definition in exact fractions. Tested in both: every bin against the scalar
  call, a device whose noise rises across the band read through a falling ENR table and a gain
  that varies by bin, one bin, `F` below 1 returned, and rejected arguments and bins.

  20 Python tests fail on the old code and the C# tests do not build on it; mutants 14 of 14.
  Python 18098 passed, 2 skipped; .NET 14541 passed; conformance 10188/10188 in both. Version
  2026.12.9.16.

- **Rapp's amplifier with AM/PM, the modified Rapp model (ADR 0795).**
  `modified_rapp_amplifier(samples, gain, saturation, smoothness, phase_scale, phase_saturation,
  phase_power)` and `Channel.ModifiedRappAmplifier`: Rapp's amplitude unchanged, times
  `e^{jΦ(r)}` with `Φ(r) = α r^q/(1 + (r/β)^q)` radians, written above `r = β` as
  `α β^q/(1 + (r/β)^{−q})` so a large drive reads the limit `α β^q`. 13 vectors in a new
  generator, the formulas by hand in the direct form. Tested in both: the amplitude against
  `rapp_amplifier`, the phase against the formula and by hand for a published 60 GHz set
  (−0.144074° at `r = β`), `α = 0` giving Rapp exactly, the branches meeting at `r = β`,
  `am_am_pm` reading both curves back, zero and NaN samples, a phase past the doubles, and
  rejected arguments.

  22 Python tests fail on the old code and the C# tests do not build on it; mutants 17 of 18,
  the survivor equivalent: C#'s branch test moved to `v ≤ 2` uses the direct form, equal there.
  Python 18133 passed, 2 skipped; .NET 14576 passed; conformance 10201/10201 in both. Version
  2026.12.9.17.

- **Morgan's generalized memory polynomial (ADR 0796).**
  `generalized_memory_polynomial(samples, aligned, lagging=None, leading=None)` and
  `Channel.GeneralizedMemoryPolynomial`: the memory polynomial of `aligned` plus Morgan's
  cross terms `b[k][q][m]·x[n−q]·|x[n−q−m−1]|^(k+1)` and `c[k][q][m]·x[n−q]·|x[n−q+m+1]|^(k+1)`,
  indexed as the paper's first term on every axis, `x` 0 before and after the record. The
  memory polynomial's check and sum are now shared helpers, its messages unchanged. 16
  vectors in a new generator, every term on its own from the definition and the small cases
  by hand; the C# decoder reads arrays of complex tables. Tested in both: the memory
  polynomial exactly without cross terms, every term on its own for random shapes, each axis
  by hand, lagging terms causal and leading ones reaching `M` ahead, linearity in the
  coefficients, and rejected tables named.

  27 Python tests fail on the old code and the C# tests do not build on it; mutants 22 of 22,
  after a 23rd showed C#'s null-plane check repeated the table check's own and it was removed.
  Python 18177 passed, 2 skipped; .NET 14620 passed; conformance 10217/10217 in both. Version
  2026.12.9.18.

- **The memory polynomial's least-squares fit (ADR 0797).**
  `memory_polynomial_fit(samples, output, orders, delays)` and `Channel.MemoryPolynomialFit`:
  the `orders × delays` table minimizing the squared error over every sample, the model's cold
  start included, by Householder QR on columns `x[n−q]·|x[n−q]|^k`, each column and the output
  first scaled exactly by a power of two. A diagonal of `R` at most `2⁻⁴⁰` of the largest
  rejects samples that do not determine the table, as a constant envelope does; the C#
  amplitude fit's solver is now shared, its exact-zero test unchanged. 20 vectors in a new
  generator in exact complex fractions on samples with rational moduli. Tested in both:
  random tables recovered, hand values, the residual orthogonal to every column, no nearby
  table better, a square system interpolating, a real table for real data, exact scaling by
  `2^±300`, and rejections.

  37 Python tests fail on the old code and the C# tests do not build on it; mutants 29 of 29, after two
  survivors added an output at the top of the doubles (Python's output scaling) and an
  imaginary power overflow (C#'s check) to the tests.
  Python 18234 passed, 2 skipped; .NET 14672 passed; conformance 10237/10237 in both. Version
  2026.12.9.19.
- **Modified Rapp's phase where its powers overflow (ADR 0798)**, from the review of ADRs 0792
  to 0797: `α = 0` gave NaN instead of Rapp exactly once `r^q` or `β^q` overflowed, and a
  finite phase through an overflowing power came out NaN, in both languages; Python warned
  outside its `errstate`. `α = 0` now returns Rapp's output, and a phase that is not finite is
  recomputed with the power split in four quarter powers multiplied into `α` in turn. 3 new
  vectors by hand; tests in both. 3 Python tests and 6 C# tests fail on the old code; mutants 10
  of 10, after the branch and `α = 0` survivors added `q = 4` cases where `(r/b)^±q` overflows
  and a `q = 40` case where even the quarter power does.
  Python 18240 passed, 2 skipped; .NET 14686 passed; conformance 10240/10240 in both. Version
  2026.12.10.0.
- **The coherent PSK phase tail at very low Eb/N0 (ADR 0799)**, from the review of ADRs 0771 to
  0797: Simpson's rule in θ could not resolve the `e^{−k/sin²θ}` layer at `θ = 0` once `√k` was
  below its step, so `psk16_ser_theory(−300)` gave 0.937424 for 15/16 (relative error `8·10⁻⁵`
  at −100 dB, `3·10⁻⁷` at −40 dB) and 8-PSK likewise, in both languages. For `k < 0.01` the
  tail is now `erfc(√k)/4 + sign(cot ψ)·(e^{−k}/2π)·∫₀^{|cot ψ|} e^{−kt²}/(1 + t²) dt`, exact
  under `t = cot θ`, the smooth integral by Simpson on 4096 panels. 18 new vectors from −300 to
  −30 dB from the two density-integral generators; tests in both against the density's
  expansion to `O(g^1.5)`. 2 Python and 2 C# tests fail on the old code, and 18 vectors; mutants
  12 of 12.
  Python 18266 passed, 2 skipped; .NET 14712 passed; conformance 10264/10264 in both. Version
  2026.12.10.1.
- **Memory polynomial terms whose powers leave the doubles (ADR 0800)**, from the review of ADRs
  0771 to 0797: `memory_polynomial` and `generalized_memory_polynomial` formed `a·x·|x|^k` with
  the power first, so a zero coefficient on a power past the doubles gave NaN (`0·∞`), a power
  below them gave 0 where the term was a normal double, and a cross power past them gave
  `∞ + NaN·j` though `x[n−q]·|x[j]|^(k+1)` was finite, in both languages; Python warned. Each
  term is now `(a·u)·|u|^k` with `x = u·2^e`, `|u|` in `[½, 1)`, times `2^((k+1)·e)` part by
  part: bit for bit the old result where it stayed in the doubles (checked on random inputs),
  right where only the power leaves them. 6 vectors by hand; tests in both, including a
  mantissa above 1 overflowing a coefficient at the top of the doubles and a finite sample
  whose modulus is past them. 6 Python and 6 C# tests and 5 vectors fail on the old code;
  mutants 12 of 12.
  Python 18280 passed, 2 skipped; .NET 14726 passed; conformance 10270/10270 in both. Version
  2026.12.10.2.
- **The cold-source quotient with its exponents kept apart (ADR 0801)**, from the review of ADRs
  0771 to 0797: `noise_figure_cold_source` formed `k·B` and `k·B·G` before dividing, so a
  subnormal `k·B` lost digits silently (`B = 10⁻³⁰⁰` gave `F` wrong by tens of percent) and a
  gain past or below the doubles was rejected though the answer was an ordinary number, in both
  languages. `P/(k·B·G)` is now formed from mantissas and powers of two, the gain split into
  factors inside the doubles past `|gain_db| = 3070`: bit for bit the old result wherever the
  products stayed normal. The "gain too large" and "`k·B·G`" rejections are gone; a quotient
  that is 0 or past the doubles is rejected through `F` as before, a 0 K source included. 4
  vectors by hand and one rejection, the error vectors' notes corrected; tests in both against
  exact fractions. 5 Python and 5 C# tests and 4 vectors fail on the old code. Mutants 12 of
  14: without the clamp Python hangs (caught); C# saturates the factor count at `2³¹` and gets
  the same answer, so the clamp only bounds the work there; a C# mantissa in `[1, 2)` is
  equivalent. A last factor taking the exact remainder of `x` survived and was dropped: equal
  factors are as accurate.
  Python 18291 passed, 2 skipped; .NET 14737 passed; conformance 10275/10275 in both. Version
  2026.12.11.0.
- **The memory polynomial fit on samples scaled by a power of two (ADR 0802)**, from the review
  of ADRs 0771 to 0797: `memory_polynomial_fit` built `x·|x|^k` from the samples as given, so
  an envelope near `10²⁰⁰` was rejected as having powers past the doubles and one near
  `10⁻¹¹⁰` as not determining the table, though both tables were ordinary numbers, in both
  languages; Python also gave `nan+∞j` for a coefficient C# gave as `0+∞j`. The samples are
  now scaled exactly to `|u| < 1/√2` first and each coefficient multiplied back by
  `2^(s·(k+1))` more, real and imaginary parts apart: bit for bit the old table wherever
  nothing over- or underflowed. The "powers past the doubles" rejection is gone; a basis too
  big to allocate stays the platform's out-of-memory error, not `invalid_argument`. 2 vectors by
  hand; tests in both, among them 1100 orders on moduli near 2, rejected rather than
  overflowed. 7 Python and 5 C# tests and 2 vectors fail on the old code. Mutants 10 of 12: a
  zero-sample guard in C# is equivalent (the zero basis is rejected either way); one bit of
  headroom instead of two overflows only past 2048 orders, too slow to test. A clamp on the
  scale-back exponent survived and was dropped: it is reachable only past two million orders.
  Python 18299 passed, 2 skipped; .NET 14745 passed; conformance 10277/10277 in both. Version
  2026.12.11.1.
- **The Y-factor checks named alike in both languages**, from the review of ADRs 0771 to 0797:
  the "receiver F ≤ 0" vector and tests of `noise_figure_y_factor_corrected` failed on the
  chain pair first, so the receiver's rejection was never reached; they now use hot 3, cold 1,
  receiver hot 20, ENR 10 dB at 580 K (`F₁₂ = 3.5`, the receiver's `F = −10/19`), and Python's
  message reads "the receiver's hot and cold powers", not "the receiver_hot and cold powers".
  Python checked hot before cold and C# cold before hot, so a call with both bad named
  different arguments; Python now follows C#'s order, and modified Rapp's phase saturation and
  power likewise. An ENR past the doubles names `enrDb` in C# as in Python, not the hot power.
  `noise_figure_y_factor_spectrum`'s bin errors name `hot_psd` and `cold_psd` in Python, not
  the scalar call's names, and C# builds each message once instead of wrapping it and repeating
  "(Parameter …)". 6 Python and 7 C# tests fail on the old code; mutants 8 of 8.
  Python 18313 passed, 2 skipped; .NET 14759 passed; conformance 10277/10277 in both. Version
  2026.12.11.2.
- **`noise_figure_y_factor_spectrum` without a Python loop per bin**, from the review of ADRs
  0771 to 0797: `10⁶` bins took about 4 s; they now take about 0.5 s with an ENR per bin and
  0.25 s with one ENR. Every bin is computed at once by the scalar call's operations in its
  order, the ENR by Python's own power as there (NumPy's may differ in the last bit), so each bin
  equals the scalar call bit for bit, as the conventions promise; where any bin fails a check,
  the old loop runs and raises for the first such bin. A hot power or ENR that is not finite
  makes `F` not finite, so it needs no test of its own (two mutants adding none survived, and the
  tests were dropped). New tests compare 6000 bins with the scalar call and reject bad powers
  that still give a positive `F`; they pass on the old code too, as they must. Mutants 6 of 6.
  The lead that C# `LeastSquares` with `tiny = 0` misreads an infinite diagonal is unreachable:
  its callers give unit-modulus columns, samples scaled to `|z| ≤ 2`, or `tiny = 2⁻⁴⁰`, so the
  diagonals are finite; no change.
  Python 18318 passed, 2 skipped; .NET 14759 passed; conformance 10277/10277 in both. Version
  2026.12.11.3.
- **The last two leads from the review of ADRs 0771 to 0797 closed without code.** The D8PSK
  generator's Fourier series is now documented as valid up to 15 dB: `F` is a difference of terms
  near 1/2, so rounding costs about `10⁻¹⁶/F` relative (`3·10⁻¹²` at 15 dB, inside the `10⁻¹¹`
  tolerance), and at 20 dB the series disagrees with itself on twice the points by `10⁻⁶`.
  `generalized_memory_polynomial` running shifts past the record length is left as is: those
  terms only add zeros, the extra work is bounded by the table's own size times the record
  length, and skipping them could flip the sign of a zero output, which the C# loop per sample
  would then have to match.
  Python 18318 passed, 2 skipped; .NET 14759 passed; conformance 10277/10277 in both. Version
  2026.12.11.4.
- **`peak_widths` at full height stops at the base** (ADR 0138 corrected), from the review of
  ADRs 0119 to 0140: `height − prominence` rounds an ulp below the base on most ordinary
  spectra (1 less 0.9 is below 0.1), and at `rel_height = 1` the walk then went over the base
  bin and past taller peaks: `[0, 5, 0.1, 1, 0.1, 5, 0]` gave the 1 a width of 5.96 bins, not 2,
  and every one of 1000 random 64-bin spectra had such a peak. The level is now at least the
  base, which `spectral_peaks` and `peak_widths` find by one helper; elsewhere bit for bit the
  old result. A vector by hand; tests in both that no bin inside a full-height width is higher
  than the peak, over 200 random spectra. 1 Python and 1 C# test and 1 vector fail on the old
  code; mutants 7 of 7.
  Python 18320 passed, 2 skipped; .NET 14761 passed; conformance 10278/10278 in both. Version
  2026.12.11.5.
- **The power CCDF counts powers of the scaled record (ADR 0803)**, from the review of ADRs 0119
  to 0140: `power_ccdf` formed `|x|²` as given, so samples near `10²⁰⁰` (or powers whose sum
  left the doubles, from `10¹⁵⁴`) counted nothing above an infinite mean, `[1e200, 1e200,
  2e200]` giving 0 above 0 dB for 1/3, and samples near `10⁻¹⁷⁰` were rejected as having no
  power, in both languages. The counts now use the powers of the record times the power of 2
  that brings its largest part into [1, 2), as `power_ccdf_level` did (ADR 0632), bit for bit
  the old counts wherever nothing over- or underflowed; `mean_power` is the mean rounded into
  the doubles, `inf` past them. 4 vectors by hand; tests in both over scales `2⁻⁵⁶⁰` to `2⁵²⁰`.
  2 Python and 2 C# tests and 4 vectors fail on the old code; mutants 7 of 7.
  Python 18328 passed, 2 skipped; .NET 14769 passed; conformance 10282/10282 in both. Version
  2026.12.11.6.
- **The harmonic series fundamental from scaled tones (ADR 0804)**, from the review of ADRs 0119
  to 0140: `harmonic_series` formed `Σ m·t` as given, so `[8.5e307, 1.7e308]` gave an infinite
  fundamental for `8.5e307`, in both languages; Python's `math.floor(inf)` raised for `[5e-324,
  1]` where C# left the tone unmatched; and C# counted orders in an `int` that wrapped, looping
  forever at `max_order = int.MaxValue`. The sums now use the tones over the power of 2 of the
  largest matched tone, bit for bit the old result wherever nothing overflowed; a ratio past the
  orders is no match before the floor; the search stops at a candidate that rounds to 0, and C#
  counts in a `long`. 2 vectors by hand; tests in both over scales `2⁻¹⁰⁰⁰` and `2¹⁰¹³`. 1
  Python and 2 C# tests fail on the old code, both vectors in Python and the first in C#;
  mutants 7 of 8, the `long` counter
  surviving because its wrap takes about a minute to reach (recorded in the ADR).
  Python 18332 passed, 2 skipped; .NET 14774 passed; conformance 10284/10284 in both. Version
  2026.12.11.7.
- **Spectral variation on scaled widths (ADR 0805)**, from the review of ADRs 0119 to 0140:
  ADR 0690 scaled each frame's densities but not the widths, and the product of the two squared
  norms grows like the width squared, so identical frames on `f = [0, 1e200]` gave 1 for 0, and
  on `[0, 1e-200]` Python raised `ZeroDivisionError` where C# gave −inf. The widths are now
  divided by the power of 2 of the widest, exactly, before the power check and the sums, bit for
  bit the old result wherever nothing over- or underflowed. 2 vectors by hand on bins `2^±600`
  Hz wide; tests in both that scaling the axis by `2^±600` and `2^±1000` changes nothing to the
  bit. 4 Python and 4 C# tests and 2 vectors fail on the old code; mutants 5 of 5.
  Python 18338 passed, 2 skipped; .NET 14780 passed; conformance 10286/10286 in both. Version
  2026.12.11.8.
- **Spectral slope on a scaled axis and PSD (ADR 0806)**, from the review of ADRs 0119 to 0140:
  `spectral_slope` cubed the band width and squared offsets as given, so on `f = [0, 1e110]`
  Python raised `OverflowError` and C# gave slope 0, on `[0, 1e-110]` Python raised
  `ZeroDivisionError` and C# gave +inf, and a band whose power underflowed though its density
  was positive was rejected. The sums are now formed on the axis over the power of 2 of the
  farther band edge and the PSD over that of its largest value, both exactly, and center, level
  and slope are scaled back at the end, bit for bit the old fit wherever nothing over- or
  underflowed; the band needs a positive density, not a positive rounded power. 3 vectors by
  hand; tests in both over scales `2^±400`, `2^±1000` and a band inside one tiny bin. 6 Python
  and 6 C# tests fail on the old code, and Python fails on the vectors, C# on one (the other's
  slope is within the absolute tolerance); mutants 11 of 12, the dB scale's `|y|` equivalent.
  Python 18349 passed, 2 skipped; .NET 14791 passed; conformance 10289/10289 in both. Version
  2026.12.11.9.
- **Spectral flux on scaled widths, densities and rises (ADR 0807)**, from the review of ADRs
  0119 to 0140: `spectral_flux` squared the rises as given, so a rise of `2^1000` gave inf, one
  of `2^-1000` gave 0, and normalized frames gave 0 on bins `2^600` Hz wide and inf on bins
  `2^-600` wide, in both languages; subnormal widths lost bits. The widths are now divided by an
  even power of 2 near the widest, with `normalize` each frame's densities by the power of 2 of
  its largest before its power, and the rises by that of the largest, all exactly, and the flux
  is scaled back at the end, bit for bit the old flux wherever nothing over- or underflowed. 7
  vectors by hand (one needing the square root of a Fraction past the doubles, taken by
  splitting out a power of 4); tests in both over scales of axis and frames. 20 Python and 20 C#
  tests and 5 vectors in each fail on the old code; mutants 12 of 13, one equivalent (which
  width sets the even exponent).
  Python 18390 passed, 2 skipped; .NET 14832 passed; conformance 10296/10296 in both. Version
  2026.12.11.10.
- **Spectral decrease on a scaled axis and PSD (ADR 0808)**, from the review of ADRs 0119 to
  0140: `spectral_decrease` formed `(d − d0)·w·δ` as given, so a step of `2^964` on `2^34` Hz bins
  gave inf for 3/4 and one of `2^-400` on `2^-600` Hz bins gave 0, in both languages. The axis
  is now divided by the power of 2 of the farther band edge and the densities by that of their
  largest, both exactly; the decrease is scale-free, so it is the old one to the bit wherever
  nothing over- or underflowed. 3 vectors by hand; tests in both that powers of 2 on axis and PSD
  change nothing. 4 Python and 4 C# tests and 2 vectors in each fail on the old code; mutants
  6 of 6.
  Python 18400 passed, 2 skipped; .NET 14842 passed; conformance 10299/10299 in both. Version
  2026.12.11.11.
- **dB ratios past the doubles (ADR 0809)**, from the review of ADRs 0119 to 0140:
  `spectral_contrast`, `band_energy_ratio` and `harmonic_to_noise` took the dB value from the
  quotient, so a ratio of `2^2000` gave +inf dB, a subnormal one lost digits, and one that
  rounded to 0 gave −inf in C# and raised `ValueError` (math domain error) in Python. A ratio
  that is not a normal double now takes its dB from the difference of the logs, bit for bit the
  old dB elsewhere; `ratio` itself stays the rounded quotient. 7 vectors by hand (the dB from the
  exact Fraction's integer parts); tests in both over `2^±2k`. 6 Python and 6 C# tests and 7
  vectors in each fail on the old code; mutants 9 of 9. The measurements' own dB helper has the
  same form and is a new lead.
  Python 18419 passed, 2 skipped; .NET 14861 passed; conformance 10306/10306 in both. Version
  2026.12.11.12.
- **Spectral entropy on a scaled axis and PSD (ADR 0810)**, from the review of ADRs 0119 to
  0140: `spectral_entropy` formed the unit-power densities and `e^h` as given, so a band past
  the largest double gave a finite bandwidth and normalized 0 (or Python `OverflowError`),
  `2^-1060` Hz bins gave entropy −inf, and a flat PSD on 0.1 Hz bins gave `normalized` 1 + 2⁻⁵²,
  in both languages. The axis is now divided by the power of 2 of the farther band edge and the
  densities by that of their largest, both exactly; the entropy adds `s ln 2` back, the bandwidth
  is scaled by `2^s` (∞ only past the doubles), and `normalized` is capped at its exact bound 1.
  Results agree with the old ones to rounding, not to the bit, since `s ln 2` is rounded. 3
  vectors by hand (the generator's log of a Fraction past the doubles from its integer parts);
  tests in both over axis scales `2^-1060` to `2^1020`. 3 Python and 3 C# tests and 2 vectors in
  each fail on the old code; mutants 12 of 12.
  Python 18427 passed, 2 skipped; .NET 14869 passed; conformance 10309/10309 in both. Version
  2026.12.11.13.
- **Peak interpolation near the largest double (ADR 0811)**, from the review of ADRs 0119 to
  0140: `interpolate_peak` on the linear scale formed `a − 2b + c` as given, so a peak past about
  `9e307` gave offset −0 and the largest double for an offset of −1/6 and a finite height; on the
  dB scale `10^(v/10)` of the vertex rounded past the doubles at the largest double, raising
  `OverflowError` in Python (which stopped its conformance run) and giving inf in C#. The linear
  values are now divided by the power of 2 of the peak first and the height scaled back, bit for
  bit the old fit elsewhere; the dB height is the peak bin's value times `10^(rise/10)`, which
  agrees with the old one to rounding. 3 vectors by hand; tests in both over powers of 2. 2
  Python and 2 C# tests and 2 vectors fail on the old code; mutants 6 of 6. The ADR 0810 notes
  on the old behaviour past the doubles are corrected.
  Python 18438 passed, 2 skipped; .NET 14880 passed; conformance 10312/10312 in both. Version
  2026.12.11.14.
- **Inharmonicity on scaled heights and frequencies (ADR 0812)**, from the review of ADRs 0119 to
  0140: `inharmonicity` formed `Σ h`, `h·|t − m f0|` and `m·f0` as given, so heights at the
  largest double gave NaN or 0, an order times the fundamental past the doubles gave inf for 4,
  and a height times a spread past the doubles gave inf for about `2^1001`, in both languages.
  The heights are now divided by the power of 2 of the largest and taken as shares of their sum,
  and the tones and fundamental by the power of 2 of the fundamental, both exactly; the result
  agrees with the old one to rounding, not to the bit, since the shares round. 3 vectors by
  hand; tests in both over powers of 2. 5 Python and 5 C# tests and 3 vectors in each fail on
  the old code; mutants 10 of 10.
  Python 18449 passed, 2 skipped; .NET 14891 passed; conformance 10315/10315 in both. Version
  2026.12.11.15.
- **Bin powers that do not underflow (ADR 0813)**, from the review of ADRs 0119 to 0140:
  `_bins`/`Bins` formed `psd·Δ` as given, so a `1e-303` PSD at `1e-20` Hz spacing gave subnormal
  bin powers, and occupied bandwidth spanned the whole band, the centroid was off by 3 % and the
  skewness by 70 %, in both languages. A new `_scaled_bins`/`ScaledBins` gives the powers times
  `2^−s`, `s ≤ 0`, exactly, as far as leaves the largest below `2^960` and the spacing below
  `2^1000`; `_bins`/`Bins` scale them back, so callers not moved are unchanged. Occupied
  bandwidth, `spectral_moments` and `spectral_shape` now use the scaled powers, the densities
  over widths scaled the same way, bit for bit wherever the old powers were normal. 3 vectors by
  hand in exact fractions; tests in both over powers of 2. 9 Python and 9 C# tests and 3 vectors
  in each fail on the old code; mutants 12 of 13, one equivalent (the overflow check on the
  scaled total, which overflows exactly when the true one does). The `_db`/`Db` lead was probed
  and is not reachable; see Next.
  Python 18461 passed, 2 skipped; .NET 14903 passed; conformance 10318/10318 in both. Version
  2026.12.11.16.
- **Flatness, crest, rolloff and irregularity on tiny bins (ADR 0814)**, from the review of ADRs
  0119 to 0140: they formed the densities from bin powers `psd·Δ` and weighed them by band
  overlaps as given, so on a `1e-303` PSD at `1e-20` Hz spacing flatness gave 0, crest 1.58 for
  1.74, rolloff and irregularity were off by percents, in both languages. They now take the
  densities from the scaled bins (ADR 0813) and the overlaps and densities over the powers of 2
  of their largest, exactly, scaling back the means and the rolloff's offset in its bin: bit for
  bit wherever no product was subnormal, and no sum overflows on a PSD near `2^1021`. 4 vectors
  by hand in exact fractions (flatness to 50 digits); tests in both over powers of 2 on the axis
  and the PSD, with spacing `2^−1068`. 39 Python and 30 C# tests and 4 vectors in each fail on the
  old code; mutants 15 of 15.
  Python 18519 passed, 2 skipped; .NET 14945 passed; conformance 10322/10322 in both. Version
  2026.12.11.17.
- **Entropy, contrast and the band ratios on tiny bins (ADR 0815)**, from the review of ADRs 0119
  to 0140: spectral entropy, spectral contrast, the band energy ratio and the harmonic-to-noise
  ratio formed bin powers `psd·Δ` as given, so on a PSD near `2^−1000` at `2^−60` Hz spacing the
  ratios gave 2 for 2.0000009518 and contrast and entropy were off in the seventh digit, in both
  languages. They now take the scaled bins (ADR 0813); contrast's overlaps and each of its means'
  densities, and the band energy ratio's overlaps and each side's densities, are divided by the
  powers of 2 of their largest, exactly, and only the outputs scaled back: bit for bit wherever
  nothing was subnormal. One common power of 2 for both means or both sides was tried first and
  sent a valley `2^−1400` below the peak to 0. 4 vectors by hand in exact fractions; tests in
  both over powers of 2 on the axis and the PSD. 28 Python and 16 C# tests and 4 vectors in each
  fail on the old code; mutants 18 of 18.
  Python 18558 passed, 2 skipped; .NET 14969 passed; conformance 10326/10326 in both. Version
  2026.12.11.18.
- **Slope, decrease, flux and variation on tiny bins (ADR 0816)**, from the review of ADRs 0119
  to 0140: they formed their densities from bin powers `psd·Δ`, so on two bins `2^−60` Hz wide on
  a PSD near `2^−1000` the decrease gave 0.5 for 0.5000002380, the variation 0.2 for
  0.2000002284, the normalized flux `357913941.33` for `357914168.44`, and the slope and level
  were off in the sixth digit, in both languages. They now take the densities of ADR 0814, bit
  for bit wherever no bin power was subnormal. 5 vectors by hand in exact fractions; tests in
  both over powers of 2 on the axis and the PSD. 32 Python and 16 C# tests and 5 vectors in each
  fail on the old code; mutants 10 of 10.
  Python 18603 passed, 2 skipped; .NET 14994 passed; conformance 10331/10331 in both. Version
  2026.12.11.19.
- **Channel power, ACPR, NPR and RRC ACPR on scaled bins (ADR 0817)**, from the review of ADRs
  0119 to 0140: they summed bin powers times overlaps as given, so on bins `2^−60` Hz wide on a
  PSD near `2^−960` channel power gave 0 and ACPR and NPR raised "no power", on bins `2^600` Hz
  wide channel power gave `inf` and ACPR and NPR NaN, and `acpr_rrc` was off in the eighth digit
  near `2^−1000` and wrong at `2^−1068` spacing, in both languages. Each channel is now summed
  over powers of 2 of its largest power and the widest bin, exactly, and scaled back once; a dB
  value comes from the scaled sums where a power is not a normal double. 8 vectors by hand in
  exact fractions. 13 Python and 13 C# tests and 8 vectors in each fail on the old code; mutants
  10 of 10.
  Python 18630 passed, 2 skipped; .NET 15021 passed; conformance 10339/10339 in both. Version
  2026.12.11.20.
- **Tone metrics, SFDR and two-tone IMD on scaled samples (ADR 0818)**, from the review of ADRs
  0119 to 0140: they took the spectrum of the samples as given, so near `2^−520` the bin powers
  were subnormal (SNR 78.0 dB for 76.9, THD, SFDR and IMD off in the sixth digit), near `2^−540`
  they raised "no signal power", a subnormal or overflowing density lost digits or raised, and
  two-tone tones near `2^511` gave `inf` frequencies, in both languages. The samples are now
  divided by the power of 2 of their largest part, exactly, and each power scaled back once by
  `2^(2e)`; the intercept takes the scaled power's log where the power is not a normal double.
  4 vectors by hand from the existing closed forms. 13 Python and 9 C# tests and 4 vectors in
  each fail on the old code; mutants 12 of 12.
  Python 18650 passed, 2 skipped; .NET 15036 passed; conformance 10343/10343 in both. Version
  2026.12.11.21.
- **dB bandwidth edge on the threshold (ADR 0819)**, from the review of ADRs 0119 to 0140: a drop
  so small that `10^(−drop/10)` rounds to 1 put the threshold on the peak, and a bin tying it gave
  `0/0`, so the edge and the bandwidth were NaN, in both languages. A bin exactly on the threshold
  is now the edge, as the formula gave wherever it was defined. 1 vector by hand. 1 Python and 1
  C# test and 1 vector in each fail on the old code; mutants 4 of 4.
  Python 18653 passed, 2 skipped; .NET 15039 passed; conformance 10344/10344 in both. Version
  2026.12.11.22.
- **Kay frequency at a huge sample rate (ADR 0820)**, from the review of ADRs 0119 to 0140:
  `kay_frequency` multiplied by the sample rate before dividing by 2π, so above about `5.7·10³⁰⁷`
  Hz a frequency below `fs/2` gave `inf`, in both languages. The sample rate is now divided by its
  power of 2, exactly, and the result scaled back, bit for bit wherever it was finite. 1 vector
  by hand. 3 Python and 3 C# tests and 1 vector in each fail on the old code; mutants 2 of 2.
  Python 18658 passed, 2 skipped; .NET 15044 passed; conformance 10345/10345 in both. Version
  2026.12.11.23.
- **Argument checks in the same order in both languages**, the last lead of the review of ADRs
  0119 to 0140: a call with two bad arguments named different ones. C# `Inharmonicity` checked
  the fundamental before the arrays and the arrays element by element, so bad heights at one tone
  and bad frequencies at a later one named the heights (C# `HarmonicCentroid` too); Python
  `interpolate_peak` checked the index before the bins; Python `spectral_flux` checked the band
  between the two frames. Each now checks in the other language's order. A test in each names the
  first bad argument (2 Python and 2 C# fail on the old code); mutants 4 of 4. No change to any
  result.
  Python 18661 passed, 2 skipped; .NET 15048 passed; conformance 10345/10345 in both. Version
  2026.12.14.0.
- **Levinson-Durbin on scaled lags (ADR 0821)**, from the review of ADRs 0141 to 0160: the
  recursion ran on the lags as given, so near the largest double a tap times a lag passed it and
  positive definite lags raised "not positive definite", and subnormal lags gave `k_2 = 3/13` for
  `1/4`, in both languages. The lags are now divided by the power of 2 of their largest part,
  exactly, and the error scaled back once; bit for bit wherever no product left the normal
  doubles. 2 vectors by hand, checked by exact elimination. 2 Python and 3 C# tests and 2 vectors
  in each fail on the old code; mutants 4 of 4.
  Python 18666 passed, 2 skipped; .NET 15053 passed; conformance 10347/10347 in both. Version
  2026.12.14.1.
- **Real cepstrum and minimum phase on scaled samples (ADR 0822)**, from the review of ADRs 0141
  to 0160: the FFT ran on the samples as given, so near the largest double a bin passed it
  (`real_cepstrum` all `inf`, `minimum_phase` NaN, `cepstrum_pitch` lost), and subnormal samples
  lost digits (`c[0]` −742.670 for −742.648), in both languages. When the largest sample's
  exponent is more than 500 from 0 the samples are divided by its power of 2, exactly, `c[0]`
  gets `e·ln 2` and the minimum phase `2^e`; bit for bit elsewhere. 3 vectors by hand (a fourth
  passed on the old code too). 4 Python and 4 C# tests and 3 vectors in each fail on the old
  code; mutants 6 of 6.
  Python 18675 passed, 2 skipped; .NET 15062 passed; conformance 10351/10351 in both. Version
  2026.12.14.2.
- **Harmonic centroid on scaled frequencies (ADR 0823)**, from the review of ADRs 0141 to 0160:
  the sums ran on the frequencies as given, so near `2^1023` the centroid and spread were `inf`,
  near `2^−1000` the spread was 0, and subnormal heights on tiny frequencies gave centroid 0, in
  both languages. The frequencies are now divided by the power of 2 of the largest, exactly, and
  both results scaled back once; bit for bit wherever the old sums were normal. Scaling the
  heights too was tried and dropped: its mutant survived, since the weights `√h` cannot pass the
  doubles. 3 vectors by hand. 3 Python and 3 C# tests and 3 vectors in each fail on the old code;
  mutants 4 of 4.
  Python 18683 passed, 2 skipped; .NET 15070 passed; conformance 10354/10354 in both. Version
  2026.12.14.3.
- **Harmonic-to-noise by exact remainder (ADR 0824)**, from the review of ADRs 0141 to 0160:
  the nearest multiple `m = ⌊f/f0 + 1/2⌋` and the distance `|f − m·f0|` could pass the doubles,
  so with `f0 = 2^1023` a bin `2^1021` from `2^1024` was noise, with `f0 = 2^−1060` every bin
  was, and `f0 = 2^−1074` refused `half_width = 0` (`f0/2` rounds to 0), in both languages. The
  distance is now `min(r, f0 − r)` with `r = fmod(f, f0)`, exact; `m ≥ 1` is `2f ≥ f0`; the
  check is `2·half_width < f0`. 2 vectors by hand. 2 Python and 2 C# tests and 2 vectors in each
  fail on the old code; mutants 6 of 6.
  Python 18687 passed, 2 skipped; .NET 15074 passed; conformance 10356/10356 in both. Version
  2026.12.14.4.
- **Odd-to-even ratio on scaled sums (ADR 0825)**, from the review of ADRs 0141 to 0160: the
  odd and even sums ran on the heights as given, so near `2^1023` they passed the doubles and
  gave `inf` or `nan` for a finite ratio, in both languages. Each sum now runs on its heights
  over the power of 2 of its largest, when that exponent passes 500, exactly, and the quotient is
  scaled back once. 2 vectors by hand. 1 Python and 1 C# test and 2 vectors in each fail on the
  old code; mutants 5 of 5.
  Python 18691 passed, 2 skipped; .NET 15078 passed; conformance 10358/10358 in both. Version
  2026.12.14.5.
- **Harmonic deviation over the orders present (ADR 0826)**, from the review of ADRs 0141 to
  0160: duplicate heights of one order near `2^1023` passed the doubles (`nan`), and the array of
  every order up to the highest ran out of memory for a huge order, in both languages. The
  heights are now divided by an even power of 2 when the largest exponent passes 500, exactly,
  and the sums run over the orders present and their neighbours only, in order: bit for bit in
  C#; Python now sums in C#'s order instead of pairwise. 2 vectors by hand. 3 Python and 2 C#
  tests and 2 C# vectors fail on the old code; the old Python was not run on the vectors, since
  the huge order would have allocated 16 GB (its `nan` was probed by hand); mutants 4 of 4.
  Python 18696 passed, 2 skipped; .NET 15082 passed; conformance 10360/10360 in both. Version
  2026.12.14.6.
- **Autocorrelation on scaled samples (ADR 0827)**, from the review of ADRs 0141 to 0160: the
  products were summed as given, so `[1.5·2^511]·2` gave `inf`, and products below the doubles
  lost digits their normal sum keeps, in both languages. The samples are now divided by the
  power of 2 of the largest part when its exponent passes ±250, exactly, and each lag is scaled
  back once. The review's `0` for `2^−540` is the true result. 3 vectors in Fractions. 2 Python
  and 2 C# tests and 3 vectors in each fail on the old code; mutants 6 of 6.
  Python 18701 passed, 2 skipped; .NET 15087 passed; conformance 10363/10363 in both. Version
  2026.12.14.7.
- **DCT on scaled input (ADR 0828)**, from the review of ADRs 0141 to 0160: `dct` and `idct`
  summed before their scale factor, so `dct([2^1023, 2^1023])[0]` was `inf` for `√2·2^1023`, and
  a C# `idct` partial sum passed the doubles, in both languages. The input is now divided by the
  power of 2 of its largest value when that exponent passes 500, exactly, and each result is
  scaled back once. 2 vectors in exact decimal. 1 Python and 1 C# test fail on the old code;
  `dct.huge` fails in both, and `idct.huge` only in C#, since NumPy's matrix product adds in
  another order. Mutants 4 of 4.
  Python 18704 passed, 2 skipped; .NET 15090 passed; conformance 10365/10365 in both. Version
  2026.12.14.8.
- **Delta coefficients on scaled frames (ADR 0829)**, from the review of ADRs 0141 to 0160:
  the differences passed the doubles near `2^1023`, so `delta([[2^1023], [−2^1023], [2^1023]], 1)`
  gave `∓inf` for `∓2^1023`, in both languages. The frames are now divided by the power of 2 of
  their largest value when that exponent passes 500, exactly, and each delta is scaled back once.
  1 vector in Fractions. 1 Python and 1 C# test and the vector in each fail on the old code;
  mutants 4 of 4.
  Python 18706 passed, 2 skipped; .NET 15092 passed; conformance 10366/10366 in both. Version
  2026.12.14.9.
- **MFCC on scaled bands (ADR 0830)**, from the review of ADRs 0141 to 0160: a band sum or
  product past the doubles gave a log of `inf`, and the DCT raised "samples must be finite",
  in both languages. The weights and the power are now each divided by the power of 2 of their
  largest value when that exponent passes 250, exactly, and the logs take `(sw + sp) ln 2` back.
  2 vectors in decimal. 1 Python and 1 C# test and 2 vectors in each fail on the old code;
  mutants 6 of 6.
  Python 18709 passed, 2 skipped; .NET 15095 passed; conformance 10368/10368 in both. Version
  2026.12.14.10.
- **Mel and ERB scales near 0 and near the largest double (ADR 0831)**, from the review of ADRs
  0141 to 0160, in both languages:
  - HTK mel and the ERB rate now go through `log1p` and `expm1`. `mel_to_hz(1e−10)` was
    `6.2·10⁻¹¹`, and `mel_filterbank` at `fs = 4e−300` was `nan`.
  - `4.37 f` and the ERB inverse's `·1000` are formed over `2^4` past `2^1000`, exactly.
    `hz_to_erb_rate(1e308)` was `inf`.
  - The filterbank's bins use `fs` over `2^s` past exponent 500, exactly. Its `k·fs` was `inf`.
  - 9 vectors, in decimal or by hand. 5 Python and 5 C# tests and 9 vectors in each fail on the
    old code. Mutants 14 of 14.
  Python 18723 passed, 2 skipped; .NET 15109 passed; conformance 10377/10377 in both. Version
  2026.12.14.11.
- **Cross-correlation on scaled samples (ADR 0832)**, from the review of ADRs 0141 to 0160: the
  products were summed as given. So `x = a·[1, 2, 1]`, `y = a·[1, −2, 1]` with
  `a = 1.25·2^511` gave a lag of `−inf` for `−1.40·10³⁰⁸`, and products below the doubles lost
  digits, in both languages. `x` and `y` are now each divided by the power of 2 of their largest
  part when its exponent passes ±250, exactly, and each lag scaled back once. 2 vectors in
  Fractions. 2 Python and 2 C# tests and 2 vectors in each fail on the old code; mutants 10 of
  10.
  Python 18727 passed, 2 skipped; .NET 15113 passed; conformance 10379/10379 in both. Version
  2026.12.14.12.
- **Pitch lags at least 1, and past the doubles (ADR 0833)**, from the review of ADRs 0141 to
  0160: `autocorrelation_pitch` and `cepstrum_pitch` searched lag 0 when `fs/max` was 0, which
  divided by 0 in Python and read lag −1 in C#. `fs/min` past the doubles raised `OverflowError`
  in Python. Every lag is now at least 1, and Python caps the lag bounds at `2^62`, so both cases
  are `invalid_argument`. 4 vectors. 6 Python tests and 4 vectors fail on the old code; in C#, 4
  tests and 2 vectors fail (C# already rejected the infinite lag). Mutants 3 of 3.
  Python 18737 passed, 2 skipped; .NET 15123 passed; conformance 10383/10383 in both. Version
  2026.12.14.13.
- **C# checks arguments in Python's order (ADR 0834)**, from the review of ADRs 0141 to 0160.
  Several C# methods checked their arguments in a different order from Python, so with several
  bad arguments the C# `ParamName` named a different one:
  - `OddEvenRatio`, `Tristimulus` and `HarmonicDeviation` checked heights and orders pair by pair.
  - `Autocorrelation` checked `maxLag` before the samples.
  - `Mfcc` checked `nCoefficients` and `floor` before the weights.
  - `Idct` and `CepstralLifter` named `samples` for `coefficients`.

  C# now follows Python's order; Python is unchanged. 7 C# tests fail on the old code; mutants 7
  of 7.
  Python 18737 passed, 2 skipped; .NET 15130 passed; conformance 10383/10383 in both. Version
  2026.12.14.14.
- **Squared reflections as re² + im² (ADR 0835)**, from the review of ADRs 0141 to 0160: Python
  computed `1 − |k|²` from `abs(k)²`, which rounds the hypot first, where C# used `re² + im²`. So
  `levinson([2, 1 + i], 1)` gave `1 − 2^−53` for 1. Python's levinson, burg, schur,
  lpc_to_reflection, ar_spectral_flatness, reflection_to_autocorrelation and
  lpc_to_autocorrelation now use `re² + im²`. 5 vectors at `1e-16`. 7 Python tests and 4 vectors
  fail on the old code; C# was already right and its 2 new tests pin it. Mutants 7 of 7.
  Python 18749 passed, 2 skipped; .NET 15137 passed; conformance 10388/10388 in both. Version
  2026.12.14.15.
- **dotnet format on a Windows LF checkout**, from the review of ADRs 0141 to 0160: a fresh
  clone with LF line endings failed `dotnet format --verify-no-changes` on Windows at 9 lines in
  `Spectral.cs`, `LinkDfeTests.cs` and `ModifiedRappTests.cs`, each a comment line inside an
  expression, where the formatter wants CRLF. Linux CI passed. The comments now sit above their
  statement or method; no code changed. The LF clone fails before and passes
  after. CLAUDE.md now has the rule.
  Python 18749 passed, 2 skipped; .NET 15137 passed; conformance 10388/10388 in both. Version
  2026.12.14.16.
- **Sample bounds past the doubles (ADR 0836)**, from the review of ADRs 0161 to 0180: Python
  floored `t·fs` and raised `OverflowError` when it passed the doubles in `clarity`,
  `definition`, `iacc`, `lateral_fraction`, `block_leq` and `gcc_phat`, where C# clips the bound
  to the length. Python now caps it at `2^62` first. The `np.prod` lead from the earlier review
  did not reproduce: 800 random products of length 2 to 3000 matched a product in order bit for
  bit. 6 vectors; 5 Python tests and 6 vectors fail on the old code; 1 C# test pins it. Mutants
  6 of 6.
  Python 18760 passed, 2 skipped; .NET 15144 passed; conformance 10394/10394 in both. Version
  2026.12.14.17.
- **Time-weighting gain past the doubles (ADR 0837)**, from the review of ADRs 0161 to 0180:
  `time_weighting` with `τ fs` underflowing to 0 raised `ZeroDivisionError` in Python (C# gave
  the right gain of 1), and with `τ fs` overflowing gave a gain of 0 in both, where `1e-310` is
  right. Both now take `−1/τ/fs` when `τ fs` is not a normal double; other inputs are unchanged.
  2 vectors; a Python and a C# test fail on the old code. Mutants 5 of 5 (one equivalent mutant
  removed by simplifying the Python test to `0 < q < inf`).
  Python 18763 passed, 2 skipped; .NET 15147 passed; conformance 10396/10396 in both. Version
  2026.12.14.18.
- **Errors name the public parameter (ADR 0838)**, from the review of ADRs 0161 to 0180: C#
  errors raised in private helpers named their `p`, which the public method does not have, in
  Clarity, Definition, CentreTime, ModulationTransfer, NoiseCompensatedDecay, PowerCcdf and
  PowerCcdfLevel, and StageSupport named nothing. The helpers now take the caller's name. 6 C#
  tests fail on the old code. Mutants 7 of 7.
  Python 18763 passed, 2 skipped; .NET 15153 passed; conformance 10396/10396 in both. Version
  2026.12.14.19.
- **More errors name the public parameter (ADR 0839)**: C# helpers named their own parameters
  in Crossfade, EncodeSamples, QpskLink (FSK, OFDM, multipath), the phase-noise and tone
  measurements, and the multilevel wavelets. They now take the caller's name. 8 C# tests; 7 fail
  on the old code. Mutants 21 of 21.
  Python 18763 passed, 2 skipped; .NET 15161 passed; conformance 10396/10396 in both. Version
  2026.12.14.20.
- **Bass and treble ratio past the doubles (ADR 0840)**, from the review of ADRs 0161 to 0180:
  a sum of two times past the doubles gave nan, infinity or 0 in both languages. Both sums now
  come from the halved times when either is infinite. 4 vectors. A Python and a C# test fail on
  the old code. Mutants 8 of 8.
  Python 18768 passed, 2 skipped; .NET 15166 passed; conformance 10400/10400 in both. Version
  2026.12.14.21.
- **Helper errors name the caller's parameter (ADR 0841)**, from the ADR 0839 lead: C# helpers
  named their own parameters in Duck, the two-tone measurements, EarlyDecayTime,
  DecayCurvature, Phaser, Tremolo, Vibrato, Chorus, AutoPan, WriteSigmfChannels, BurgPsd and
  DfeEqualizer. They now take the caller's name. 12 C# tests, all failing on the old code.
  Mutants 24 of 26; the 2 survivors are Chorus carriers that Vibrato's check makes unreachable.
  Python 18768 passed, 2 skipped; .NET 15178 passed; conformance 10400/10400 in both. Version
  2026.12.14.22.
- **Bark scale past the doubles (ADR 0842)**, from the review of ADRs 0161 to 0180:
  `hz_to_bark` above about 6.7e306 gave inf in both languages, where 27.6396 is right: `26.81 f`
  overflowed. Above 1e300 it is now `26.81/(1960/f + 1)`, exact there. 2 vectors; a Python and a
  C# test fail on the old code. Mutants 5 of 5.
  Python 18771 passed, 2 skipped; .NET 15181 passed; conformance 10402/10402 in both. Version
  2026.12.14.23.
- **Decay time with the slope past the doubles (ADR 0843)**: `decay_time` at `fs = 1e308` gave 0
  where `6e-308` is right, as `m·fs` overflowed; where `m·fs` underflowed it raised for a falling
  decay. Now `−60/m/fs` and `+inf`. 2 vectors; a Python and a C# test fail on the old code. Mutants 5 of 6
  (the survivor's branch was removed as equivalent).
  Python 18774 passed, 2 skipped; .NET 15184 passed; conformance 10404/10404 in both. Version
  2026.12.14.24.
- **Short Leq and sound exposure with squares past the doubles (ADR 0844)**: `block_leq` and
  `sound_exposure` gave inf where the squares or their sum passed the doubles, and 0 where they
  underflowed, though the result was in the doubles. Each block, and the exposure's input, is now
  squared over the power of 2 of its largest part. 5 vectors; a Python and a C# test fail on the
  old code. Mutants 15 of 15.
  Python 18780 passed, 2 skipped; .NET 15190 passed; conformance 10409/10409 in both. Version
  2026.12.14.25.
- **Clarity with a dynamic range past the squares (ADR 0845)**: `clarity` gave `+inf` or `−inf`
  where one part was more than about `2^540` below the other, as its squares underflowed at the
  shared scale; each part is now summed at its own power of 2, in clarity and definition. 6
  vectors; a Python and a C# test fail on the old code. Mutants 17 of 17.
  Python 18787 passed, 2 skipped; .NET 15197 passed; conformance 10415/10415 in both. Version
  2026.12.14.26.
- **Gammatone at any scale (ADR 0846)**: `gammatone` raised "the response is zero" at
  `f_c = 3e307` or `1e119`, and gave `nan` at tiny rates or underflowed at order 200, as
  `(n/fs)^(N−1)` and `2π f_c` passed the doubles; the taps are now computed in sample time, the
  envelope relative to its largest tap, in logs. 8 vectors; a Python and a C# test fail on the old
  code. Mutants 19 of 19.
  Python 18796 passed, 2 skipped; .NET 15206 passed; conformance 10423/10423 in both. Version
  2026.12.14.27.
- **Errors through the filter and the envelope follower name the caller (ADR 0847)**, from the
  ADR 0841 lead: C# `Svf` and `DeEsser` named `length` for empty samples, `Duck` named `samples`
  for a bad key, and `Vocoder` named `length` or `samples` for its carrier and modulator; private
  overloads now take the caller's name. 4 C# tests fail on the old code. Mutants 11 of 11.
  Python 18796 passed, 2 skipped; .NET 15210 passed; conformance 10423/10423 in both. Version
  2026.12.14.28.
- **An undefined window names the caller's window (ADR 0848)**, from the ADR 0841 lead: every C#
  method with a `window` named `type` for an undefined `WindowType`, from `Spectral.Window`; an
  internal overload now takes the caller's name. A C# test fails on the old code. Mutants 7 of 7.
  Python 18796 passed, 2 skipped; .NET 15211 passed; conformance 10423/10423 in both. Version
  2026.12.14.29.
- **Rotary's errors name its own parameters (ADR 0849)**, from the ADR 0841 lead: C# `Rotary` named
  `rate` for a bad `hornRate` or `drumRate`, and `depth` (its own vibrato swing) for a bad
  `tremoloDepth`, from `Vibrato` and `Tremolo`; private overloads now take the caller's names. A C#
  test fails on the old code. Mutants 7 of 9, the 2 survivors equivalent.
  Python 18796 passed, 2 skipped; .NET 15212 passed; conformance 10423/10423 in both. Version
  2026.12.14.30.
- **TwoBandCompress's errors name the band (ADR 0850)**, from the ADR 0841 lead: C#
  `TwoBandCompress` named `thresholdDb` or `ratio` for a bad threshold or ratio in either band, from
  `Compress`; a private overload now takes the caller's names. A C# test fails on the old code.
  Mutants 8 of 8.
  Python 18796 passed, 2 skipped; .NET 15213 passed; conformance 10423/10423 in both. Version
  2026.12.14.31.
- **SchroederReverb's errors name its own parameters (ADR 0851)**, from the ADR 0841 lead: C#
  `SchroederReverb` named `delay` or `gain` for a bad comb or all-pass delay or gain, from
  `CombFilter` and `AllpassComb`; it now checks them itself and names `combs`, `combGains`,
  `allpasses` and `allpassGain`. An unused all-pass gain is still accepted, as in Python. A C# test
  fails on the old code. Mutants 9 of 9.
  Python 18796 passed, 2 skipped; .NET 15214 passed; conformance 10423/10423 in both. Version
  2026.12.14.32.
- **EnergyTimeCurve's errors name the impulse response (ADR 0852)**, from the ADR 0841 lead: C#
  `EnergyTimeCurve` named `samples` for an empty or non-finite impulse response, from
  `AnalyticSignal`; an internal overload now takes the caller's name. A C# test fails on the old
  code. Mutants 4 of 4.
  Python 18796 passed, 2 skipped; .NET 15215 passed; conformance 10423/10423 in both. Version
  2026.12.14.33.
- **Multitone's errors name the arrays (ADR 0853)**, from the ADR 0841 lead: C# `Multitone` and
  `RealMultitone` named `frequency`, `amplitude` or `phase` for a non-finite value, from `Tone` and
  `RealTone`; their shared check now names `frequencies`, `amplitudes` and `phases`. A C# test fails
  on the old code. Mutants 5 of 5.
  Python 18796 passed, 2 skipped; .NET 15216 passed; conformance 10423/10423 in both. Version
  2026.12.14.34.
- **The one-signal WriteWav names its signal (ADR 0854)**, from the ADR 0841 lead: C#
  `WriteWav(path, signal)` named `channels` for a bad sample, sample rate or byte rate, from the
  multi-channel overload; a private overload now takes the caller's name. A C# test fails on the old
  code. Mutants 6 of 7; the survivor, the file-size error, needs a signal past 4 GB and is untested.
  Python 18796 passed, 2 skipped; .NET 15217 passed; conformance 10423/10423 in both. Version
  2026.12.14.35.
- **LPC errors name the caller's parameters (ADR 0855)**, from the ADR 0841 lead: C#
  `ItakuraSaito` and `CepstralDistance` named `coefficients` for an unstable model, from
  `LpcToReflection` and `LpcToAutocorrelation`, and `LpcToAutocorrelation` named `power` for an
  error whose zero-lag value passes the doubles; private overloads now take the caller's names. Three
  C# tests fail on the old code. Mutants 11 of 11.
  Python 18796 passed, 2 skipped; .NET 15220 passed; conformance 10423/10423 in both. Version
  2026.12.14.36.
- **Convolution, pulse shaping and the fixed-ratio resamplers name the caller's parameters (ADR
  0856)**, from the ADR 0841 lead: C# `Convolve` and `Upsample` named nothing for an empty input,
  `PulseShape` named `factor` for `samplesPerSymbol`, and `Interpolate` and `Decimate` named `up` or
  `down` for `factor`; the shared checks now take the caller's names. Four C# tests fail on the old
  code. Mutants 21 of 21.
  Python 18796 passed, 2 skipped; .NET 15224 passed; conformance 10423/10423 in both. Version
  2026.12.14.37.
- **An equalizer decision on a NaN output names the samples (ADR 0857)**, from the ADR 0841 lead,
  in both languages: the LMS, RLS and decision-feedback equalizers handed an output that overflowed
  to NaN to the hard demapper, which named its own `symbols` or, for QPSK, decided bit 0 and went
  on; they now reject it as `invalid_argument` naming `samples`. Written in the conventions. Tests
  in both languages fail on the old code. Mutants 11 of 11. New lead: the QPSK hard decision on NaN.
  Python 18806 passed, 2 skipped; .NET 15234 passed; conformance 10423/10423 in both. Version
  2026.12.14.38.
- **The QPSK hard decision rejects NaN (ADR 0858)**, from the lead found for ADR 0857, in both
  languages: `qpsk_demap_hard` read a NaN in I or Q as bit 0, while every other hard decision
  rejects it; it is now `invalid_argument`, in the conventions and two new vector cases. Both fail
  on the old code in both runners. Mutants 4 of 4.
  Python 18808 passed, 2 skipped; .NET 15236 passed; conformance 10425/10425 in both. Version
  2026.12.14.39.
- **The SigMF helpers name the caller's parameter (ADR 0859)**, from the ADR 0841 lead: in C#,
  the JSON helpers the SigMF readers and writers share (`CheckAnnotations`, `SampleIndex`,
  `WriteValue`, `Text`, `Obj`, `Num`) and the capture split threw with no `ParamName`, and a
  reserved metadata key named `signal` from every writer; they now take the caller's name
  (`signal`, `channels`, `segments` or `path`). `SigmfNameTests` fails on the old code in 31 of
  32 cases. Mutants 39 of 40, the survivor a check that cannot fail.
  Python 18808 passed, 2 skipped; .NET 15268 passed; conformance 10425/10425 in both. Version
  2026.12.15.0.
- **A sum with no order in the conventions may differ by ulps (ADR 0860)**, the last lead from
  the review of ADRs 0161 to 0180: Python's pairwise `np.sum` and `np.mean` and `math.hypot`
  round differently from C#'s loops and `Sqrt(re² + im²)` (confirmed again: the sum of squares
  behind `sound_exposure` differs in 186 of 200 random inputs). Matching them bit for bit would
  cost speed, accuracy or a copy of NumPy internals, so it is written down instead, in the
  conventions and `docs/testing.md`. No code changes.
  Python 18808 passed, 2 skipped; .NET 15268 passed; conformance 10425/10425 in both. Version
  2026.12.15.1.
- **GMSK modulator, gmsk_modulate (ADR 0861)**, a new slice: MSK with its frequency pulse smoothed
  by a Gaussian filter of bandwidth `BT`, the phase pulse in closed form from `erfc` and not
  truncated (within 1e-44), rearranged so nothing cancels at small `BT` or overflows at large;
  `BT → ∞` gives `msk_modulate`. New `gmsk.py` generator: the closed form in 60-digit decimal,
  checked against Simpson's rule and by hand (phase π/4 at a lone bit's centre); 17 cases. Tests
  in both languages: unit amplitude, the MSK limit, inverted bits conjugating, a quarter turn a
  symbol in a long run, bad arguments. Mutants 35 of 35 (17 Python, 18 C#); the last two
  survivors found test holes: LINQ `Max` skips a NaN, and a zero `sps` raised only from NumPy.
  Python 18847 passed, 2 skipped; .NET 15306 passed; conformance 10442/10442 in both. Version
  2026.12.15.2.
- **GMSK differential detector, gmsk_demodulate (ADR 0862)**: one-symbol differential detection,
  bit 1 where `Im(x[(k + 1)·sps − 1]·conj(x[k·sps])) > 0`, so no carrier phase or gain is needed
  and MSK reads too; noiseless GMSK decodes without error down to `BT = 0.2`. Ten new cases in
  `gmsk.json` (noiseless waveforms from the generator's closed form, each decision checked to be
  0.01 rad clear of a tie; ties and a sequence by hand). Mutants 16 of 16.
  Python 18867 passed, 2 skipped; .NET 15323 passed; conformance 10452/10452 in both. Version
  2026.12.15.3.
- **Gaussian pulse-shaping taps, gaussian_taps (ADR 0863)**: `span·sps + 1` taps laid out like
  `rrc_taps`, `exp(−(c·t)²/2)` with GMSK's `c = 2π·BT/√(ln 2)` so `bt` is the 3 dB bandwidth,
  scaled to unit sum so a frequency pulse keeps its deviation; a huge `bt` leaves one tap.
  New stdlib generator `gaussian_taps.py` (60-digit decimal, checks the transform at `BT` is
  `1/√2`), 17 cases. Mutants 16 of 16. A GFSK modulator can now be built on it.
  Python 18901 passed, 2 skipped; .NET 15357 passed; conformance 10469/10469 in both. Version
  2026.12.15.4.
- **Binary GFSK modulator, gfsk_modulate (ADR 0864)**: GMSK's closed-form Gaussian phase pulse at
  any modulation index `h`, the phase `(π·h)·(S + Σ a_k·p)`; `gmsk_modulate` is now the `h = ½`
  case and its vectors are unchanged bit for bit. `gmsk_demodulate` reads GFSK at `h < 1`
  (noiseless margin at least 0.29 rad at Bluetooth's `BT = 0.5`, `h = 0.32`). 15 new cases in
  `gmsk.json`, two detector cases. Mutants 8 of 10; the two survivors reassociate `π·h·x`, ulps that no vector tolerance sees. New lead: FSK phase overflow at huge `h`.
  Python 18934 passed, 2 skipped; .NET 15390 passed; conformance 10486/10486 in both. Version
  2026.12.15.5.
- **FSK phase overflow rejected (ADR 0865)**, the lead from ADR 0864, in both languages:
  `fsk_modulate`, `fsk_demod_noncoherent` and `gfsk_modulate` gave NaN samples or garbage decisions
  once `π·h` times the phase overflowed (`h` near 1e307). Each now rejects `h` as
  `invalid_argument` where the bound `(π·h)·B` overflows, `B` = `(M − 1)·N`, `M − 1` or `N`;
  floating multiplication is monotonic, so a finite bound means a finite phase. Six new error cases
  and one huge-but-finite case; all six fail on the old code in both runners. Mutants 15 of 15.
  Python 18942 passed, 2 skipped; .NET 15398 passed; conformance 10492/10492 in both. Version
  2026.12.15.6.
- **Chirp phase overflow rejected (ADR 0866)**, found by probing the phase-based generators after
  ADR 0865, in both languages: `chirp` gave NaN samples once `θ[n]` overflowed (`start/fs`,
  `ν₀·n`, `stop − start` or the added `phase` past the doubles). It now rejects that as
  `invalid_argument`, as the FM and PM modulators already did. `tone`, `fm_tone` and
  `frequency_shift` reduce their phase and were already finite. Five new error cases; all fail on
  the old code in both runners. Mutants 6 of 6.
  Python 18957 passed, 2 skipped; .NET 15407 passed; conformance 10497/10497 in both. Version
  2026.12.15.7.
- **DPW sawtooth scale overflow rejected (ADR 0867)**, found fuzzing the waveform generators after
  ADR 0866, in both languages: `dpw_sawtooth` gave NaN samples once `fs/f/4` overflowed (`fs/f`
  near 1e308), the zero difference of two equal squares times infinity. Any sample past the
  doubles is now `invalid_argument`. Two new error cases; both fail on the old code in both
  runners. The fuzz also found the band-limited oscillators' unbounded harmonic count (Next).
  Mutants 6 of 6. Python 18962 passed, 2 skipped; .NET 15412 passed; conformance 10499/10499 in both. Version
  2026.12.15.8.
- **Band-limited oscillators limited to 2^20 harmonics (ADR 0868)**, the lead from ADR 0867, in
  both languages: `bandlimited_sawtooth`, `bandlimited_square` and `bandlimited_triangle` summed
  `fs/(2|f|)` harmonics a sample, so at `fs = 1e308`, `f = 1` they never finished, and Python
  raised `OverflowError` where `fs/(2f)` overflowed. `K` past 2^20 is now `invalid_argument`
  (`frequency`), tested as `(2^20 + 1)·|f| < fs/2`: 0.09 Hz at 192 kHz, below any audio use, and
  at most about a million terms a sample. Nine new error cases; on the old code the Python ones
  fail and the C# ones hang. Mutants 9 of 9.
  Python 18981 passed, 2 skipped; .NET 15425 passed; conformance 10508/10508 in both. Version
  2026.12.15.9.
- **Hard-synced sawtooth ratio overflow rejected (ADR 0869)**, found fuzzing every all-scalar
  function after ADR 0868, in both languages: `hard_sync_sawtooth` gave NaN samples once
  `frequency/sync_frequency` overflowed (infinity times `m = 0`). The ratio past the doubles is now
  `invalid_argument` naming `frequency`. Two new error cases; both fail on the old code in both
  runners. The fuzz's other leads are in Next. Mutants 5 of 5.
  Python 18986 passed, 2 skipped; .NET 15430 passed; conformance 10510/10510 in both. Version
  2026.12.15.10.
- **Loop gains past the doubles rejected (ADR 0870)**, the fuzz lead from ADR 0869, in both
  languages: `pi_loop_gains` returned NaN gains at a huge damping (`4ζ` overflows while `θ`
  underflows to 0) and infinite gains at a subnormal detector gain. A `kp` or `ki` that is not
  finite is now `invalid_argument`. Four new error cases, two of them overflowing one gain only;
  all fail on the old code in both runners. Mutants 6 of 6.
  Python 18995 passed, 2 skipped; .NET 15439 passed; conformance 10514/10514 in both. Version
  2026.12.15.11.
- **BLIT harmonic limit (ADR 0871)**, the fuzz lead from ADR 0870, in both languages: `blit` gave
  NaN samples (C#) or `OverflowError` (Python) where `fs/(2|f|)` or `M = 2H + 1` overflowed, and
  from `fs/(2|f|) = 2^52` `M` was no longer an exact odd integer. `fs/(2|f|) < 2^52` is now
  required, else `invalid_argument` naming `frequency`. Five new error cases and one at the
  largest allowed ratio; the error cases fail on the old code in both runners. Mutants 7 of 7.
  Python 19009 passed, 2 skipped; .NET 15450 passed; conformance 10520/10520 in both. Version
  2026.12.15.12.
- **Supersaw voice past the doubles rejected (ADR 0872)**, the fuzz lead from ADR 0871: Python's
  `supersaw` raised `OverflowError` from `2 ** (cents/1200)` at a huge `detune`; it now takes that
  as an infinite voice frequency, `invalid_argument` as C# already gave. Four new error cases; they
  fail on the old Python and pass on C# unchanged. Mutants 3 of 3.
  Python 19017 passed, 2 skipped; .NET 15458 passed; conformance 10524/10524 in both. Version
  2026.12.15.13.
- **EQ gain that underflows rejected (ADR 0873)**, the fuzz lead from ADR 0872, in both
  languages: at `gain_db` below about −12930, `A = 10^(gain_db/40)` is 0; Python's
  `peaking_eq`, `low_shelf` and `high_shelf` divided by zero (`ZeroDivisionError`), and C# rejected
  the design with no parameter name. `A = 0` is now `invalid_argument` naming `gain_db`. Nine new
  error cases fail on the old Python; the C# unit test fails on the old parameter name. Mutants
  4 of 4.
  Python 19035 passed, 2 skipped; .NET 15470 passed; conformance 10533/10533 in both. Version
  2026.12.15.14.
- **Lagrange taps past the doubles rejected (ADR 0874)**, the fuzz lead from ADR 0873, in both
  languages: `lagrange_fir` returned infinite taps at a delay far from 0 (`|D|^N/N!` past the
  doubles). Any tap that is not finite is now `invalid_argument` naming `delay`. Three new error
  cases fail on the old code in both runners. Mutants 6 of 6.
  Python 19042 passed, 2 skipped; .NET 15477 passed; conformance 10536/10536 in both. Version
  2026.12.15.15.
- **Thiran coefficient past the doubles rejected (ADR 0875)**, the fuzz lead from ADR 0874, in
  both languages: `thiran_allpass(D, 1)` at `D` below about 5.6e-309 returned `a_1 = inf`, since
  `(D − 1)/D` overflowed though the true `a_1` is about 1. A coefficient that is not finite is now
  `invalid_argument` naming `delay`. Two new error cases fail on the old code in both runners.
  Lead: below about 1e-17 `a_1` rounds to 1 (done in ADR 0876). Mutants 5 of 5.
  Python 19047 passed, 2 skipped; .NET 15482 passed; conformance 10538/10538 in both. Version
  2026.12.15.16.
- **Thiran design that rounds to an unstable filter rejected (ADR 0876)**, the lead from ADR 0875,
  in both languages: after forming `a`, `thiran_allpass` runs the step-down of
  `lpc_to_reflection`; any `|k| ≥ 1` is `invalid_argument` naming `delay`. That catches order 1
  below about `D = 5.6e-17` (`a_1` rounds to 1) and large `D` at every order, where the poles crowd
  at `z = 1` and rounding puts them on or outside the circle (from about `D − N + 1 = 85` at
  order 20). `tiny_delay` (`[1, 1]`) is now an error case; six error cases fail on the old code in
  both runners; three new stable cases near the circle. Mutants 5 of 5.
  Python 19064 passed, 2 skipped; .NET 15499 passed; conformance 10546/10546 in both. Version
  2026.12.15.17.
- **Hill number and Rényi diversity at a huge order (ADR 0877)**, in both languages, found by a
  new fuzz of the functions that take a record with extreme finite values: above `q = 3/2` they
  formed `q ln m`, which overflowed near the largest double, so 16 equal shares gave `∞` (true: 16)
  and Hill evenness, Rényi evenness and Sharma–Mittal gave `∞` or NaN. When `q ln m` is infinite
  it is now split as `ln m·(q/(1 − q)) + ln Σ (pᵢ/m)^q/(1 − q)`; other orders unchanged. Four new
  cases fail on the old code in both runners. Mutants 4 of 4; dropping
  `ln Σ/(1 − q)` or using `−ln m` is equivalent there (`q > 1e307`, `q/(1 − q)` rounds to −1).
  Python 19072 passed, 2 skipped; .NET 15507 passed; conformance 10552/10552 in both. Version
  2026.12.15.18.
- **Moving average whose window sum overflows (ADR 0878)**, in both languages, the first fuzz lead
  from ADR 0877: four copies of the largest double gave `∞` though every mean fits, and a complex
  window gave `∞ + NaN·i`. A window whose direct sum is not finite is now summed again with each
  sample times `2^−c` (`2^c ≥ N`), divided by `N`, then multiplied by `2^c`; every other window is
  unchanged bit for bit. Three new cases fail on the old code in both runners. Mutants 7 of 7.
  Python 19076 passed, 2 skipped; .NET 15511 passed; conformance 10555/10555 in both. Version
  2026.12.15.19.
- **McIntosh dominance, McIntosh evenness and Hurlbert's PIE on extreme values (ADR 0879)**, in
  both languages, a fuzz lead from ADR 0877 that was worse than the fuzz showed: values of 1e160
  gave `−∞` (the squares overflow), 1e-200 gave an evenness of 2.37 (the squares underflow to 0),
  and totals past the doubles gave NaN. When the total or the sum of squares is not finite (or,
  for the evenness, the sum of squares is below the smallest normal double), the sums are taken
  again of `x 2^−e`, `2^e` just above the largest value, an exact scaling; every other record is
  unchanged bit for bit. Nine new cases fail on the old code in both runners; the Python test that pinned the
  old quiet NaN now checks the true value. The last fuzz lead, `power_stats` of all
  zeros, was already pinned (PAPR NaN) by a vector; the convention now says so. Mutants 8 of 12; four equivalent:
  dropping the total check (a total past the doubles takes the squares past them too), scaling by
  `2^(e−1)` (exact as well) and dropping the PIE's `N/(N − 1)` (1 to the last bit there).
  Python 19096 passed, 2 skipped; .NET 15531 passed; conformance 10564/10564 in both. Version
  2026.12.15.20.
- **GMSK detector at any level (ADR 0880)**, in both languages, the one real hit of a new fuzz
  that checks every function on its input times `2^k` (`k = ±400, ±600, ±1000`) against each
  output's degree learned at `k = 1, 2`: `gmsk_demodulate` gave every bit 0 for samples near
  `2^600` (`∞ − ∞` is NaN) and near `2^−600` (both products underflow to a tie). The sign of
  `Im u·Re v − Re u·Im v` is now decided from the parts' mantissas and exponents; inputs that
  never overflowed or underflowed decide the same bits. Two new cases fail on the old code in both
  runners. The fuzz's other hits are not scale-free by design (absolute thresholds, fixed
  constellations, absolute phase); `minimum_phase` agreed to 3e-14 of its largest tap. Mutants 8 of 10; two equivalent:
  one exponent off by 1 in the C# `frexp` (every exponent moves, the difference does not) and
  dropping its zero guard (a zero mantissa stays 0 whatever the exponent); a third survivor
  showed a branch for `p = 0` was dead, and it is gone.
  Python 19102 passed, 2 skipped; .NET 15537 passed; conformance 10566/10566 in both. Version
  2026.12.15.21.
- **Mid/side encoding and stereo width near the largest double (ADR 0881)**, in both languages,
  found by the scale fuzz extended to two-array functions: channels of 1.5e308 gave a mid of `∞`,
  and a width of 0 on opposite channels gave NaN, as `(left ± right)/2` overflowed though the
  results fit. Where a mid, side, `m` or `s` is not finite it is formed again from exact halves;
  every other value is unchanged bit for bit. Four new cases fail on the old code in both runners.
  The fuzz's other two-array hits are by design (absolute step sizes, levels in dB, an index; RLS
  squares past the doubles in its own state). Mutants 10 of 10.
  Python 19110 passed, 2 skipped; .NET 15545 passed; conformance 10570/10570 in both. Version
  2026.12.15.22.
- **Blomqvist's beta near the largest double (ADR 0882)**, in both languages, found by searching
  the source for midpoint sums after ADR 0881: with an even count the median `(a + b)/2` of
  values near 1.7e308 overflowed, every sample fell below it, and beta was 0 where it is 1. Where
  that median is not finite it is formed again as `a/2 + b/2`; every other record is unchanged
  bit for bit (a subnormal case pins that the halves are not used there). Two new cases fail on
  the old code in both runners. The other midpoint sums and medians (Hodges-Lehmann, Sen's slope,
  biweight midcorrelation, the running median) agreed with their scaled records. Mutants 7 of 7.
  Python 19115 passed, 2 skipped; .NET 15549 passed; conformance 10573/10573 in both. Version
  2026.12.15.23.
- **Group delay of taps near the largest double (ADR 0883)**, in both languages, found by a scale
  fuzz that puts each function's input just under the largest double: `Σ|c_n|`, `P` or `R`
  overflowed and `fir_group_delay` and `sos_group_delay` gave NaN at every frequency. Where any of
  them is not finite, all three are taken again of the taps times `2^-m`, `2^m` just above the
  largest tap, an exact scaling; every other frequency is unchanged bit for bit. Four new cases
  fail on the old code in both runners (one has only `Im R` past the doubles). Mutants 7 of 9; the
  other two change the power of 2, equivalent. The fuzz's other hits are thresholds, constellations,
  phases and adaptive step sizes, not scale-free by design, or leads for the next units.
  Python 19122 passed, 2 skipped; .NET 15556 passed; conformance 10577/10577 in both. Version
  2026.12.15.24.
- **FSK square-law detector at any level (ADR 0884)**, in both languages, found by the near-max
  scale fuzz: `fsk_demod_noncoherent` decided label 0 for every symbol of samples near 2^600
  (every energy infinite) and near 2^-600 (every energy 0), and close labels tied below about
  2^-530. A block with an energy that is not finite, or whose largest energy is below 2^-968, is
  multiplied by `2^-m`, `2^m` just above its largest part, and its energies taken again; every
  other block unchanged. Three new cases fail on the old code in both runners (one has two tones
  0.1 % apart whose energies are subnormal). Mutants 9 of 9.
  Python 19131 passed, 2 skipped; .NET 15565 passed; conformance 10580/10580 in both. Version
  2026.12.15.25.
- **Menhinick's, Margalef's and Gleason's indices past the doubles (ADR 0885)**, in both
  languages, found by the near-max scale fuzz and a probe of the diversity family at 1e307: a
  record whose total is past the largest double gave each index 0. An infinite total is taken
  again of the values times 2^-64, so `√N = √S·2^32` and `ln N = ln S + 64 ln 2`; every other
  record unchanged bit for bit. Three new cases fail on the old code in both runners (the
  Menhinick case checks relative error only, as its value is near 1.5e-154). The rest of the
  family divides by the largest value first and agreed with its scaled records. Mutants 6 of 6.
  Python 19137 passed, 2 skipped; .NET 15571 passed; conformance 10583/10583 in both. Version
  2026.12.15.26.
- **DPSS taper signs where the sign sum is rounding (ADR 0886)**, in both languages, found by a
  new cross-language differential fuzz (every vector case with its float arguments perturbed,
  Python's result checked by the C# runner; 31726 of 31749 agreed, the rest random streams,
  ill-conditioned designs the conventions leave unspecified, and this): the sums that fix a
  taper's sign fall below rounding for high orders, and Python, C# and the generator chose
  different signs. Where the sum is at most 1e-12 of its terms' absolute sum, the largest value
  of the first half is made positive; every other taper keeps its sign. The vectors
  `dpss_20_nw_1_5_all` (tapers 16 and 18 change sign) and new `dpss_32_nw_2_all` fail on the old
  code in both runners, as does a sign test in each language. Mutants 8 of 8.
  Python 19141 passed, 2 skipped; .NET 15575 passed; conformance 10584/10584 in both. Version
  2026.12.15.27.
- **Synchronization estimators on subnormal input (ADR 0887)**, in C#, found by a cross-language
  differential fuzz with every case's data scaled by 2^-1060 and 2^1000 (7291 of 7368 agreed;
  the rest last-digit differences past 1e300 under absolute tolerances, subnormal inputs that
  lose digits, and findings still to triage): C# formed the scale 2^e as a factor, infinite for
  a subnormal block, and `timing_offset`, the QPSK, 8-PSK and 16-PSK phase and frequency
  estimators and their block forms gave NaN (`power_frequency_offset` 0). Each part is now
  scaled with `ScaleB`, as Python does; every other input unchanged bit for bit. Seven new
  vectors of whole numbers times 2^-1070 fail on the old code in the C# runner, as does a
  subnormal test; Python passed already and has the same test. Mutants 9 of 10, one equivalent
  (another exact scale).
  Python 19149 passed, 2 skipped; .NET 15583 passed; conformance 10591/10591 in both. Version
  2026.12.15.28.
- **Group delay and the amplifiers' unit phasor on subnormal input (ADR 0888)**, found by the
  cross-language differential fuzz with data scaled by 2^-1060: NumPy's complex quotient takes a
  reciprocal of the divisor, so Python's `fir_group_delay` and `sos_group_delay` gave infinite
  delays for taps near 2^-1070 and `ghorbani_amplifier` and `rapp_amplifier` above the knee gave
  NaN for subnormal samples. C# gave finite but wrong delays, because its products of subnormal
  taps round to multiples of 2^-1074. Group delay now applies ADR 0883's exact rescale in both
  languages when the taps' absolute sum is below 2^-968 as well; Python's amplifiers now divide
  `x/r` part by part, as C# does. Four new vectors fail on the old code: all four in the Python
  runner, and the FIR one in the C# runner. New tests in both languages fail likewise. Mutants
  7 of 8; one is equivalent (all-zero taps give NaN either way).
  Python 19155 passed, 2 skipped; .NET 15589 passed; conformance 10595/10595 in both. Version
  2026.12.15.29.
- **A Welch median over a NaN segment (ADR 0889)**, in C#, found by a new cross-language
  differential fuzz: it put NaN, inf or -inf into one element of each case's data, and the C#
  runner checked Python's result. Of 18597 cases, 18531 agreed. The rest are inf·0 inside
  FFTs and complex products, where IEEE arithmetic gives NaN in one language and inf in the
  other; the NaN bit pattern each runner decodes from JSON, which the byte writers keep; and one
  finding still to fix (ADR 0890). `welch_psd` with `average="median"`
  sorted each bin with the NaN first and took a finite middle value. A bin with a NaN is now
  NaN, as NumPy's median is. A new vector and a test in each language fail on the old code in C#;
  Python passed already. Mutants 2 of 2.
  Python 19160 passed, 2 skipped; .NET 15594 passed; conformance 10596/10596 in both. Version
  2026.12.15.30.
- **The noise figure spectrum rejects an ENR of -inf dB (ADR 0890)**, in Python, found by the
  NaN and infinity injection fuzz: `noise_figure_y_factor_spectrum` computes every bin at once
  and left the ENR unchecked, since a non-finite ENR was taken to make F non-finite. At -inf dB
  the ENR is 0, and with a cold source below 290 K, F is finite and positive, so Python returned
  a result where the scalar call and C# raised. The fast path now also requires finite ENRs. A
  new error vector and a test in each language fail on the old code in Python; C# passed
  already. Mutants 2 of 2.
  Python 19162 passed, 2 skipped; .NET 15596 passed; conformance 10597/10597 in both. Version
  2026.12.15.31.
- **The Hannah–Kay index and Rényi entropy at a large order (ADR 0891)**, found by a new
  cross-language differential fuzz that sets scalar arguments to extremes such as 1e308 and
  5e-324. `Σ p^α` underflowed to 0, from about `α = 800`. Python then raised `math domain error`
  and C# returned infinity. Where the sum is below 2^-968, both functions now factor out the
  largest share, as the Hill number does (ADR 0877); every other input is unchanged. Six new
  vectors and a test in each language fail on the old code in both languages. Mutants 8 of 8.
  Python 19171 passed, 2 skipped; .NET 15605 passed; conformance 10603/10603 in both. Version
  2026.12.15.32.
- **The Itakura-Saito distance when the error powers' ratio leaves the doubles (ADR 0892)**,
  found by the extreme-scalar fuzz. For error powers `2^-1000` and `2^100` the ratio underflowed
  to 0, and Python raised `math domain error` while C# returned infinity; the distance is
  `1100 ln 2 − 1`. For `1e308` and `2^-1074` both returned `∞ − ∞`, NaN, instead of infinity.
  Outside the normal doubles, the logarithm of the ratio is now a difference of logarithms. Two
  new vectors and a test in each language fail on the old code in both languages. Mutants 4 of 4.
  Python 19174 passed, 2 skipped; .NET 15608 passed; conformance 10605/10605 in both. Version
  2026.12.15.33.
- **The Lomb-Scargle false-alarm level at a tiny probability (ADR 0893)**, found by the
  extreme-scalar fuzz. For a subnormal probability and more than one frequency,
  `P₁ = −expm1(log1p(−p)/M)` rounded to 0. Python then raised `math domain error` and C# returned
  1, where the level is exactly 1/2 for `p = 2^-1074`, `M = 4` and `N = 2155`. Below 2^-1022,
  `log P₁` is now `log p − log M`. Two new vectors and a test in each language fail on the old
  code in both languages. Mutants 4 of 4.
  Python 19178 passed, 2 skipped; .NET 15612 passed; conformance 10607/10607 in both. Version
  2026.12.16.0.
- **Fractional-octave bands below the normal doubles (ADR 0894)**, found by the extreme-scalar
  fuzz. Below about 2^-1012, `f/1000` and `10^e` were subnormal: for a minimum of 1e-320 both
  languages gave centres off by up to 7%, and for 2.2e-321, where `f/1000` rounds to 0, Python
  raised `math domain error` and C# returned no bands. Below 2^-1012 the index bound is now
  `log10 f − 3`, and a centre with `e ≤ −300` is `10^(3 + e)`. Two new vectors and a test in each
  language fail on the old code in both languages. Mutants 4 of 4.
  Python 19181 passed, 2 skipped; .NET 15615 passed; conformance 10609/10609 in both. Version
  2026.12.16.1.
- **A carrier loop whose phase leaves the doubles (ADR 0895)**, in Python, found by the
  extreme-scalar fuzz. At gains near 1e308 one step overflows the phase to ±∞. C# carried NaN on
  through every later symbol, error and phase. Python raised `math domain error` from `math.cos`,
  and the 8-PSK and 16-PSK decisions could not index a NaN angle. Python now does what C# does,
  in all six loops. Six new vectors (by hand) and a test in each language; the vectors fail on
  the old code in Python. Mutants 4 of 4.
  Python 19193 passed, 2 skipped; .NET 15627 passed; conformance 10615/10615 in both. Version
  2026.12.16.2.
- **GMSK and GFSK at a subnormal BT (ADR 0896)**, in Python, found by the extreme-scalar fuzz.
  Below a `bt` of about 1e-309 the pulse table's span `14/c` overflowed, and Python raised
  `OverflowError` (the conformance runner itself crashed on it), where C#'s clamp gave the flat
  phase `π·h·Σa/2`. Python now compares each bound with its clamp first. The generator's closed
  form cancels at such a `c` and gave phase 0, so the two new vectors are by hand. They fail on
  the old code in Python; tests in each language. Mutants 2 of 2.
  Python 19198 passed, 2 skipped; .NET 15632 passed; conformance 10617/10617 in both. Version
  2026.12.16.3.
- **The equalizer's phase loop past the doubles (ADR 0897)**, in Python, found by the
  extreme-scalar fuzz. With `phase_loop_gains` near 1e308, `θ` overflowed after one output, and
  Python raised a math domain error from `math.cos` (and, with pilots, from `round(NaN)`), where
  C# carried NaN on. Python now does what C# does, as for the carrier loops (ADR 0895). Two new
  vectors (by hand) and a test in each language fail on the old code in Python. Mutants 2 of 2.
  Python 19202 passed, 2 skipped; .NET 15636 passed; conformance 10619/10619 in both. Version
  2026.12.16.4.
  From the same fuzz, `gcc_phat` and `qpsk_frequency_offset` at extreme rates were compared with
  C# since: they agree (the peak differs only by FFT rounding).
- **The conformance runners report any library error as a failed case (ADR 0898).** An exception
  other than a bad argument aborted the whole run in both languages, with no report written. It
  now fails that case (`raised <type>`, `threw <type>`) and the run goes on; it never counts as
  `invalid_argument`. A new selftest case (`read_wav` of a missing file) crashed both suites on
  the old code. Mutants 4 of 4.
  Python 19203 passed, 2 skipped; .NET 15637 passed; conformance 10619/10619 in both. Version
  2026.12.16.5.
- **Welch's scale with the sample rate's exponent split off (ADR 0899)**, found by the
  extreme-scalar fuzz. `1/(fs·Σw²)` was one double: at `fs = 2^−1040` it overflowed to `+∞`, so
  every bin of `welch_psd`, `spectrogram`, `cross_spectral_density` and `coherent_output_power`
  was `+∞` and a zero bin NaN (with a warning in Python); at `fs = 2^1022` it was 0, and so was
  every bin. Past `±200` the rate's exponent is now split off and restored in the final exact
  scaling; a spectrogram time past the doubles is `+∞` with no warning. Eight new vectors (by
  hand) and a test in each language fail on the old code in both. Mutants 9 of 9.
  Python 19214 passed, 2 skipped; .NET 15648 passed; conformance 10627/10627 in both. Version
  2026.12.16.6.
- **The other PSD estimators split off the sample rate's exponent too (ADR 0900).** Multitaper,
  Yule-Walker, Burg, Blackman-Tukey and covariance-method divided their unit-scaled density by
  `fs` itself, so at a rate like `3·2^−1060` every bin was `+∞` (with a warning from multitaper in
  Python), and `ar_psd`'s `fs·|A|²` lost bits in the subnormals. They now divide by the rate's
  mantissa and restore `2^−k` in the final exact scaling, through one helper shared with Welch's
  scale. Twelve new vectors (each estimator's first case with samples and rate scaled by powers
  of 2); the six at a tiny rate and a test in each language fail on the old code in both. Mutants
  12 of 12.
  Python 19227 passed, 2 skipped; .NET 15661 passed; conformance 10639/10639 in both. Version
  2026.12.16.7.
- **The ENBW in Hz with the rate's exponent split off (ADR 0901).** Welch's PSD and the
  spectrogram took `enbw_bins·fs` before dividing by `n`, so at `fs = 3·2^1022` with a Hann window
  `enbw_hz` was `+∞` where the true value is `9·2^1019`, in both languages; it now uses ADR 0900's
  split. Python's STFT centers past the doubles are `+∞` without NumPy's warning, as in C#. Three
  new vectors (by hand); the two ENBW ones and a test in each language fail on the old code in
  both. Mutants 3 of 3.
  Python 19231 passed, 2 skipped; .NET 15665 passed; conformance 10642/10642 in both. Version
  2026.12.16.8.
- **A spur threshold whose ratio is past the doubles (ADR 0902), found by the extreme-scalar
  fuzz.** At `threshold_db = 1e300`, Python's `phase_noise_spurs` raised `OverflowError` and C#
  dropped every group over a zero line (`G > 0·∞ = NaN`), though such a group is found at any
  finite threshold. Now the ratio is `+∞` in both languages and a zero line's test is `G > 0`. One
  new vector (by hand) and a test in each language fail on the old code in both. Mutants 5 of 5.
  Python 19233 passed, 2 skipped; .NET 15667 passed; conformance 10643/10643 in both. Version
  2026.12.16.9.
- **Extreme scalars whose results rounding alone decides are not specified (ADR 0903).** This is
  the rest of the extreme-scalar fuzz round's findings: phases near `1e300` rad (`gfsk_modulate`,
  `modified_rapp_amplifier`), gains past the doubles giving `∞ − ∞` (`color_noise`), an
  ill-conditioned fit (`exponential_amplitudes`), and rounding noise over a tiny rate
  (`gcc_phat`, `cross_spectral_density`, `multitaper_line_removal`), where the fuzz kept an
  absolute tolerance that should scale with `1/fs`. Docs only.
  Python 19233 passed, 2 skipped; .NET 15667 passed; conformance 10643/10643 in both. Version
  2026.12.16.10.
- **GMSK's `bt` too large is checked before the bits (ADR 0904), found by the extreme-scalar
  fuzz.** Python checked `c = 2π·bt/√ln 2` finite only after reading the bits, so
  `gmsk_modulate([], 4, 1e308)` gave no samples where C# rejected `bt`, and with a bad bit the
  two named different arguments. Python now checks it with `bt`, as C# does. Two new vectors and
  tests in each language; the Python ones fail on the old code. Mutants 3 of 3.
  Python 19237 passed, 2 skipped; .NET 15670 passed; conformance 10645/10645 in both. Version
  2026.12.16.11.
- **A fuzz round of the integer arguments found no new bug (ADR 0903 extended).** Every count in
  six cases of each op was set to −1, 0, 1, 2, 3 and 4097, Python's result taken as C#'s
  expected value. The disagreements were all ones the conventions leave open: subspace methods
  with more signals than the data hold, ties, ill-conditioned fits, random streams, and two that
  ADR 0903's rule now names: the angle of a sum that is 0 up to rounding (`timing_offset`) and a
  branch on an exact 0 that one FFT gives as `1e−16` (`coherence`). Docs only.
  Python 19237 passed, 2 skipped; .NET 15670 passed; conformance 10645/10645 in both. Version
  2026.12.16.12.
- **Fuzz rounds of short and degenerate arrays found no new bug.** Every array argument of six
  cases of each op was cut to 0, 1, 2 and 3 values, then set to all zeros, all equal (1.5) and
  alternating ±1, with Python's result taken as C#'s expected value, and Python run again with
  warnings as errors (none). The disagreements were pairs the C# runner cannot type at the wrong
  length (Python rejects them), rank-deficient subspace and Prony fits, the instantaneous
  frequency where `z` is 0 (undefined by the conventions), random streams, and angles, logs and
  exact-0 branches on rounding residues, now named in ADR 0903 (an FFT's DC bin of `[1, −1]`).
  Docs only. Python 19237 passed, 2 skipped; .NET 15670 passed; conformance 10645/10645 in both. Version
  2026.12.16.13.
- **Zadoff–Chu sequences, `zadoff_chu` (ADR 0905), a new slice in both languages:**
  `exp(−jπ·u·n·(n + c_f + 2q)/N)` with the phase index exact in integers mod `2N`, so both
  languages take cos and sin of the same double; the root in `1 … N − 1` and coprime to `N`,
  `2 ≤ N ≤ 2^30`, any integer `q`. New stdlib generator `zadoff_chu.py` (exact phase index,
  50-digit cos and sin; it checks constant amplitude, zero autocorrelation and LTE's PSS formula),
  21 cases. Tests of the CAZAC property, prime-length cross-correlation `√N`, `q` as a cyclic
  shift, and the LTE PSS. Mutants 16 of 18 (two equivalent: a root equal to `N` fails the
  gcd test too). Also a fuzz round of string arguments (names swapped, cased, padded or
  emptied) found no new bug. Python 19288 passed, 2 skipped; .NET 15713 passed; conformance 10666/10666 in both. Version
  2026.12.16.14.
- **CRCs, `crc` (ADR 0906), a new slice and a new module, `coding` / `Coding`:** the Rocksoft
  model (width 1 to 64, poly, init, reflect in and out, xor out), bits in and `W` bits out, MSB
  first, so a 64-bit CRC stays exact in the vectors; the C# runner now reads a 64-bit integer
  argument from the number as written. New stdlib generator `crc.py`: polynomial division on
  Python integers, checked against `zlib.crc32`, `binascii.crc_hqx` and the published check values
  of eleven named CRCs (CRC-3/GSM to CRC-64/XZ); 34 cases. Tests of those check values, an
  appended CRC leaving zero, every single-bit error detected. Mutants 22 of 22 (after a 12-bit
  `reflect_in` case for two).
  Python 19354 passed, 2 skipped; .NET 15771 passed; conformance 10700/10700 in both. Version
  2026.12.16.15.

- **Convolutional codes and Viterbi decoding, `convolutional_encode` and `viterbi_decode`
  (ADR 0907), a new slice in `coding` / `Coding`:** rate 1/n feedforward codes, `2 <= K <= 16`,
  generators in the octal notation (bit `K - 1 - d` taps `d` steps back), outputs interleaved,
  terminated with `K - 1` zeros by default; hard-decision Viterbi with full traceback and a fixed
  tie rule (the predecessor with the 0 low bit; unterminated, the lowest state). New stdlib
  generator `convolutional.py`: GF(2) convolution, checked against the textbook (7, 5) example,
  and decoding by brute force over all `2^L` messages, keeping only unique nearest messages; 36
  cases. Tests of linearity, the impulse response, every 2-error pattern for (7, 5), spread errors
  for the K = 7 (171, 133) code, maximum likelihood by brute force, ties in the trellis and at the
  end. Mutants 32 of 32 (after a tie inside the trellis and an odd length past the tail for four).
  Python 19421 passed, 2 skipped; .NET 15823 passed; conformance 10736/10736 in both. Version
  2026.12.16.16.

- **Soft-decision Viterbi decoding, `viterbi_decode_soft` (ADR 0908):** from LLRs, positive for
  bit 0 as the demappers give them; the branch cost is the discrepancy, `|L|` summed over code
  bits that disagree with the sign, so the least-cost path maximizes the correlation; doubles,
  +infinity for unreachable states, ADR 0907's tie rule; non-finite LLRs refused. The two
  decoders now share one trellis. Vectors by exact brute force over all messages (21 new cases,
  one where soft and hard answers differ, one scaled by 2^40). Tests: LLRs of ±1 give the hard
  decoder's answer, ties included; scaling by powers of 2 changes nothing; weak wrong signs that
  beat hard decisions; `bpsk_demap_llr` into the decoder at K = 7. Mutants 15 of 18 (three
  equivalent: the hard bit of an LLR of 0, whose cost is 0 either way, in both languages, and a
  rounded-up step count after the remainder check).
  Python 19460 passed, 2 skipped; .NET 15858 passed; conformance 10757/10757 in both. Version
  2026.12.16.17.
- **LFSR sequences and Gold codes, `lfsr_sequence` and `gold_code` (ADR 0909), a new slice in both
  languages:** a Fibonacci LFSR for any polynomial of degree 1 to 30 given as one integer (`gᵢ` in
  bit `i`, the constant term required), seeded with its first `m` bits as `prbs` is, so the O.150
  polynomials reproduce `prbs`; one period of a Gold code, the second sequence delayed by `shift`,
  so GPS's G2 delays work as written. Preferred pairs are not checked. New stdlib generator
  `gold.py`, which checks all 32 GPS C/A PRNs three ways (phase-selector taps, G2 delay, published
  first chips in octal), 36 cases. Tests of `prbs` agreement, period and balance, the two-valued
  autocorrelation, the three-valued cross-correlation of preferred pairs (m = 5 and 10) and GPS
  first chips. The C# runner gained a 64-bit integer reader. Mutants 25 of 27 (two equivalent: a
  `poly2` above degree 24 fails the same-degree check anyway, and C#'s negative-`poly` check is
  also caught by the degree check). Python 19527 passed, 2 skipped; .NET 15921 passed; conformance 10793/10793 in both. Version
  2026.12.16.18.
- **Puncturing, `puncture` and `depuncture` (ADR 0910), in coding / Coding:** a flat 0/1 pattern
  over the code bits in transmission order keeps bit `i` where `pattern[i mod P]` is 1, the bits
  not necessarily whole periods; the receiver puts the punctured positions back as LLR 0.0, an
  erasure for `viterbi_decode_soft`, given the unpunctured length. New stdlib generator
  `puncture.py`, positions walked one by one with the first cases by hand, 27 cases. Tests include
  the K = 7 (171, 133) code punctured to rate 2/3 and 3/4 decoding noiselessly. Mutants 16 of 17
  (one equivalent: slicing the kept bits to the input's length). Python 19578 passed, 2 skipped; .NET 15964 passed; conformance 10820/10820 in both. Version
  2026.12.16.19.
- **Block interleaving, `block_interleave` and `block_deinterleave` (ADR 0911), in coding /
  Coding:** each block of `R·C` values written row by row into an `R × C` array and read column
  by column; the deinterleaver takes the same `R` and `C`; a whole number of blocks; any 1-D
  array, its dtype kept (C# generic). New stdlib generator `interleave.py`, 30 cases. Tests of the
  inverse, the transpose identity, burst spreading and element types. Mutants 13 of 13, after
  adding a length that is a multiple of `R` but not of a block, and a test that the output is a
  copy (`ravel` would return a view for one row or column). Python 19640 passed, 2 skipped; .NET 16006 passed; conformance 10850/10850 in both. Version
  2026.12.16.20.
- **Self-synchronizing scramblers** ([ADR 0912](adr/0912-scramblers.md)): `scramble` and
  `descramble` in `coding` / `Coding`, `y[t] = x[t] XOR (XOR of y[t − i] over the taps)`, the
  polynomial and seed laid out as for `lfsr_sequence`, degree 1 to 62, seed 0 allowed. Scrambling
  zeros continues the LFSR; the descrambler locks after `m` bits; one channel error makes one
  error per polynomial term. A stdlib generator on a history list, 33 cases; tests in both languages; mutants 16 of 16.
  Python 19704 passed, 2 skipped; .NET 16054 passed; conformance 10883/10883 in both. Version
  2026.12.16.21.
- **Barker codes** ([ADR 0913](adr/0913-barker-codes.md)): `barker_code(length)` in
  `waveforms` / `Waveforms`, ±1 floats starting with +1, lengths 2, 3, 4, 5, 7, 11, 13 (`+−` and
  `++−+` of the two length-2 and length-4 codes). The stdlib generator checks the published table
  by brute force over all 2ⁿ sequences, n ≤ 13, 16 cases; tests in both languages; mutants 12 of 12.
  Python 19742 passed, 2 skipped; .NET 16088 passed; conformance 10899/10899 in both. Version
  2026.12.16.22.
- **Hamming codes** ([ADR 0914](adr/0914-hamming-codes.md)): `hamming_encode` and
  `hamming_decode` in `coding` / `Coding`, `r` from 2 (the repetition code) to 16, Hamming's
  positional form, so the syndrome is the error position; whole blocks only. The stdlib generator
  encodes position by position and decodes by exhaustive nearest-codeword search, 23 cases; tests
  in both languages; mutants 18 of 18 (a redundant copy found by a surviving mutant was removed).
  Python 19790 passed, 2 skipped; .NET 16132 passed; conformance 10922/10922 in both. Version
  2026.12.16.23.
- **Convolutional interleaving** ([ADR 0915](adr/0915-convolutional-interleaving.md)):
  `convolutional_interleave` and `convolutional_deinterleave` in `coding` / `Coding`, Forney's
  B-branch interleaver with delay unit M, branch 0 straight through, cells starting at zero, the
  length unchanged; the pair delays by `(B − 1)·M·B`. The stdlib generator simulates FIFOs and a
  commutator, 31 cases, DVB's B = 12, M = 17 among them; tests in both languages; mutants 15 of 15.
  Python 19845 passed, 2 skipped; .NET 16176 passed; conformance 10953/10953 in both. Version
  2026.12.16.24.
- **Ambiguity function** ([ADR 0916](adr/0916-ambiguity-function.md)): `ambiguity_function` in
  `dsp` / `Dsp`, the narrowband delay-Doppler response, each row the `cross_correlation` of the
  Doppler-shifted signal with the signal, lags `−(N−1) … N−1`, Doppler in cycles per sample with
  the phase reduced to turns first; the stdlib generator checks a constant pulse against the
  closed form and a Barker 13 code and a complex signal against direct sums, 9 cases; tests in
  both languages; mutants 17 of 17.
  Python 19870 passed, 2 skipped; .NET 16197 passed; conformance 10962/10962 in both. Version
  2026.12.16.25.
- **Extended Hamming codes** ([ADR 0917](adr/0917-extended-hamming.md)): `extended_hamming_encode`
  and `extended_hamming_decode` in `coding` / `Coding`, SECDED: the Hamming block plus an overall
  parity bit; decoding gives `ExtendedHammingDecoding(bits, status)`, status 0 clean, 1 corrected,
  2 an even number of errors found with the data left as received. The stdlib generator decodes by
  exhaustive nearest-codeword search, 23 cases; tests in both languages cover every single and
  double error for r = 2, 3, 4; mutants 15 of 15 (a sixteenth, an extra copy of the input, is
  equivalent because `_bits` already copies).
  Python 19913 passed, 2 skipped; .NET 16239 passed; conformance 10985/10985 in both. Version
  2026.12.16.26.
- **Spectral kurtosis** ([ADR 0918](adr/0918-spectral-kurtosis.md)): `spectral_kurtosis` in
  `spectral` / `Spectral`, `S·Σ|X_s|⁴ / (Σ|X_s|²)² − 2` per bin over Welch's segments, one-sided
  for real input and shifted for complex, NaN where a bin has no power, samples scaled past ±200
  first. The stdlib generator works impulses by hand and checks the rest against a direct DFT of
  each segment, 22 cases; tests in both languages (Gaussian noise 0, real noise 1 at DC and
  Nyquist, a tone −1, impulsive noise large); mutants 18 of 18 (a nineteenth, `>= 0` for `> 0` in C#, is equivalent: 0/0 is NaN there too).
  Python 19954 passed, 2 skipped; .NET 16269 passed; conformance 11007/11007 in both. Version
  2026.12.16.27.
- **Wigner-Ville distribution** ([ADR 0919](adr/0919-wigner-ville.md)): `wigner_ville` in
  `spectral` / `Spectral`, `W[n, k] = Σ x[n+m]·conj(x[n−m])·e^{−2πikm/M}` over the lags both ends
  and `⌊(M − 1)/2⌋` allow, real, bin `k` at `k/(2M)` cycles per sample, unwindowed and unscaled.
  The stdlib generator checks an impulse and complex tones against closed forms (one row of
  `|a|²`; the Dirichlet kernel) and the rest against direct sums, 21 cases; tests in both
  languages (a chirp tracks its instantaneous frequency, the time marginal is `M·|x|²`); mutants
  20 of 20 (an equivalent one, `(t + m) % m` for `((t % m) + m) % m`, led to the simpler form).
  Python 19989 passed, 2 skipped; .NET 16295 passed; conformance 11028/11028 in both. Version
  2026.12.16.28.
- **Pseudo Wigner-Ville distribution** ([ADR 0920](adr/0920-pseudo-wigner-ville.md)):
  `pseudo_wigner_ville` in `spectral` / `Spectral`, the Wigner-Ville kernel with lag `m` weighted
  by `h[P + m]` from an odd-length lag window used as given, the lag also limited to `P`, the real
  part taken; `wigner_ville` now shares its kernel. The stdlib generator checks an impulse and
  tones under windows of ones against closed forms and the rest against direct sums, 19 cases;
  tests in both languages (a window of ones gives `wigner_ville` bit for bit, a lag window removes
  the cross term of two pulses); mutants 11 of 11 (two more, the window reversed in each language,
  are equivalent: only its even part reaches the real part).
  Python 20025 passed, 2 skipped; .NET 16318 passed; conformance 11047/11047 in both. Version
  2026.12.16.29.
- **Smoothed pseudo Wigner-Ville distribution**
  ([ADR 0921](adr/0921-smoothed-pseudo-wigner-ville.md)): `smoothed_pseudo_wigner_ville` in
  `spectral` / `Spectral`, the pseudo form with each lag's products also smoothed along time by an
  odd-length time window used as given, rows past the ends left out; the three Wigner-Ville forms
  share one kernel. The stdlib generator checks an impulse against its closed form, two cases by
  hand and the rest against direct double sums, 20 cases; tests in both languages (a time window
  of `[1]` gives the pseudo form bit for bit, five equal weights cancel the cross term of two tones
  0.2 cycles per sample apart); mutants 14 of 14.
  Python 20074 passed, 2 skipped; .NET 16344 passed; conformance 11067/11067 in both. Version
  2026.12.16.30.
- **Automatic gain control** ([ADR 0922](adr/0922-agc.md)): `agc` in `sync` / `Sync`, the
  feedback loop `y = g·x`, `g ← g + rate·(reference − |y|)`, held at 0 and above and at
  `max_gain` and below when given, returning `GainControl(samples, gains)`. The stdlib generator
  checks constant envelopes against the closed form `g[n] = R/a + (g₀ − R/a)(1 − rate·a)ⁿ`, small
  cases by hand and runs the recursion for the rest, 23 cases; tests in both languages (the loop
  settles on the reference, the limits hold); mutants 21 of 21.
  Python 20123 passed, 2 skipped; .NET 16373 passed; conformance 11090/11090 in both. Version
  2026.12.16.31.
- **BPSK carrier loop** ([ADR 0923](adr/0923-bpsk-carrier-loop.md)): `bpsk_carrier_tracking` in
  `sync` / `Sync`, the shared carrier-loop recurrence with the decision `sgn(r.re)`, so
  `e = sgn(r.re)·r.im`, slope `|z|`, locking to a multiple of π. The stdlib generator works one
  and two symbols by hand, checks a static rotation against `φ ← φ + kp·A·sin(θ − φ)` and runs
  the recurrence for the rest, 14 cases; tests in both languages (the proportional lag
  `asin(ω/(A·kp))`, the integrator removes it, the lock π away); mutants 11 of 11.
  Python 20153 passed, 2 skipped; .NET 16395 passed; conformance 11104/11104 in both. Version
  2026.12.16.32.
- **Mueller and Müller timing recovery** ([ADR 0924](adr/0924-mueller-muller-timing.md)):
  `mueller_muller_timing` in `sync` / `Sync`, Gardner's loop with the decision-directed detector
  `Re{conj(d_k)·z_(k−1) − conj(d_(k−1))·z_k}`, `d = sgn(re) + j·sgn(im)`, positive when late;
  the two share one private loop. The stdlib generator works two cases by hand on the sample grid
  and runs the recurrence on sinc-shaped bursts, 16 cases; tests in both languages (the sign
  when early and late, the closed loop finds a 2.3-sample delay on shaped BPSK and QPSK, only one
  point per symbol is read); mutants 14 of 14.
  Python 20184 passed, 2 skipped; .NET 16420 passed; conformance 11120/11120 in both. Version
  2026.12.16.33.
- **Early-late gate timing recovery** ([ADR 0925](adr/0925-early-late-timing.md)):
  `early_late_timing` in `sync` / `Sync`, the shared timing loop with the detector
  `Re{conj(z_k)·(z(τ_k − sps/2) − z(τ_k + sps/2))}` on every symbol, positive when late. The
  stdlib generator works two cases by hand on the sample grid and runs the recurrence on
  sinc-shaped bursts, 16 cases; tests in both languages (the sign when early and late, odd `sps`
  against `fractional_delay`, the closed loop on shaped BPSK and QPSK, whose pattern-noise bias
  grows with the loop bandwidth); mutants 12 of 12.
  Python 20216 passed, 2 skipped; .NET 16446 passed; conformance 11136/11136 in both. Version
  2026.12.16.34.
- **PLL FM demodulator** ([ADR 0926](adr/0926-fm-pll-demodulator.md)): `fm_pll_demodulate` in
  `modulation` / `Modulation`, a second-order phase-locked loop with the detector
  `atan2` of the sample turned back by the loop phase (0 for a zero sample), the PI update, the
  frequency word over `2π·r` as the message and the phase reduced by `2π·round(φ/2π)`. The
  stdlib generator works zero samples and one sample by hand, checks `kp = 1` against the
  discriminator and a first-order loop on a tone against `w·(1 − (1 − kp)^n)`, and runs the
  recurrence for the rest, 17 cases; tests in both languages (tracking through a carrier offset
  and noise); mutants 15 of 17, the two left reducing the phase by floor in place of round,
  the same to rounding.
  Python 20250 passed, 2 skipped; .NET 16479 passed; conformance 11153/11153 in both. Version
  2026.12.16.35.
- **FM pre-emphasis and de-emphasis** ([ADR 0927](adr/0927-fm-emphasis.md)): `fm_preemphasis`
  and `fm_deemphasis` in `modulation` / `Modulation`, the one-pole low-pass
  `y[n] = c·x[n] + a·y[n−1]`, `a = e^{−1/(τ·fs)}`, `c = −expm1(−1/(τ·fs))`, and its exact
  inverse, both from rest. The stdlib generator works steps, impulses and a negligible time
  constant by hand, checks de-emphasis of a pre-emphasized message against the message and runs
  the recurrences for 75 µs and 50 µs at 48 kHz, 23 cases; tests in both languages (each undoes
  the other, the one-pole response, the precision of a long time constant); mutants 14 of 14.
  Python 20298 passed, 2 skipped; .NET 16515 passed; conformance 11176/11176 in both. Version
  2026.12.16.36.
- **FM stereo composite** ([ADR 0928](adr/0928-fm-stereo-composite.md)): `fm_stereo_composite`
  in `modulation` / `Modulation`, `(1 − p)(M + S·sin 2θ) + p·sin θ` with the half sum and half
  difference of the channels and the pilot phase reduced as the tones do. The stdlib generator
  works the pilot at an eighth of the rate, a pilot of 2^1000 and huge channels by hand and
  evaluates the formula for broadcast settings, 22 cases; tests in both languages (coherent
  products recover the sum, the difference and the pilot; swapping the channels flips the
  subcarrier only; a long record keeps the phase exact); mutants 15 of 15. A decoder is not
  built.
  Python 20341 passed, 2 skipped; .NET 16551 passed; conformance 11198/11198 in both. Version
  2026.12.16.37.
- **Multimodulus equalizer** ([ADR 0929](adr/0929-multimodulus-equalizer.md)): `mma_equalizer`
  in `sync` / `Sync`, the constant-modulus loop (now shared) with the per-axis error
  `re(y)(R − re(y)²) + j·im(y)(R − im(y)²)`, `R = 1/2` by default, which also takes out the
  channel's rotation to a quarter turn. The stdlib generator works step 0, a one-tap real gain,
  symbols on the moduli and zero input by hand and runs the recurrence for the rest, 20 cases;
  tests in both languages (QPSK and 16-QAM through a channel turned 0.7 rad come out within a
  quarter turn, where the constant-modulus output does not); mutants 9 of 9.
  Python 20373 passed, 2 skipped; .NET 16577 passed; conformance 11218/11218 in both. Version
  2026.12.16.38.
- **Frequency drift** ([ADR 0930](adr/0930-frequency-drift.md)): `frequency_drift` in
  `channel` / `Channel`, `x[n]·e^{j(2π(ν·n + h·n²) + φ)}`, a frequency rising by a rate in Hz per
  second, with `ν` and `h = rate/(2fs²)` reduced to their fractions and the cycles to the nearest
  whole one. The stdlib generator works eighth-cycle offsets and rates by hand (falling, past
  `2fs²`, `h = 2^45 + 1/8`, a huge offset) and evaluates the formula for a low-orbit Doppler
  ramp, 20 cases; tests in both languages (rate 0 is the frequency offset, the frequency between
  samples ramps, 100000-sample records stay exact); mutants 12 of 12.
  Python 20406 passed, 2 skipped; .NET 16604 passed; conformance 11238/11238 in both. Version
  2026.12.16.39.
- **Doppler fading** ([ADR 0931](adr/0931-doppler-fading.md)): `sinusoid_fading` and
  `doppler_fading` in `channel` / `Channel`. The first is the deterministic sum of sinusoids
  `M^(−1/2) Σ e^{j(2π ν cos(aₘ) n + pₘ)}` with the cycles reduced to the nearest whole one; the
  second the Clarke model, angles `(2πm + θ)/M` with `θ` and the phases drawn uniform, whose
  autocorrelation is `J₀(2π fd k/fs)` exactly. The stdlib generator works one and two sinusoids,
  phases and no Doppler by hand and evaluates the sum for 8 and 16 sinusoids, 19 cases; tests in
  both languages (one sinusoid is a frequency offset, 2·10⁶-sample records stay exact, the
  autocorrelation matches `J₀` over 4000 draws); mutants 15 of 15. The impairments list in Not
  built now names the frequency drift, which ADR 0930 left out.
  Python 20444 passed, 2 skipped; .NET 16629 passed; conformance 11257/11257 in both. Version
  2026.12.16.40.
- **Rician Doppler fading** ([ADR 0932](adr/0932-rician-doppler-fading.md)):
  `rician_doppler_fading` in `channel` / `Channel`, `√(K/(K+1))` times a line-of-sight sinusoid
  at `los_angle` plus `√(1/(K+1))` times the `doppler_fading` scatter; `K = ∞` is the line of
  sight alone and draws nothing. The stdlib generator works the line of sight head-on, behind,
  at 60°, with samples and with no Doppler by hand and evaluates it for two more settings, 16
  cases; tests in both languages (`K = 0` is `doppler_fading`, the mix matches its parts, the
  autocorrelation matches over 4000 draws); mutants 11 of 11.
  Python 20473 passed, 2 skipped; .NET 16650 passed; conformance 11273/11273 in both. Version
  2026.12.16.41.
- **Time-varying and Doppler multipath** ([ADR 0933](adr/0933-doppler-multipath.md)):
  `time_varying_multipath` and `doppler_multipath` in `channel` / `Channel`. The first is the
  tapped delay line `y[n] = Σᵢ gains[i][n]·x[n − delays[i]]` with a gain per path and output
  sample; the second draws each path's row as `√powers[i]` times a `doppler_fading` gain, path
  by path, for frequency-selective Rayleigh fading. The stdlib generator works constant rows,
  one path, a delayed path, a repeated delay and a delay past the end by hand and evaluates
  three paths, 15 cases; tests in both languages (constant rows are `multipath`, the rows are
  drawn in order, path powers and independence over 4000 draws); mutants 17 of 17.
  Python 20511 passed, 2 skipped; .NET 16671 passed; conformance 11288/11288 in both. Version
  2026.12.16.42.
- **Middleton Class A impulsive noise** ([ADR 0934](adr/0934-class-a-noise.md)): `class_a_pdf`
  and `class_a_noise` in `channel` / `Channel`, a Poisson mixture of circular complex
  Gaussians, weights `e^−A A^m/m!` by recurrence, variances `P (m/A + Γ)/(1 + Γ)`, cut at the
  first `m > A` with weight under `10⁻²⁰`; the noise draws the term by inverting one uniform.
  The stdlib generator evaluates the density for five settings and checks it integrates to 1
  with second moment `P` by Simpson's rule, 15 cases; tests in both languages (large `Γ` and
  small `A` against Gaussians, power and tail probabilities over 2·10⁵ draws); mutants 19 of 19.
  Python 20540 passed, 2 skipped; .NET 16692 passed; conformance 11303/11303 in both. Version
  2026.12.16.43.
- **Bit errors** ([ADR 0935](adr/0935-bit-errors.md)): `binary_symmetric`, `gilbert_elliott`
  and `gilbert_elliott_error_rate` in `channel` / `Channel`: each bit flips when a uniform is
  below its probability; Gilbert–Elliott's two-state chain starts from its stationary
  distribution, and its mean error rate is `(p_bg e_g + p_gb e_b)/(p_gb + p_bg)`. The stdlib
  generator works the probabilities 0 and 1 no stream can change and the rate in exact
  fractions, 32 cases; tests in both languages (rates, mean burst length `1/p_bg`, the stationary
  first state); mutants 17 of 19, the other two (`<=` for `<` on a draw, different only when a draw equals the probability exactly) equivalent.
  Python 20587 passed, 2 skipped; .NET 16739 passed; conformance 11335/11335 in both. Version
  2026.12.16.44.
- **FM stereo decoding** ([ADR 0936](adr/0936-fm-stereo-decode.md)): `fm_stereo_decode` in
  `modulation` / `Modulation`, coherent with the composite's own pilot phase: `m = h * c`,
  `d = h * (c sin 2θ)` with the caller's FIR taps, `left = (m + 2d)/(1 − p)`,
  `right = (m − 2d)/(1 − p)`. The stdlib generator evaluates the formula and checks that, for
  the pilot at an eighth of the rate and the eight-tap moving average, constant channels come
  back exactly, 19 cases; tests in both languages; mutants 12 of 12.
  Python 20624 passed, 2 skipped; .NET 16773 passed; conformance 11354/11354 in both. Version
  2026.12.16.45.
- **FM stereo pilot recovery** ([ADR 0937](adr/0937-fm-stereo-pilot.md)):
  `fm_stereo_pilot_phase` and `fm_stereo_demultiplex` in `modulation` / `Modulation`: a
  second-order loop on the real signal, `e = x cos φ`, `v ← v + ki e`,
  `φ ← φ + ω0 + kp e + v` wrapped to `[−π, π]`, and the ADR 0936 decoder with that phase
  (`fm_stereo_decode` now calls it with the composite's own). The stdlib generator evaluates
  both, checks the nominal phase with no gains or no signal and three steps by hand, 30 cases;
  tests in both languages (lock from offsets, the static error without `ki`, a round trip to
  0.01 with the pilot starting late); mutants 17 of 17.
  Python 20682 passed, 2 skipped; .NET 16823 passed; conformance 11384/11384 in both. Version
  2026.12.16.46.
- **Binary erasure channel** ([ADR 0938](adr/0938-binary-erasure.md)): `binary_erasure` in
  `channel` / `Channel`: each bit erased when a uniform is below the probability, the output
  LLRs `1 − 2b` or 0.0 for an erasure, ready for `viterbi_decode_soft`. The stdlib generator
  works the probabilities 0 and 1 no stream can change, 9 cases; tests in both languages (rate,
  independence, a K = 7 code decoding through a tenth of its bits erased); mutants 9 of 12, three equivalent (a draw of exactly 0, and the seed overload's check repeated by the one it calls).
  Python 20701 passed, 2 skipped; .NET 16846 passed; conformance 11393/11393 in both. Version
  2026.12.16.47.
- **FM stereo pilot level** ([ADR 0939](adr/0939-fm-stereo-pilot-level.md)):
  `fm_stereo_pilot_level` in `modulation` / `Modulation`: a lock detector, `z = (2x) sin φ`
  through `y ← y + s (z − y)`, reading `a cos(θ − φ)`. The stdlib generator evaluates the
  recursion and works phases of 0 and ±π/2 by hand, 17 cases; tests in both languages (a locked
  loop reads the pilot level, no pilot and quadrature read about 0); mutants 19 of 20, one equivalent (the same product regrouped in Python's order).
  Python 20731 passed, 2 skipped; .NET 16869 passed; conformance 11410/11410 in both. Version
  2026.12.16.48.
- **4-PAM and 8-PAM carrier loops** ([ADR 0940](adr/0940-pam-carrier-loops.md)):
  `pam4_carrier_tracking` and `pam8_carrier_tracking` in `sync` / `Sync`: the shared
  decision-directed loop with `d = (level(r.re), 0)`, the level the hard demapper gives. The
  stdlib generator runs the recurrence, works one-symbol cases by hand and checks a static
  rotation against `φ ← φ + kp s² sin(θ − φ)`, 26 cases; tests in both languages (the
  detector exactly `|s|² sin(θ − φ)`, the integrator, tracking through noise, lock a multiple
  of π away, and a point just past the 8-PAM `T₂`); mutants 21 of 21.
  Python 20778 passed, 2 skipped; .NET 16908 passed; conformance 11436/11436 in both. Version
  2026.12.17.0.
- **PAM carrier-loop ties reach the decision** (from the review of ADRs 0927 to 0940): the
  `ties_and_zero` vectors of ADR 0940 ran with `kp = 0.1`, so every symbol after the first was
  rotated off its threshold and no vector tested a tie; changing `<` to `<=` at any threshold, or
  `T₂` to `2/√20`, passed all of them. They now run with `kp = ki = 0`, so each real part reaches
  the decision as given, and each of those five mutants fails a vector. The Doppler fading
  conventions and ADR 0931 said each angle `aₘ` is uniform on the circle; each is uniform on its
  own arc of `2π/M`, and the arcs tile the circle, which is what makes the autocorrelation `J₀`.
  Python 20778 passed, 2 skipped; .NET 16908 passed; conformance 11436/11436 in both. Version
  2026.12.17.1.
- **Class A noise at the ends of the doubles** ([ADR 0941](adr/0941-class-a-range.md), from the
  review of ADRs 0927 to 0940): the variance is `P·((m/A + G)/(1 + G))`, the ratio first, so
  `P = 1e308` no longer gives inf noise and a zero density; a variance that is not a positive
  finite double raises in both functions (Python raised `ZeroDivisionError` for one that
  underflowed to 0); a density term whose factor overflows (a subnormal variance) is taken in
  logs, so `G = 1e-320` gives the density, not NaN, and a density past the doubles raises. New
  vectors: `P = 2^1012` checked exactly against `P = 1`, subnormal variances checked by hand and
  in decimal arithmetic, three error cases; tests in both languages; mutants 14 of 14.
  Python 20787 passed, 2 skipped; .NET 16917 passed; conformance 11442/11442 in both. Version
  2026.12.17.2.
- **The normalized equalizer step at the ends of the doubles** ([ADR
  0942](adr/0942-equalizer-step-range.md), from the review of ADRs 0927 to 0940): the LMS, DFE,
  CMA and MMA step is computed on the regressor scaled by a power of two, so `P = Σ|u|²` stays in
  the doubles; samples near `1e-160` no longer turn every tap NaN, and near `1e160` the LMS and
  DFE taps no longer stay frozen (`μ/P` was 0). Bit for bit the old step elsewhere. CMA and MMA
  outputs whose `|y|²` overflows still give NaN, as genuine divergence (ADR 0895). New by-hand
  vectors at `2^±540` in all four; tests in both languages (exact scaling by `2^±530`);
  mutants 19 of 20, one equivalent (any power of two scales exactly). Python 20800 passed, 2
  skipped; .NET 16930 passed; conformance 11448/11448 in both. Version 2026.12.17.3.
- **The Gilbert–Elliott error rate at the ends of the doubles** ([ADR
  0943](adr/0943-gilbert-elliott-rate-range.md), from the review of ADRs 0927 to 0940):
  `gilbert_elliott_error_rate` weighs the states by `p_bg/s` and `p_gb/s`, `s = p_gb + p_bg`, so
  `(5e-324, 5e-324, 0.5, 0.5)` gives 0.5, not 0 (the products underflowed). Not `1 − q`, which
  loses a good-state weight of `1e-20`. Three vectors checked in exact fractions; tests in both
  languages; mutants 5 of 5.
  Python 20804 passed, 2 skipped; .NET 16934 passed; conformance 11451/11451 in both. Version
  2026.12.17.4.
- **Rician K-factor past the doubles** ([ADR 0944](adr/0944-rician-k-factor-int.md), from the
  review of ADRs 0927 to 0940): Python `rician_fading` and `rician_doppler_fading` raise
  `ValueError` ("k_factor must fit in a double") for an integer `k_factor` such as `10**400`,
  not `OverflowError`; one shared check. C# takes a double, so it has nothing to change, and a
  vector cannot carry the integer to it; tests in Python; mutants 1 of 1.
  Python 20806 passed, 2 skipped; .NET 16934 passed; conformance 11451/11451 in both. Version
  2026.12.17.5.
- **Frequency drift phase far into the samples** ([ADR 0945](adr/0945-frequency-drift-phase.md),
  from the review of ADRs 0927 to 0940): `frequency_drift` takes the whole cycles off `h·n²` and
  `ν·n` exactly and adds back each product's exact rounding error (FMA in C#, Dekker's
  two-product in NumPy), so the phase is right to about `1e-16` cycles at any `n`; it was off by
  `7e-5` rad at `n = 1e6`. The generator now evaluates the phase in exact fractions; a new
  3000-sample vector at `1e-13` fails the old rounding; tests in both languages against exact
  integers at `n` up to `2^20`; mutants 7 of 8, one equivalent (a 2^27
  splitter gave the same exact errors over 200000 random products).
  Python 20808 passed, 2 skipped; .NET 16936 passed; conformance 11452/11452 in both. Version
  2026.12.17.6.
- **FM stereo pilot level near the ends of the doubles** ([ADR 0946](adr/0946-fm-stereo-pilot-level-range.md),
  from the review of ADRs 0927 to 0940): where `z − y` alone overflows, `fm_stereo_pilot_level`
  takes the step in halves, `h = s·(z/2 − y/2)`, `y ← (y + h) + h`, so `[0.8e308, −0.8e308]` at
  `π/2` gives the level instead of raising; the old step elsewhere, bit for bit; a `z` past the
  doubles still raises (ADR 0939). The error vector became four by-hand value cases; tests in
  both languages; mutants 7 of 7 (a redundant `z` finite guard, found as an equivalent mutant,
  was removed).
  Python 20814 passed, 2 skipped; .NET 16943 passed; conformance 11455/11455 in both. Version
  2026.12.17.7.
- **Doppler sinusoid cap** ([ADR 0947](adr/0947-doppler-sinusoid-cap.md), the last lead from
  the review of ADRs 0927 to 0940): `num_sinusoids` in `doppler_fading`, `rician_doppler_fading`
  and `doppler_multipath` is from 1 to `2^20` (`MAX_SINUSOIDS`, `MaxSinusoids`), one shared check
  in each language, taken before anything is drawn or allocated; `10**9` allocated 8 GB. New
  error vector; tests in both languages at both ends and past them; mutants 7 of 7 (one
  showed `num_sinusoids = 1` was untested, now tested).
  Python 20819 passed, 2 skipped; .NET 16945 passed; conformance 11456/11456 in both. Version
  2026.12.17.8.
- **Equalizer step order** ([ADR 0948](adr/0948-equalizer-step-order.md), from the review of
  ADRs 0941 to 0947): where `(μ/P')` times a part of the error is past the doubles, the LMS, DFE,
  CMA and MMA step factor takes that part as `(μ/P')·(part·2^-k)`, so one tap at step 2 on
  `x = 2^996`, `d = 1.7e308` gives `w = 2d/2^996 − 1` (`5.1e8`), not `inf + NaN j`, and the DFE's
  feedback tap stays 0, not NaN; bit for bit elsewhere. The four generators mirror it, with
  unchanged output; by-hand vectors in exact fractions for LMS and DFE; tests in both languages;
  mutants 7 of 7.
  Python 20822 passed, 2 skipped; .NET 16948 passed; conformance 11458/11458 in both. Version
  2026.12.17.9.
- **FM stereo pilot level held between `y` and `z`** ([ADR 0949](adr/0949-fm-stereo-pilot-level-held.md),
  from the review of ADRs 0941 to 0947): the halves step of ADR 0946 is clamped to
  `[min(y, z), max(y, z)]`, where the true level lies, so signal `[-8.436536739252796e306, MAX/2]`
  at `π/2` and smoothing 1 gives `MAX`, not `invalid_argument` (the roundings of `(y + h) + h` went
  past the doubles); the other branch is unchanged. By-hand vector; tests in both languages;
  mutants 6 of 6.
  Python 20824 passed, 2 skipped; .NET 16951 passed; conformance 11459/11459 in both. Version
  2026.12.17.10.
- **Class A density where the exponential is under the normal doubles**
  ([ADR 0950](adr/0950-class-a-small-exponential.md), from the review of ADRs 0941 to 0947):
  `class_a_pdf` takes a term in logs where `e^(−r²/sₘ)` is below `2^−1022`, not only where
  `wₘ/(π·sₘ)` overflows, so `P = 1`, `A = 1e-30`, `G = 1e-300` at `r²/s₀ = 740` gives
  `1.3333e-22` (the product of a large factor and a subnormal exponential was off by `2.6e-3`);
  unchanged elsewhere, and no existing vector moved. The generator takes its 40-digit decimal
  branch there too; new vector; tests in both languages against 40-digit decimals; mutants 6 of 6.
  Python 20826 passed, 2 skipped; .NET 16953 passed; conformance 11460/11460 in both. Version
  2026.12.17.11.
- **Class A density near the top of the doubles** ([ADR 0951](adr/0951-class-a-near-the-top.md),
  from the review of ADRs 0941 to 0947): where `r² = re² + im²` overflows, `class_a_pdf` takes it
  at `2^−2k` and puts `2^2k` back after dividing by `sₘ`; where `π·sₘ` overflows, the factor is
  `(wₘ/π)/sₘ`. `P = 1e308`, `A = 1`, `G = 1e10` at `z = 1.4e154` gives `4.4837e-310`, not 0 (both
  overflows hit there), and NumPy no longer warns. Bit for bit elsewhere; no existing vector moved.
  The generator takes `r²` in 40-digit decimals there; new vector; tests in both languages against
  40-digit decimals; mutants 6 of 8: the two that move `k`'s offset of 500 survive, since they
  only cost `r'²/sₘ` a few bits where the density is itself subnormal, below the tests' resolution.
  Python 20828 passed, 2 skipped; .NET 16956 passed; conformance 11461/11461 in both. Version
  2026.12.17.12.
- **Frequency drift phase bound reworded** (ADR 0945, from the review of ADRs 0941 to 0947): the
  ADR, the conventions and both code comments said the phase is accurate to the doubles at any `n`;
  they now give the bound, about `2^−53 + n²·2^−105` cycles, the doubles' own accuracy up to
  `n ≈ 10⁸`; probed against exact fractions at `1.3e-14` cycles at `n = 2^31` and `1.7e-9` at
  `2^40`. Words only; no code or vector changes.
  Python 20828 passed, 2 skipped; .NET 16956 passed; conformance 11461/11461 in both. Version
  2026.12.17.13.
- **Doppler cap in shared vectors** (ADR 0947, the last lead from the review of ADRs 0941 to
  0947): a new `doppler` suite (`vectors/generators/doppler.py`, 16 cases) holds `doppler_fading`
  and `doppler_multipath` where nothing is drawn: no samples in gives none out, and the invalid
  arguments, among them `num_sinusoids` of 0 and `2^20 + 1`; both runners map the two ops.
  `doppler_multipath` now checks `num_sinusoids` itself before allocating its row of ones, so ADR
  0947's "before anything is allocated" holds, and the ADR says so. No result moves; no test sees
  the order of the check (only a large input would), so no mutants for it.
  Python 20844 passed, 2 skipped; .NET 16972 passed; conformance 11477/11477 in both. Version
  2026.12.17.14.
- **Equalizer step at the part's own scale** (ADR 0952, from the review of ADRs 0948 to 0951), in
  `sync` / `Sync`: each nonzero finite part of the error is taken as `m·2^j`, `1 ≤ |m| < 2`, and
  that part of the step factor as `((μ/P')·m)·2^(j−k)`, so `(μ/P')·part` no longer rounds in the
  subnormals before a negative `k` brings it back: one tap from 1 at step 0.3 on `x = 5e-320`,
  `d = 1.7e-319` gives 1.72, not 1.7200688. Bit for bit wherever the product and the factor are
  normal doubles, and ADR 0948's overflow case gives the same result through the same rule; the
  LMS, DFE, CMA and MMA generators mirror it with unchanged output; by-hand LMS and DFE vectors in
  exact fractions; tests in both languages, real and imaginary parts; mutants 6 of 6.
  Python 20848 passed, 2 skipped; .NET 16976 passed; conformance 11479/11479 in both. Version
  2026.12.17.15.
- **Class A density with variances under the normal doubles** (ADR 0953, from the review of ADRs
  0948 to 0951), in `channel` / `Channel`: where the smallest `sₘ` is subnormal and `P < 1/2`, the
  sum is taken at `P·2^−2h`, `z·2^−h` and each term put back by `2^−2h`; a subnormal, nonzero `|z|²`
  is taken at `2^−2k` and put back after the division by `sₘ`. `P = 1e-300`, `A = 30`, `G = 1e-20`
  was off by `5.4e-5` at `z = 0` and `2.7e-4` at `z = 1.3e-160`, and `P = 1`, `A = 1`, `G = 1e-320`
  by `1.6e-4` at `z = 5.5e-160`; now about `4e-16`, and `1e-13` at `P = 1`. Bit for bit where every
  `sₘ` and `|z|²` is normal; `subnormal_variance_peak` moves `3.5e-15` to the generator's now exact
  `|z|²`. The generator takes these in 40-digit decimals; six new vectors; tests in both
  languages against 40-digit decimals; mutants 14 of 14.
  Python 20860 passed, 2 skipped; .NET 16992 passed; conformance 11485/11485 in both. Version
  2026.12.17.16.
- **Class A ratio under the normal doubles at small power** (ADR 0954, from the review of ADRs
  0952 and 0953), in `channel` / `Channel`: in ADR 0953's sum at `P·2^−2h`, an `sₘ` still subnormal
  there (a ratio `G/(1 + G)` under `2^−1022`) is taken as `(P·2^−2h)·(ratio·2^600)`, the `2^−600`
  carried into `r²/sₘ` and `ln sₘ`, its term in logs. `P = 0.4`, `A = 1`, `G = 1e-320` at
  `|z|²/s₀ = 720` was off by `8.5e-2` (as before ADR 0953), `P = 0.49` by `7.2e-3`; now about
  `1e-13`, the term-in-logs budget. No existing vector moves; a new vector; tests in both
  languages against 40-digit decimals; mutants 8 of 8. The review's other leads: a NumPy overflow
  warning in `class_a_pdf`'s `z·2^−h` (next), and `_step_part` rounding twice to 1 subnormal ulp
  in 792 of 200000 random cases, as before ADR 0952, the same in both languages (noted, not fixed).
  Python 20863 passed, 2 skipped; .NET 16995 passed; conformance 11486/11486 in both. Version
  2026.12.17.17.
- **Class A without a NumPy warning far out at small power** (from the review of ADRs 0952 and
  0953), in `channel`: `class_a_pdf` takes `z·2^−h` under NumPy's overflow guard, so `P = 1e-300`
  at `z = 1e300` or `1.7e308` gives 0 quietly, as C# does; before, NumPy warned (an error under the
  test settings). Results unchanged; test in both languages; the old code fails it.
  Python 20864 passed, 2 skipped; .NET 16996 passed; conformance 11486/11486 in both. Version
  2026.12.17.18.
- **WAV range reads** (ADR 0955): `read_wav(path, *, start=0, count=None)` / `ReadWav(path,
  start, count)` walk the chunk headers by seeking and read only frames `start` to `start + count`
  (count clipped at the end, start at most the frame count), each signal's time origin
  `start / sample_rate`; the whole-file read is unchanged. 11 new `read_wav` vectors on the
  existing fixtures (8 ranges, 3 invalid), the frames sliced from the generator's decoded codes;
  tests in both languages; mutants 8 of 8. Not built: streaming writes, ranges of SigMF and
  `.npy` files.
  Python 20888 passed, 2 skipped; .NET 17017 passed; conformance 11497/11497 in both. Version
  2026.12.18.1.
- **SigMF range reads** (ADR 0956): `read_sigmf` / `read_sigmf_channels` (C# `ReadSigmf<T>`,
  `ReadSigmfChannels<T>`) take `start` and `count` as `read_wav` does, counting one channel's
  samples: they seek into the data file and read only those bytes, after checking its whole size
  as before. Time origin `time_origin + start / sample_rate`; an annotation is kept when it starts
  in the range (anywhere from `start` on when the range runs to the end) and moved down by
  `start`, as a capture segment does. A zero sample rate with `start > 0` is still rejected as an
  invalid argument (Python would otherwise divide by zero first). `read_sigmf_captures` takes no
  range. New fixture `range_ri16` and 23 new vectors (15 ranges, 7 invalid, the fixture's whole
  read), each expected record the hand-written whole one sliced; tests in both languages;
  mutants 23 of 23. Not built: ranges of captures and of `.npy` files, streaming writes.
  Python 20928 passed, 2 skipped; .NET 17054 passed; conformance 11520/11520 in both. Version
  2026.12.18.2.
- **`.npy` range reads** (ADR 0957): `read_npy` / `read_npy_2d` (C# `ReadNpy<T>`, `ReadNpy2D<T>`)
  take `start` and `count`, in items (rows, in 2-D), clipped at the end as `read_wav` does. The
  header is read first and the data size checked against the shape as before; then only the
  range's bytes are read: one read in C order (and for any 1-D file), one per column in Fortran
  order. The parse is split into a header step and a decode step, shared with the whole-file and
  `.npz` member reads. 26 new vectors (18 ranges, 8 invalid), each expected value the
  hand-written whole one sliced; tests in both languages; mutants 15 of 15. Not built: ranges of
  `.npz` members and of SigMF captures, streaming writes.
  Python 21057 passed, 2 skipped; .NET 17106 passed; conformance 11546/11546 in both. Version
  2026.12.18.3.
- **WAV append** (ADR 0958): `append_wav(path, channels)` / `AppendWav(path, channels)` add
  frames to a WAV file `read_wav` reads, encoded in the file's own format; the channel count and
  sample rate must match it. Every check and the encoding happen before any byte is written, so a
  bad call leaves the file as it was. Chunks after `data` move after the new frames; the `data`
  size, the RIFF size and the first `fact` chunk of 4 bytes or more before `data` are rewritten.
  Appending to a file `write_wav` wrote gives the bytes of one write of the joined samples. The
  write is not atomic. The `data` walk is shared with `read_wav`, the encoding with `write_wav`.
  18 new vectors (11 appends, each expected file laid out again by hand from its chunks, two
  checked against Python's `wave` module; 7 invalid); tests in both languages; mutants 19 of 21
  killed, after two that showed a truncation to the new length was a no-op (the file only grows)
  were removed with it. Survivors: C# `Tag != 1` for `Tag == 3` is equivalent (the head returns
  only 1 or 3); the C# RIFF-size limit (file length - 8 under 2^32) is not tested, since it needs
  a file over 4 GiB. Python's is tested by lowering the limit. Both now check it before reading
  the chunks after `data`, so a tail over 2 GiB cannot reach C#'s int conversion first.
  Not built: appending to SigMF and `.npy` files.
  Python 21115 passed, 2 skipped; .NET 17148 passed; conformance 11564/11564 in both. Version
  2026.12.18.4.
- **.npy append** (ADR 0959): `append_npy(path, x)` / `AppendNpy(path, x)` (C# overloads for real
  and complex spans and `[,]` arrays) add items to a 1-D `.npy` file or rows to a 2-D C-order one
  with as many columns, in the file's own descr: `f8`, `f4`, `c16` or `c8`, either byte order.
  Binary32 rounds to nearest, ties to even, and overflows to infinity; a real `x` goes into a
  complex file with imaginary parts 0. The header is rewritten in place in NumPy's form for the
  new shape, padded to its old length: version and data stay where they are, and a header with
  no room is invalid. Every check and the encoding come before any write; the write is not atomic.
  Appending to a `write_npy` file gives the bytes of one write; Python's tests also compare with
  `numpy.save` of the joined array for all seven descrs. 38 new vectors (23 appends, 14 invalid, one read),
  each expected file built from the fixture's header length and struct-packed items, and a new
  fixture at the 2-D row limit that `read_npy_2d` reads; tests in both languages; mutants 24 of 24. Not built: appending
  to SigMF recordings and `.npz` members, to binary16, integer and 2-D Fortran-order files.
  Python 21184 passed, 2 skipped; .NET 17204 passed; conformance 11602/11602 in both. Version
  2026.12.21.0.
- **SigMF append** (ADR 0960): `append_sigmf(path, channels)` / `AppendSigmf<T>(path, signal)` and
  `AppendSigmf<T>(path, channels)` add samples to the end of a recording's data file in its own
  datatype, one signal per channel, interleaved frame by frame as `write_sigmf_channels` writes
  them. The recording must be one `read_sigmf_channels` reads (same checks and errors), so
  captures at two frequencies are rejected; each signal needs the recording's sample rate and
  center frequency exactly, the datatype's kind and one length. A `core:sha512` in `global` is
  rejected. The metadata file is not touched: the samples join the last capture, annotations
  keep their positions, and the signals' time origin, units, impedance and metadata are not
  compared. Every check and the encoding come before the data file is opened; the write is not
  atomic. Appending to a `write_sigmf_channels` recording gives the files of one write. 18
  vectors (7 appends, 11 invalid) with struct-packed expected bytes, and a new fixture
  `sha512_ri16` with its read vector; tests in both languages; mutants 18 of 18. Not built: a new
  capture, annotations or a sha512 update while appending, and `.npz` members.
  Python 21230 passed, 2 skipped; .NET 17247 passed; conformance 11621/11621 in both. Version
  2026.12.21.1.
- **SigMF append review fix** (ADR 0960): `append_sigmf` / `AppendSigmf` checked for
  `core:sha512` in the read signal's metadata, which also holds the keys of
  `signalforge:metadata`, so a recording with no hash but a user key of that name was refused.
  The check now reads `global` itself, as the ADR says. Found by a review of ADRs 0955 to 0960;
  regression tests in both languages; mutants 2 of 2.
  Python 21231 passed, 2 skipped; .NET 17248 passed; conformance 11621/11621 in both. Version
  2026.12.21.2.
- **C# encoded size past one array** (review of ADRs 0955 to 0960): `EncodeSamples`,
  `WriteSigmf*`, `AppendSigmf`, `WriteWav`, `AppendWav`, `WriteNpy`, `AppendNpy` and `WriteNpz`
  threw `OverflowException` when the encoded samples passed 2 GiB, so `AppendWav`'s documented
  4 GiB check could not be reached through new samples. One byte-count check now raises
  `ArgumentException` on the samples' parameter when they would take more than
  `Array.MaxLength` bytes. This is a C# limit, not a fix for it: Python writes them (see Not
  built). Test: `EncodeSamples` of 2^28 doubles and 2^27 complex values (2 GiB arrays, never
  read); the other call sites need over 1 GB of input to reach and are untested. Mutants 2 of 2.
  Python 21231 passed, 2 skipped; .NET 17249 passed; conformance 11621/11621 in both. Version
  2026.12.21.3.
- **SigMF capture range reads** ([ADR 0961](adr/0961-sigmf-capture-range-reads.md)):
  `read_sigmf_captures(path, *, start=0, count=None)` / `ReadSigmfCaptures<T>(path, start,
  count)` read samples `start` to `start + count` and give the captures in effect from `start` to
  the range's end, each cut to it (through the last capture when the range runs to the end); an
  empty range is one empty segment; time origins count from the file's start; the captures are
  checked whole. Also fixed: Python's `read_sigmf_captures` raised `ZeroDivisionError` on a zero
  sample rate, now `ValueError` (vector `read_sigmf_captures.zero_sample_rate`). 20 vectors and
  fixture `captures_range_ri8`, the expected cuts from an overlap rule written apart from the
  library's; tests in both languages. Mutants 18 of 21; the three survivors are equivalent (the
  last kept segment's annotations are already cut at the range's end, and a Python slice clips
  where C#'s range throws).
  Python 21265 passed, 2 skipped; .NET 17282 passed; conformance 11641/11641 in both. Version
  2026.12.21.4.
- **Class A density at a subnormal variance with a small weight** ([ADR 0962](adr/0962-class-a-subnormal-variance-small-weight.md),
  review of ADRs 0952 to 0954), in channel / Channel: `class_a_pdf` took a term in logs only
  where `wₘ/(π·sₘ)` overflowed, so at `P ≥ 1/2` with a large impulsive index (`w₀ = e^−A`
  small) a subnormal `s₀` went through `π·s₀` rounded in the subnormals: up to `4·10⁻⁴`
  relative off (`P = 1`, `A = 50`, `G = 10⁻³²⁰`: `6.13907·10²⁹⁷` for `6.13947·10²⁹⁷`), the same
  in both languages. Now a subnormal `sₘ` always takes the log form. The generator had the same
  test and now takes such a term in decimals. 2 vectors; mutants 2 of 2. The review found
  ADR 0952's step and ADRs 0953 and 0954 below `P = 1/2` sound (8000 random cases within
  `10⁻¹²`).
  Python 21267 passed, 2 skipped; .NET 17284 passed; conformance 11643/11643 in both. Version
  2026.12.21.5.
- **Review of ADR 0961** (SigMF capture range reads): 25,866 ranged reads of 400 random
  recordings (0 to 9 frames, 0 to 4 captures with empty and end-of-file ones, annotations past the
  end, five rates, four time origins) agreed between Python and C#, time origins bit for bit, and
  with an oracle written apart from both; no defects. The doc summaries of `read_sigmf_captures` /
  `ReadSigmfCaptures` now say a cut segment's time origin is at the range's start.
  Python 21267 passed, 2 skipped; .NET 17284 passed; conformance 11643/11643 in both. Version
  2026.12.21.6.
- **Smallest-of CFAR with a ratio's divisor past the doubles** ([ADR 0963](adr/0963-go-so-cfar-ratio-past-the-doubles.md),
  deep review of the CFAR detectors): Python's `so_cfar` raised `ValueError: math domain error`
  where a series ratio's divisor passed the doubles (pfa under about `1.1e-308`, one training
  cell on one side and three or more on the other), while C# returned thresholds; the log of a 0
  ratio is now −∞ in Python too. Vector `so_cfar.huge_multiplier_uneven`, expected from exact
  fractions. Mutant 0 of 1: the only one, a 0 ratio's log as 0, changes a part under `e^−700` of
  the other, equivalent. The review's other findings are under Not built.
  Python 21268 passed, 2 skipped; .NET 17285 passed; conformance 11644/11644 in both. Version
  2026.12.21.7.
- **CFAR threshold past the doubles without a warning** ([ADR 0964](adr/0964-cfar-infinite-threshold-without-a-warning.md),
  deep review of the CFAR detectors): Python's six CFAR detectors gave a threshold past the
  doubles as the documented +∞ but with `RuntimeWarning: overflow encountered in ldexp`, an error
  under the project's warnings filter (a test hid it with `np.errstate`); the `ldexp` now ignores
  overflow. Tests for all six; mutant 1 of 1.
  Python 21273 passed, 2 skipped; .NET 17285 passed; conformance 11644/11644 in both. Version
  2026.12.21.8.
- **CFAR at each window's own scale, compared exactly** ([ADR 0965](adr/0965-cfar-per-window-scale.md),
  deep review of the CFAR detectors): past `2^±200` the record was taken at the scale of its
  largest cell, so cells far below it were flushed: `ca_cfar([1e-300, 3e-300, 1e-300, 0, 0, 0,
  2**202], 0, 1, 0.5)` gave thresholds 0 and missed cell 1, and one appended cell could change
  another's subnormal detection. Now cell-averaging CFAR scales each window by its own largest
  cell, greatest-of and smallest-of each side (the means compared exactly), ordered-statistic
  CFAR not at all, and every detector compares the cell exactly with the threshold before it is
  rounded. In both languages, 1-D and 2-D. 9 vectors, expected from exact fractions; the CA
  generators now round `S` and `k·S` to 53 bits, not the subnormal grid. No existing vector
  changed. Mutants 20 of 20, one after adding `ca_cfar.huge_right_side` (a scale from the
  left side alone had survived).
  Python 21282 passed, 2 skipped; .NET 17294 passed; conformance 11653/11653 in both. Version
  2026.12.24.0.
- **PSK block phases scale each block** ([ADR 0966](adr/0966-sync-block-scale.md), deep review
  of the synchronization module): Python's `qpsk_block_phases`, `psk8_block_phases` and
  `psk16_block_phases` scaled the whole record by one power of two before cutting it into
  blocks, so a block far below another flushed: `[1e300, 1e-300·e^{0.3j}]` in blocks of one gave
  `[π/4, 0]` where C# gives `[π/4, 0.3 + π/4]`. Now each block scales itself, as in C#. 6 vectors
  from `atan2` and the unwrap rule; mutants 3 of 3 (each function's whole-record scale back).
  The review's other findings are under Not built.
  Python 21288 passed, 2 skipped; .NET 17300 passed; conformance 11659/11659 in both. Version
  2026.12.24.1.
- **Frequency offset at any symbol rate** ([ADR 0967](adr/0967-sync-symbol-rate.md), deep
  review of the synchronization module): `qpsk_frequency_offset` returned +∞ in both languages
  where `arg(S)·Rs` passed the doubles (at `Rs = 10³⁰⁸`, for `1.114·10³⁰⁷`); now it scales first
  there, with the same bits elsewhere. Python's `symbol_rate` now goes through `real()` in both
  frequency estimators: a string, `None`, `1j`, `10**400` or `True` is `invalid_argument`, and
  a float32 rate no longer gives a float32 result. 4 vectors, Python tests; mutants 5 of 5.
  Python 21302 passed, 2 skipped; .NET 17304 passed; conformance 11663/11663 in both. Version
  2026.12.24.2.
- **Least-squares taps past the doubles without a warning** ([ADR
  0968](adr/0968-dfe-taps-past-the-doubles.md), deep review of the synchronization module):
  Python's `dfe_least_squares` emitted `RuntimeWarning` from `np.ldexp` where a tap passed the
  doubles (an error under the warnings filter), where C# gave ±∞; now ignored, the part is ±∞.
  3 vectors by hand; the regression vectors failed before the fix (the only mutant).
  Python 21305 passed, 2 skipped; .NET 17307 passed; conformance 11666/11666 in both. Version
  2026.12.24.3.
- **RLS delta with its reciprocal past the doubles** ([ADR
  0969](adr/0969-rls-delta-reciprocal.md), deep review of the synchronization module):
  `rls_equalizer` and the RLS `dfe_equalizer` took `δ = 10⁻³²⁰`, whose `1/δ` is +∞, and gave NaN
  outputs, or blamed the samples; now `invalid_argument` naming `delta`, in both languages.
  2 vectors, a test in each language; mutants 4 of 4.
  Python 21308 passed, 2 skipped; .NET 17310 passed; conformance 11668/11668 in both. Version
  2026.12.24.4.
- **Timing offset's zero is +0.0** ([ADR 0970](adr/0970-timing-offset-positive-zero.md),
  deep review of the synchronization module): `timing_offset` gave `−0.0` in both languages
  where `arg(S)` is 0; now `+0.0`. C#'s `TimingRecovery.Errors` and `Equalization.Errors` XML
  docs now describe early-late's first error and CMA/MMA's blind error. A test in each language;
  mutants 2 of 2. That closes the synchronization review's findings.
  Python 21310 passed, 2 skipped; .NET 17312 passed; conformance 11668/11668 in both. Version
  2026.12.24.5.
- **MSK and OQPSK sums past the doubles** ([ADR
  0971](adr/0971-msk-oqpsk-sums-past-the-doubles.md), deep review of the modulation module):
  `msk_demodulate` and `oqpsk_demodulate` summed samples near the largest double past +inf before
  the negative terms, so C# decided wrong bits silently and Python raised `RuntimeWarning`; now a
  sum that passes the doubles is computed again over its samples times a power of two, in both
  languages. 2 vectors, Python tests; mutants 5 of 5.
  Python 21318 passed, 2 skipped; .NET 17314 passed; conformance 11670/11670 in both. Version
  2026.12.24.6.
- **Convolutional interleaver index past 64 bits** ([ADR
  0972](adr/0972-convolutional-interleaver-index-overflow.md), deep review of the waveforms and
  coding modules): `i·M·B` wrapped at `B = M = 2³¹ − 1`, so C# interleaved `[1, 2, 3, 4, 5]` to
  `[1, 0, 0, 1, 1]` silently and Python raised `IndexError` or `OverflowError` (even for `M = 0`);
  now exact for any `B` and `M`, both languages. 2 vectors, a Python test; mutants 6 of 6.
  Python 21321 passed, 2 skipped; .NET 17316 passed; conformance 11672/11672 in both. Version
  2026.12.24.7.
- **Soft Viterbi costs past the doubles** ([ADR
  0973](adr/0973-soft-viterbi-costs-past-the-doubles.md), deep review of the waveforms and coding
  modules): `viterbi_decode_soft` with LLRs near the largest double tied two paths at +inf and
  decided wrong (C# silently, Python with `RuntimeWarning`); now LLRs whose costs could pass the
  doubles are scaled by a power of two first, both languages. 2 vectors, a Python test; mutants
  4 of 4.
  Python 21323 passed, 2 skipped; .NET 17318 passed; conformance 11674/11674 in both. Version
  2026.12.24.8.
- **OFDM blocks past the doubles** ([ADR 0974](adr/0974-ofdm-blocks-past-the-doubles.md), deep
  review of the modulation module): `ofdm_modulate` and `ofdm_demodulate` gave NaN (C#) or
  `RuntimeWarning` (Python) where a block's DFT sum passed the doubles but the result did not
  (`[1e308, 1e308, 0, 0]`); now such a block is transformed at a power-of-two scale, and a result
  past the doubles is `invalid_argument`, both languages. 4 vectors, a Python test; mutants 6 of 6.
  Python 21328 passed, 2 skipped; .NET 17322 passed; conformance 11678/11678 in both. Version
  2026.12.24.9.
- **The analytic signal's real part is the input** ([ADR 0975](adr/0975-analytic-signal-real-part-exact.md),
  deep review of the modulation module): C# `AnalyticSignal` and `SsbModulate` gave `+∞` in the
  real part for `[M, M, M, −M]` at the largest double; now `Re z = x` exactly, both languages.
  Both conformance runners accepted any result where a complex expected value's magnitude passed
  the doubles (`rel·∞`); now such values are compared part by part. 2 vectors, a selftest case, a
  Python test made exact; mutants 4 of 4.
  Python 21331 passed, 2 skipped; .NET 17325 passed; conformance 11680/11680 in both. Version
  2026.12.25.0.
- **No symbols, nothing per symbol** ([ADR 0976](adr/0976-empty-input-at-a-huge-samples-per-symbol.md),
  deep review of the modulation module): with no input and a huge `samples_per_symbol`, C#
  `FskDemodNoncoherent` threw `OverflowException` or `IndexOutOfRangeException`, and Python
  `fsk_modulate`, `msk_modulate`, `fsk_demod_noncoherent` and `msk_demodulate` allocated
  gigabytes before returning nothing; now an empty input gives an empty result once the
  arguments are checked, both languages. 5 vectors, a Python test; mutants 4 of 4.
  Python 21337 passed, 2 skipped; .NET 17330 passed; conformance 11685/11685 in both. Version
  2026.12.25.1.
- **Multitone sums past the doubles** ([ADR 0977](adr/0977-multitone-sums-past-the-doubles.md),
  deep review of the waveforms module): `multitone` gave `+∞` (C# silently, Python with
  `RuntimeWarning`) where a sum in order passed the doubles but the whole sum did not (`M`,
  `M/2`, `−M`); now such samples are summed again at a power-of-two scale, and a sum past the
  doubles is `invalid_argument`, both languages, complex and real. 4 vectors; mutants 6 of 6.
  Python 21341 passed, 2 skipped; .NET 17334 passed; conformance 11689/11689 in both. Version
  2026.12.25.2.
- **Scalar arguments are real numbers** ([ADR 0978](adr/0978-scalar-arguments-are-real-numbers.md),
  deep review of the waveforms module): Python `tone`, `multitone`, `frequency_offset`,
  `frequency_drift`, `phase_noise`, `fft_frequencies`, `vrms_to_dbm`, `dbm_to_vrms`, `awgn`'s
  `signal_power` and `Signal` compared the raw argument, so `True` was a sample rate of 1, a
  string raised `TypeError` and `10**400` `OverflowError` (or was stored by `Signal`); `Signal`
  did not check `center_frequency` or `time_origin`. Now each goes through `real`, refusing such
  values with `ValueError`; `Signal` stores floats. Python only; mutants 7 of 7.
  Python 21495 passed, 2 skipped; .NET 17334 passed; conformance 11689/11689 in both. Version
  2026.12.25.3.
- **Float32 arguments compute in double** ([ADR 0979](adr/0979-float32-arguments-compute-in-double.md),
  deep review of the waveforms module): Python `dpw_sawtooth`, `polyblep_sawtooth`,
  `polyblep_square`, `polyblep_pwm`, `polyblep_triangle`, `blit` and `hard_sync_sawtooth` used the
  raw `sample_rate`, `phase` or `sync_frequency` after checking it, so an `np.float32` argument
  computed in float32 (NEP 50) and `blit` could pick too few harmonics past `fs/(2f) = 2^24`;
  now they use the checked double. Python only; mutants 8 of 8.
  Python 21513 passed, 2 skipped; .NET 17334 passed; conformance 11689/11689 in both. Version
  2026.12.25.4.
- **Complex tones are formed part by part** ([ADR 0980](adr/0980-complex-tones-part-by-part.md),
  deep review of the waveforms module): Python complex `tone`, `chirp` and `multitone` computed
  `A·exp(jθ)` with complex products and gave `+0` where C#'s `(A cos θ, A sin θ)` gives an
  imaginary `−0` (a negative amplitude at 0 Hz); now part by part, as in C#. Python only;
  mutants 3 of 3.
  Python 21516 passed, 2 skipped; .NET 17334 passed; conformance 11689/11689 in both. Version
  2026.12.25.5.
- **Newman phases grouping** ([ADR 0981](adr/0981-newman-phases-grouping.md), deep review of the
  waveforms module): Python `newman_phases` computed `(π·k)·k/K` and C# `π·(k·k)/K`, 1 ulp apart
  for most counts above 11; now both `π·(k·k)/K`, as the conventions state. An exact vector;
  mutants 2 of 2.
  Python 21517 passed, 2 skipped; .NET 17335 passed; conformance 11690/11690 in both. Version
  2026.12.25.6.
- **Empty block interleave** ([ADR 0982](adr/0982-empty-block-interleave.md), deep review of
  the coding module): Python `block_interleave` and `block_deinterleave` refused an empty input
  when a block of `rows·columns` passed NumPy's array size limit; now no values give no values,
  as in C#. 2 vectors; mutants 2 of 2.
  Python 21519 passed, 2 skipped; .NET 17337 passed; conformance 11692/11692 in both. Version
  2026.12.25.7.
- **Waveforms docs brought up to date** (deep review of the waveforms module): the conventions'
  hard-synced sawtooth gave the master phase as `frac(sync_frequency·(n/fs))`, where both
  languages use the exact remainder `fmod(sync_frequency, fs)/fs` (ADR 0668); the C# `Waveforms`
  summary, the Python module docstring and the architecture table left out the oscillators and
  envelopes. Docs only.
  Python 21519 passed, 2 skipped; .NET 17337 passed; conformance 11692/11692 in both. Version
  2026.12.25.8.
- **Flags are bools** ([ADR 0983](adr/0983-flags-are-bools.md), deep review of the waveforms and
  coding modules): Python's 41 flag parameters in 38 public functions (`complex`, `shifted`,
  `terminate`, `center`, `forward_backward` …) took any value by its truth, so `complex="no"`
  was true; now each takes only a `bool` or NumPy bool, checked first, as C#'s `bool`. Python
  only; mutants 5 of 5.
  Python 21890 passed, 2 skipped; .NET 17337 passed; conformance 11692/11692 in both. Version
  2026.12.25.9.
- **Bits are integers** ([ADR 0984](adr/0984-bits-are-integers.md), deep review of the
  modulation module): Python's four bit checks (`_bits` for the mappers, modulators, coding and
  bit channels; `bit_errors`; `lempel_ziv_complexity`; the puncture `pattern`) took a float,
  complex or object `1.0` as bit 1, where the conventions and C#'s `byte` have integers; now
  one `bit_values` check takes only integers and bools, and no values of any dtype. Python
  only; mutants 9 of 9.
  Python 21971 passed, 2 skipped; .NET 17337 passed; conformance 11692/11692 in both. Version
  2026.12.25.10.
- **Modulation check order** ([ADR 0985](adr/0985-modulation-check-order.md), deep review of
  the modulation module): with two bad arguments, the soft demappers, `am/fm/pm_modulate`, the
  bit mappers and `fsk_modulate` named a different one in each language; now scalars come
  before samples (Python moved) and a bit's value before the count (C# moved), so both name the
  same. Mutants 5 of 5.
  Python 21982 passed, 2 skipped; .NET 17348 passed; conformance 11692/11692 in both. Version
  2026.12.25.11.
- **OFDM takes object arrays** ([ADR 0986](adr/0986-ofdm-takes-object-arrays.md), deep review
  of the modulation module): Python OFDM refused an object array of numbers and took an empty
  bool or string array, unlike every other sample input; now it uses the same `sample_values`
  check. The conventions' soft demapping list now names `psk16_demap_llr`. That closes the
  modulation review's findings. Python only; mutants 2 of 2.
  Python 21983 passed, 2 skipped; .NET 17348 passed; conformance 11692/11692 in both. Version
  2026.12.25.12.
- **Channel scalars are real numbers** ([ADR 0987](adr/0987-channel-scalars-are-real-numbers.md),
  deep review of the channel module): Python's channel scalars (`awgn`'s `es_n0_db`, the offsets,
  phases and drift rate of `frequency_offset` and `frequency_drift`, `phase_noise`'s linewidth,
  the I/Q imbalance gain and phase) were checked with `math.isfinite` alone, so a bool was taken,
  a string or a huge int raised `TypeError` or `OverflowError`, and a `float32` computed in
  single precision; `dc_offset` took a string or bool offset and added float32 samples in single
  precision. Now each goes through `real`, and `dc_offset` through a new `complex_value`, adding
  in double. Python only; mutants 9 of 9.
  Python 22114 passed, 2 skipped; .NET 17348 passed; conformance 11692/11692 in both. Version
  2026.12.25.13.
- **Channel seeds checked where Python checks them**
  ([ADR 0988](adr/0988-channel-seeds-checked-where-python-checks-them.md), deep review of the
  channel module): C#'s int-seed overloads of eight channels (`Awgn`, `PhaseNoise`, the fading
  models, `ClassANoise`, `ClockJitter`) checked the seed before every other argument; Python
  checks it after the arguments the first draw needs. Now C# passes the seed down unchecked and
  checks it at the same point. C# only; mutants 9 of 9.
  Python 22115 passed, 2 skipped; .NET 17349 passed; conformance 11692/11692 in both. Version
  2026.12.25.14.
- **Amplifier check order** ([ADR 0989](adr/0989-amplifier-check-order.md), deep review of the
  channel module): Python's Saleh, Rapp and Ghorbani amplifiers checked every parameter for
  finiteness, then the ranges; C#'s Saleh and Ghorbani checked each in full but out of parameter
  order. Now both check each parameter in full, in the order of the parameters, and each Python
  message names one parameter. Mutants 10 of 10.
  Python 22116 passed, 2 skipped; .NET 17350 passed; conformance 11692/11692 in both. Version
  2026.12.25.15.
- **Channel check order** ([ADR 0990](adr/0990-channel-check-order.md), deep review of the channel
  module): C#'s `Multipath` checked each path's delay and gain together, where Python checks
  every delay first; Python's `clock_drift` and `memory_polynomial_fit` read both scalars before
  checking either range. Now both languages check in the same order, and each Python message
  names one argument. Mutants 4 of 4.
  Python 22117 passed, 2 skipped; .NET 17351 passed; conformance 11692/11692 in both. Version
  2026.12.25.16.
- **Channel docs brought up to date** (deep review of the channel module): the Python module
  docstring said only "AWGN at a given Es/N0, frequency offset", the C# class summary listed
  nothing, and the architecture table's Channel row still ended "later continuous fading"; now
  all three list the noise models, bit channels, drift, fading, delay, clock and amplifier
  models, and the row links the ADRs since 0930. Docs only.
  Python 22117 passed, 2 skipped; .NET 17351 passed; conformance 11692/11692 in both. Version
  2026.12.25.17.
- **Image rejection without cancellation** ([ADR
  0991](adr/0991-image-rejection-without-cancellation.md), deep review of the channel module):
  `iq_image_rejection_db` cancelled in both languages, (0 dB, 1e-9) giving `inf` for about
  186.02 dB, gains of 3100 dB NaN, and the float π a Python "math domain error".
  Now both write the ratio as sums of squares in `h = min(g, 1/g)` and `φ/2`, as scaled norms,
  with `log1p` near 0 dB; seven analytical vectors. Mutants 6 of 6.
  Python 22124 passed, 2 skipped; .NET 17358 passed; conformance 11699/11699 in both. Version
  2026.12.26.0.
- **Saleh past the squares** ([ADR 0992](adr/0992-saleh-past-the-squares.md), deep review of
  the channel module): `saleh_amplifier` squared `|x|`, so past `r ≈ 1.3e154` its output was
  NaN in both languages (`r = 1e155` with `(2, 1, 1, 1)` for about `2e-155·e^{j}`), a product
  `β·r²` past the doubles zeroed the phase, and `βa = 0` gave NaN. Now the products are
  `(β·r)·r`, and where they overflow the gain and phase come from `αa/(βa·r)` and
  `αφ/(r⁻² + βφ)`, from `|x/2|`; eight vectors. Mutants 14 of 14.
  Python 22132 passed, 2 skipped; .NET 17366 passed; conformance 11707/11707 in both. Version
  2026.12.26.1.
- **Phase noise steps past the doubles** ([ADR
  0993](adr/0993-phase-noise-steps-past-the-doubles.md), deep review of the channel module):
  `phase_noise` with a linewidth of 1 Hz at a sample rate of 5e-324 gave `[1, NaN, NaN]` in both
  languages, its step `σ` past the doubles. Now a `σ` that is not finite is an error, checked
  before the seed. Mutants 2 of 2.
  Python 22133 passed, 2 skipped; .NET 17367 passed; conformance 11708/11708 in both. Version
  2026.12.26.2.
- **EVM error and reference at their own scales** ([ADR
  0994](adr/0994-evm-error-and-reference-at-their-own-scales.md), deep review of the metrics
  module): `evm` scaled both records by one power of 2, so an error far below the signal lost
  precision or gave rms 0 and `−∞` dB, and a reference far below the measured symbols gave `inf`
  or was refused. Now the error and the reference are each scaled to their own largest part and
  the power of 2 put back exactly; seven vectors from exact rationals. Mutants 13 of 13.
  Python 22140 passed, 2 skipped; .NET 17374 passed; conformance 11715/11715 in both. Version
  2026.12.26.3.
- **Rayleigh BER past the doubles** ([ADR 0995](adr/0995-rayleigh-ber-past-the-doubles.md), deep
  review of the metrics module): `qpsk_ber_rayleigh_theory` gave 0 from about 3077 dB, where the
  value is a subnormal near `1/(4γ)`: its denominator's product overflowed, and above 3080 dB `γ`
  did. Now the factors are divided in turn, and where `γ` overflows `Pb = ¼·10^(−dB/10)`; six
  vectors from 60-digit decimals. Mutants 4 of 4.
  Python 22146 passed, 2 skipped; .NET 17380 passed; conformance 11721/11721 in both. Version
  2026.12.26.4.
- **`eb_n0_db` is a real number** ([ADR 0996](adr/0996-eb-n0-db-is-a-real-number.md), deep
  review of the metrics module): Python's theory functions computed an `np.float32` Eb/N0 in single
  precision (7th digit, and 0 for Rayleigh at 390 dB), took `True`, and raised `OverflowError` or
  `TypeError` for a huge int or a string. Now `eb_n0_db` follows the scalar rule of ADR 0987,
  infinities allowed. Python only; mutants 6 of 6.
  Python 22374 passed, 2 skipped; .NET 17380 passed; conformance 11721/11721 in both. Version
  2026.12.26.5.
- **Pawula's tail past the doubles** ([ADR 0997](adr/0997-pawula-tail-past-the-doubles.md), deep
  review of the metrics module): from about 3005 to 3077 dB Python's `psk8_*_theory` and
  `psk16_*_theory` raised NumPy's overflow `RuntimeWarning`, an error where warnings are errors;
  the value, 0, was right, and C# was silent. Now the overflow is not warned about, as in C#;
  twelve vectors, expected 0 by the bound `exp(−Es/N0 sin²(π/M))`, failed first under pytest.
  Python 22386 passed, 2 skipped; .NET 17392 passed; conformance 11733/11733 in both. Version
  2026.12.26.6.
- **dBm conversions past the doubles** ([ADR 0998](adr/0998-dbm-past-the-doubles.md), deep
  review of the units module): in both languages `vrms_to_dbm(1e200)` gave `+inf` for 4013 dB,
  `w_to_dbm(1e306)` `+inf` for 3090 dB, `dbm_to_w(3100)` `+inf` for 1e307 and
  `dbm_to_vrms(-3300)` 0 for 2.236e-166, their intermediate products past the doubles. Each now
  keeps its direct form where the intermediate is a normal double and takes a route through logs
  or split powers elsewhere. Eighteen vectors from 40-digit decimals; mutants 13 of 13.
  Python 22404 passed, 2 skipped; .NET 17410 passed; conformance 11751/11751 in both. Version
  2026.12.26.7.
- **Mel and ERB at subnormal values** ([ADR 0999](adr/0999-mel-and-erb-at-subnormals.md), deep
  review of the units module): in both languages `hz_to_mel(1e-321)` gave 0 for 1.606e-321,
  `mel_to_hz(1e-320)` was 11% high, and `erb_rate_to_hz(1e-320)` 50 steps off, the first
  quotient rounded among the subnormals, against ADR 0831. Now a value below `2^-1000` is scaled
  by `2^600` first and the result back, exactly but for one rounding. Twelve vectors from
  700-digit decimals; mutants 13 of 13.
  Python 22416 passed, 2 skipped; .NET 17422 passed; conformance 11763/11763 in both. Version
  2026.12.26.8.
- **ERB-spaced frequencies stay in order** ([ADR 1000](adr/1000-erb-space-stays-in-order.md),
  deep review of the units module): with `min` and `max` a few steps of the doubles apart, the
  round trip through the ERB rate put an inner point below the one before it or above `max`, and
  the languages differed (`erb_space(0.019835196831098273, 0.019835196831098294, 11)`). Now each
  inner point is clamped to at most `max`, then to at least the one before. Results are unchanged
  where the points were already in order. Tests on 2000 random close ranges in both languages,
  and one vector; mutants 7 of 7.
  Python 22421 passed, 2 skipped; .NET 17427 passed; conformance 11764/11764 in both. Version
  2026.12.27.0.
- **Units check their arguments in turn** ([ADR 1001](adr/1001-units-check-order.md), deep
  review of the units module): C# `ErbSpace` and `OctaveBands` named `maxFrequency` for a bad
  `minFrequency`. Python read the max (refusing a NaN there) before it checked the min's sign.
  C# mel checked the value before the scale, while Python checks the scale first. Now min is
  checked in full, then max, each error names its own argument, and the scale comes first in
  both languages. Check-order tests with ten calls; mutants 10 of 10.
  Python 22422 passed, 2 skipped; .NET 17428 passed; conformance 11764/11764 in both. Version
  2026.12.27.1.
- **The units conversions take arrays of real numbers**
  ([ADR 1002](adr/1002-units-take-arrays-of-real-numbers.md), deep review of the units module,
  Python only): the sixteen conversions read their arrays with `np.asarray(x, float64)`. That
  took bools, digit strings and datetime64 values, raised `TypeError` or `OverflowError` for
  complex values and huge ints, and turned `None` into NaN. Now they use `reals`, as ADR 0621
  says. Eleven kinds of bad input through all sixteen (151 of the 176 refusals failed before);
  mutants 7 of 7.
  Python 22614 passed, 2 skipped; .NET 17428 passed; conformance 11764/11764 in both. Version
  2026.12.27.2.
- **Units review, last items** (deep review of the units module): the conventions' list of ADR
  0987 scalars now names the `min_frequency` and `max_frequency` of `erb_space` and
  `octave_bands`. These already went through `real`, so the change pins existing behaviour, and
  `test_scalar_arguments.py` now covers all four. The Bark finding is a limitation, not fixed:
  from about 1.4e19 Hz `hz_to_bark` gives one of its last two doubles, mostly the top one, which
  `bark_to_hz` refuses. No inverse can recover a frequency there, and the conventions now say
  so. This closes the units review's findings.
  Python 22654 passed, 2 skipped; .NET 17428 passed; conformance 11764/11764 in both. Version
  2026.12.27.3.
- **DQPSK theory past the doubles** ([ADR 1003](adr/1003-dqpsk-theory-past-the-doubles.md),
  deep review of the metrics module, Python only): from about 3077 dB `dqpsk_ber_theory`
  raised NumPy's overflow warning, an error under warnings-as-errors, where its value is 0, as
  C# gives. Now the product runs with overflow ignored. Three vectors from 3077.5 to 3082.5 dB
  (all three failed before); mutants 3 of 3.
  Python 22657 passed, 2 skipped; .NET 17431 passed; conformance 11767/11767 in both. Version
  2026.12.27.4.
- **The raised cosine near its singular point**
  ([ADR 1004](adr/1004-raised-cosine-near-its-singular-point.md), deep review of the link
  module): the matched-filter bound's raised cosine tested `|t| == 1/(2β)` for its 0/0 point.
  At `rolloff = 0.6666666666666667` with paths 3/4 symbol apart, `1/(2β)` rounds while
  `1 − (2βt)²` is exactly 0, so Python raised `ZeroDivisionError` and C# gave a theory of ½. Now,
  with `e = 1 − 2β|t|`, it takes `sin(πe/2)/(e·(2 − e))` where `|e| < 1/8` (`π/4` at 0), with
  no cancellation. Two tests by hand in each language, not vectors since the bound needs noise
  (the first failed in both before); mutants 10 of 10.
  Python 22659 passed, 2 skipped; .NET 17433 passed; conformance 11767/11767 in both. Version
  2026.12.27.5.
- **A clock offset past the frame** ([ADR 1005](adr/1005-link-clock-offset-past-the-frame.md),
  deep review of the link module): at `clock_offset_ppm = 1e5`, which the config allows, a
  frame of 1000 symbols left the receiver 928, and the frame search ran over nothing: Python
  failed in `argmax` of an empty sequence, C# with an unnamed `ArgumentOutOfRangeException`. Now
  fewer than `num_symbols` symbols at the receiver is an invalid config, named in both
  languages. The C# runner maps `clock_offset_ppm` and `equalizer_taps`. Two vectors, with and
  without the equalizer, and tests of the message and C# parameter name (which failed before) and of the boundary at
  20207 ppm; mutants 6 of 6.
  Python 22664 passed, 2 skipped; .NET 17438 passed; conformance 11769/11769 in both. Version
  2026.12.27.6.
- **The link checks its config field by field** ([ADR 1006](adr/1006-link-check-order.md),
  deep review of the link module): each language checked the fields in its own order, so with
  two bad fields the error could name a different one in each (seven pairs found); `rolloff`,
  `span_symbols` and `prbs_order` were checked only by `rrc_taps` and `prbs`, under the names
  `beta` and `order`; several C# messages named no field; and Python raised `TypeError` for a
  scalar where a list goes. Now both languages check each field in full in declared order, then
  the rules across fields, then what the run finds, and every message starts with the field's
  name (C# `ParamName` `config`). The same tables in both languages: each of 30 bad fields,
  all 435 pairs, 17 rules across fields against every bad field, unpaired and empty lists;
  155 Python and 346 C# of them failed before. Mutants 13 of 13 (the pairing rule's length test
  took new tests). Still open: three run-time errors with a helper's name.
  Python 23161 passed, 2 skipped; .NET 17922 passed; conformance 11769/11769 in both. Version
  2026.12.27.7.
- **The link names what its channel cannot hold** ([ADR 1007](adr/1007-link-names-what-the-channel-cannot-hold.md),
  deep review of the link module, the item ADR 1006 left open): a sample rate past the doubles,
  a phase-noise step past them and a noise variance that overflows were refused by
  `frequency_offset`, `phase_noise` and `awgn` under their own parameter names. Now the link
  checks each first with the helper's arithmetic and names `symbol_rate`,
  `phase_noise_linewidth_hz` or `eb_n0_db` (C# `ParamName` `config`). Each in each of the three
  chains: 9 tests in each language, all failed before; mutants 7 of 7.
  Python 23173 passed, 2 skipped; .NET 17934 passed; conformance 11769/11769 in both. Version
  2026.12.27.8.
- **Link config vectors** (deep review of the link module): only the original QPSK fields had
  vectors, and the C# runner read only those. Now it reads every field, and `link_config.json`
  has 59 configs that break a field, a rule across fields or what the run finds (each fails in
  Python with the stated reason), plus 5 noiseless FSK and OFDM runs with values from the
  conventions. Mutants on the runner's reading 7 of 8; the eighth set `pilot_interval` to 1,
  which itself fails (next item). The cross-language compare of conformance reports now skips
  an exact recovery's EVM `rms_db` and `peak_index` (both rounding, as the link compare already
  did; one shared rule, two mutants killed). The conventions no longer say a rule's message
  starts with a field name: it names the fields it relates.
  Python 23238 passed, 2 skipped; .NET 17998 passed; conformance 11833/11833 in both. Version
  2026.12.27.9.
- **The link's pilot interval is at least 2** ([ADR 1008](adr/1008-link-pilot-interval-at-least-2.md),
  deep review of the link module): at `pilot_interval = 1` every data symbol is a pilot and
  nothing is left to compare, so both languages failed inside `bit_errors` under its own name;
  `K = 1` never ran, and from 2 at least one data symbol remains. Now it is a field check in both
  languages; one test each (failed before) and the vector `qpsk_link_config.pilot_1`; mutants 2 of 2.
  Python 23240 passed, 2 skipped; .NET 18000 passed; conformance 11834/11834 in both. Version
  2026.12.27.10.
- **Metrics vectors for the edges** (deep review of the metrics module, its last open item):
  `bit_errors.empty` (no bits: 0 errors, 0 compared, rate NaN) and `fsk_ser_theory` at `+inf`
  for each order (0, every term `exp(−k·Es/(k+1))` is 0), by hand; both languages already
  passed them. The conventions now define `bit_errors`, which they had only used.
  Python 23245 passed, 2 skipped; .NET 18005 passed; conformance 11839/11839 in both. Version
  2026.12.27.11.
- **Image rejection at a subnormal phase** ([ADR 1009](adr/1009-image-rejection-at-a-subnormal-phase.md),
  the item ADR 0991 left open): at 0 dB the value rests on `sin(φ/2)`, and for a subnormal `φ`
  with an odd last bit `φ/2` rounds, to 0 at 5e-324, so both languages gave `+inf` where it is
  about 6472 dB, and 2.5 dB too little at three times that; now below `|φ|` 1e-300 the part is
  `√h·φ`, the same to the bit; six phases tested in each language (four failed before), two
  analytical vectors; mutants 4 of 4.
  Python 23253 passed, 2 skipped; .NET 18013 passed; conformance 11841/11841 in both. Version
  2026.12.27.12.
- **The FFT at a power-of-2 scale** ([ADR 1010](adr/1010-fft-at-a-power-of-2-scale.md), deep
  review of the spectral module):
  - C#'s Bluestein FFT summed about 4n² times the input, so `fft([1.5e308, 0, 0])` was NaN
    where every bin is 1.5e308, and `wigner_ville` inherited it.
  - Both inverses summed before the 1/N (`ifft([1e308]*3)` overflowed where it is an impulse).
  - Now `fft`, `ifft` and the Wigner rows scale each row to a largest part in [1, 2), take the
    1/N there, and put the power of 2 back, the same to the bit wherever nothing overflowed.
  - Tests in each language (failed before), six vectors by hand; mutants 5 of 5.

  The review's other findings are open items.
  Python 23266 passed, 2 skipped; .NET 18026 passed; conformance 11847/11847 in both. Version
  2026.12.27.13.
- **Exact twiddles at quarter turns** ([ADR 1011](adr/1011-exact-twiddles-at-quarter-turns.md),
  deep review of the spectral module): C# took each twiddle as `SinCos` of the angle as given,
  inexact at multiples of π/2. So `fft([1, j, −1, −j])` had parts of 1.2e-16 where NumPy's are
  exact, and `welch_psd` of it at 1e300 found `inf` at a bin that is 0. Now the angle is reduced
  by symmetry to [0, π/4], exact at quarter turns and `√(1/2)` in both parts at the odd eighth
  turns. A test in each language (C# failed before) and vectors `fft.quarter_turns` and
  `fft.eighth_turns` with no tolerance. Mutants 2 of 5: the survivors change only a rounding
  on this runtime (ADR). Bluestein lengths stay open.
  Python 23269 passed, 2 skipped; .NET 18029 passed; conformance 11849/11849 in both. Version
  2026.12.27.14.
- **Lomb-Scargle of equal values** ([ADR 1012](adr/1012-lomb-scargle-of-equal-values.md), deep
  review of the spectral module): the generalized form's centered sums leave a residual of 1e-16
  for equal values. With uncertainties, the standard form then gave noise like 1e-15 where it
  should raise. The power form at 4e300 rescaled the residual to `inf` where the power is 0.
  Multiterm's weighted power left residuals too. Now in both forms, equal values raise in the
  standard normalization and give exactly 0 in the power one. Tests in each language (failed
  before), four vectors; mutants 6 of 6.
  Python 23285 passed, 2 skipped; .NET 18037 passed; conformance 11853/11853 in both. Version
  2026.12.27.15.
- **A mixed-radix FFT in C#** ([ADR 1013](adr/1013-mixed-radix-fft.md), deep review of the
  spectral module): C# used Bluestein for every length that is not a power of 2, and its
  residuals of 1e-16 changed results where NumPy's bins are 0. `coherence` at `nperseg = 3`
  gave 0.9999999999999998 for NaN. Now the smallest prime factor is split off, with butterflies
  on exact conjugate roots, and Bluestein only above 64. Twiddles are correctly rounded at π/5,
  π/6 and π/10, and constants cancel exactly at lengths 3 to 30 of 2, 3 and 5, as in NumPy.
  Tests in each language (C# failed before). In the review's fuzz, C# `fft` mismatches went
  from 12 to 0. Mutants 6 of 8: the survivors are the π/4 and π/5 entries, which this runtime
  already rounds correctly.
  Python 23293 passed, 2 skipped; .NET 18045 passed; conformance 11853/11853 in both. Version
  2026.12.27.16.

## Not built

- **Spectral review findings, open** (deep review of the spectral module), worst first:
  - Non-finite samples give different NaN and inf patterns: `ifft` of a spectrum with one NaN or
    inf, and `welch_psd` with one inf, where Python finds inf at DC and C# NaN. Found by
    rerunning the review's fuzzed inputs after ADR 1013.
  - Check order differs with two bad arguments:
    - the Lomb-Scargle family (Python checks `frequencies` before the lengths of `times` and
      `values`);
    - `lomb_scargle_false_alarm(_level)`, `_baluev`, `_bootstrap` and `lomb_scargle_frequencies`;
    - `acpr_rrc`, `acpr` and `channel_power`.
  - C# `ParamName`s that are not argument names:
    - `f` for `frequencies` (`acpr` and related);
    - `x` in `blackman_tukey_psd`;
    - `a` in `ar_psd`.

    `mel_filterbank` with a non-finite `min_frequency` names `maxFrequency`, and `channel_power`
    with a NaN `high` names `low`.
  - The other Python transforms call `np.fft` without the ADR 1010 scale.

- **Channel review findings, open** (deep review of the channel module), worst first:
  - Minor: `clock_drift` differs by a few ulps between languages (vectors need a tolerance);
    non-finite samples through `fractional_delay` and `multipath` give different NaN and inf
    patterns.

- **`Signal` takes a non-finite `center_frequency` or `time_origin`** in both languages (ADR
  0978 kept them matching); requiring finite values is a change to both.

- **CFAR detections at a 1-ulp tie differ between languages**: `math.expm1` and C#'s `ExpM1`
  differ in the last bit for about a quarter of multipliers, so a cell within 1 ulp of its
  threshold can be detected in one language and not the other (testing.md allows the threshold
  difference).

- C# writes and appends of more than `Array.MaxLength` (about 2 GiB) encoded bytes in one call:
  `ArgumentException`, where Python writes them; the C# range reads of ADRs 0955 to 0957 stop at
  one array too, with an overflow error as documented. Streaming the encoding in pieces would
  lift both.

- Wavelet denoising: an exact haar tie that lands in the subnormals rounds toward 0, not half to
  even (`[0, 4.68·10⁻³²¹]`, hard, threshold `BIG`: 473 units of `2^−1074` for 473.5), from three
  roundings through `1/√2`; no vector has such a pair (review of ADR 0747, ADR 0749).
- Whittaker–Eilers trend and score orders above 10 (ADRs 0739, 0755):
  the trend's error at `λ = 10¹²`, `n = 120`, weighted, is `2.4·10⁻⁸` at order 10 and
  `5.9·10⁻⁷` at 12, and the `λ ≤ 1` path reaches `1.6·10⁻⁷` at order 20.
- Whittaker–Eilers and Hodrick–Prescott accuracy at large `λ` (ADR 0731): smaller since the
  seminormal solve, but the error still grows with `λ`, `n` and the order: `3.4·10⁻¹²` of scale
  at `n = 2000`, `λ = 10¹²`, order 2, and `2.3·10⁻¹⁰` at order 6, `n = 120`.
- Python CFAR multiplier cost: each distinct pair of side lengths (`go_cfar`, `so_cfar`) or
  training count (`os_cfar`, `os_cfar_2d`) costs a bisection of about 57 steps over `O(train)`
  terms added in order, so Python takes 4 s for `go_cfar` and `so_cfar` at train 200 on 2000
  cells and 470 s for `os_cfar_2d` at train (1, 1000), where about 2000 edge counts each need
  one. A NumPy version of the GO/SO terms was 2.6 times faster at train 200 and slower at 50,
  and would make Python's result rest on NumPy's vectorized `log`; not done (2026-12-03).
- LOWESS degree 2 whose curvature rests on a close cluster far from the sample
  (ADR 0737's limitation): a triple `6·10⁻¹⁵` apart, `0.23` from the sample, has an exact fit of
  `2·10²⁷` that the double fit misses by order 1, though a position's ulp moves it 1%. Rows
  centred on the cluster would be needed; the fit is a wild extrapolation (review of ADRs
  0733–0735, 2026-12-07).
- LOWESS speed: caching offsets and weights across passes (`2kn` doubles) and a
  cheaper stable solve (square-root-free rotations) are not tried; C# is 2.5 to 6 times the old
  weighted sums (reviews of ADRs 0724–0727 and 0733–0735).
- Eberhardt's index (ADR 0620): the form in Eberhardt (1967) and Hines and Hines (1979) is
  unconfirmed (`n` against `n − 1` variance); neither paper has been read.
- `chirp` far past `fs`: its phase is not periodic in either end frequency alone, so it
  is not reduced by the exact remainder; wrong or NaN once `ν·n` loses its fraction (ADR 0668).

Everything else in the brief: IIR designs beyond Butterworth, Chebyshev I/II, elliptic, Bessel and all-pass sections (all-pass design to a delay target), FIR design beyond windowed sinc, equiripple, least squares and frequency sampling, spectral estimators beyond Welch, the spectrogram
and Lomb-Scargle (multiband form), the rest of modulation (PSK/QAM
beyond QPSK, 8-PSK, 16-PSK, 16-QAM, 64-QAM and 256-QAM, FSK beyond 2-, 4-, 8- and 16-FSK in the link with noncoherent detection and fixed timing (FSK timing tracking, coherent detection beyond MSK, M-ary GFSK, coherent GMSK detection), OFDM beyond the link's prefix timing, preamble estimate, common-phase and window-offset tracking (pilots, tracking time-varying channels), analog beyond AM with carrier, FM, PM and single-sideband AM at baseband (carrier recovery for SSB; stereo FM without RDS)), impairments beyond AWGN, frequency offset, IQ imbalance, DC offset, Wiener phase noise and static multipath, linear frequency drift, fractional delay, block fading, sum-of-sinusoids Doppler fading, Rayleigh and Rician, time-varying and Doppler multipath (no named profiles), Middleton Class A impulsive noise (not Class B), binary symmetric and Gilbert–Elliott bit errors and binary erasures, a constant clock offset, linear clock drift and white clock jitter, the Saleh, Rapp (with AM/PM) and Ghorbani amplifier models and the memory polynomial, plain and generalized, with a least-squares fit of the plain one, tracking loops for modulations beyond BPSK, QPSK, 8-PSK, 16-PSK, 16-QAM, 64-QAM, 256-QAM, 4-PAM and 8-PAM, equalizers beyond normalized LMS, its decision-feedback form, the least-squares start, the phase loop with its pilot slip correction, the constant-modulus (blind) and multimodulus forms and RLS with its feedback form in the link (RLS for the blind form), decision-directed equalization beyond the link's preamble-trained ones, RF measurements (IMD beyond second, third, fifth and seventh order, ACPR channel filters beyond RRC,
NF beyond the Y-factor method with its second-stage correction and across a spectrum, the cold-source method and Friis' cascade), standards waveforms, file formats beyond SigMF, WAV and 1-D and 2-D `.npy` (`.npy` and `.npz` shapes beyond 2-D, streaming reads beyond a range of a WAV file's frames or a SigMF recording's samples or captures (none yet of an `.npz` member), streaming writes beyond appending to a WAV, SigMF or `.npy` file,
per-channel SigMF metadata, WAV metadata beyond `LIST`/`INFO` tags and `cue ` points with `labl` labels and `ltxt` lengths), plotting, CLI,
packaging and publishing.

Not specified: which values of a result that is already non-finite come out `inf` and which
`nan`. With an infinite sample, `convolve`, `pulse_shape` and complex `fir_filter` give NaN in
Python and infinity in C#, and `welch_psd`, `multitaper` and `spectrogram` the reverse (NumPy's
`|inf + nan·j|` is `inf`, C#'s `re² + im²` is NaN); the imaginary parts of `fft` of a NaN
differ too. A NaN parity probe (2026-11-30) found raise-or-not matching everywhere else.

Not unique: FIR designs whose optimum is at rounding. A one-band equiripple differentiator
(`[0, e]`, `e` up to about `0.3·fs`, 16–64 taps) has a minimax error near `1e-15` relative, so
the two languages return different taps, each within `1e-12` of the target, and near that limit
one may call the design beyond double precision where the other returns taps. Least squares
with narrow bands and wide gaps (taps summing to `1e4` or more) is ill-conditioned the same way:
the taps differ by a few percent with the same integral error. Found by a fuzz parity probe
(2026-12-01); not a fault.

Not specified: root-MUSIC's choice among candidate roots whose distances to the unit circle tie
within rounding (ADR 0674; 3 of 300 parity probes, real records whose model does not match).
The two eigensolvers round the roots differently, so no tie-break on the computed roots could
make them agree; the conventions entry says so. Closed 2026-12-01 rather than fixed.

## Lessons

- 2026-12-26: A test that a float32 argument is computed in double must also check the result
  type: `np.float32(0) == 2.5e-311` is True, since NumPy casts the Python float to float32 for the
  comparison (ADR 0996).
- 2026-12-17: Run Python mutants with `PYTHONDONTWRITEBYTECODE=1` (or clear `__pycache__` after
  each): a `.pyc` is trusted while the source's size and whole-second write time match, so a
  same-length mutant restored within the same second leaves the mutant's bytecode in place, and
  the next test run (here, the full build) tests the mutant. Mutant counts before this date may
  include mutants killed by an earlier mutant's leftover bytecode.
- 2026-12-01: After a C# mutant, restore the file so its write time is newer than the build:
  a copy restored from a backup keeps the backup's older time, MSBuild then keeps the mutant's
  binaries, and later runs test the mutant (a parity probe of the eigenvector pseudospectrum
  failed on every record until the source was touched).
- 2026-11-30: .NET's `double.LogP1` and `double.ExpM1` are not accurate near 0; use
  `Spectral.LogP1` and `Spectral.ExpM1`.

- 2026-11-26: Never subtract two sums that agree to most digits (`n s_2/s_1 − s_1`,
  `s_2 − s_1/t`): subtract inside each term (deviations about the mean in a second pass,
  `x − 1` before scaling), and hold small-valued vectors to relative accuracy, since an
  absolute tolerance hides the loss.
- 2026-11-26: Read scalar arguments with `real()` (or `count()`), never a bare `float()`:
  `float("4")` and `float(True)` succeed, and `float(None)` raises `TypeError`, not
  `ValueError`.
- 2026-11-19: A measure can already exist under another name: the Heidke skill score is
  `cohen_kappa` on 0/1 records, the Peirce skill score is `youden_j`, the threat score is
  `jaccard_index`. Grep `__init__.py` for the equivalent measures, not only the new name,
  before choosing a slice.
- 2026-11-19: Python's `json` writes `float("inf")` and `float("nan")` as bare `Infinity` and
  `NaN`, which the C# reader rejects, failing every conformance test at load. A generator
  writes the strings `"inf"`, `"-inf"` and `"nan"` instead (vectors/README.md).
- 2026-11-16: NumPy's complex product `x * conj(x)` need not have an exactly zero imaginary part (it can
  use fused multiply-add), so a quantity defined as real, such as an autocorrelation's lag 0,
  is computed from `re² + im²` directly.
- 2026-11-13: Before putting a feature in Next, grep for it: "mixing" was planned while
  `frequency_offset` already multiplied by `e^(j(2π f n/fs + φ))` in both languages.
  It happened again on 2026-11-17: ADR 0221's commit queued line spectral frequencies, which
  ADRs 0208 and 0209 had already built. Grep `dsp.py` and `docs/adr/` for the name before
  writing the item.
- 2026-11-12: The test for any dependency is whether it could ever force our code under the GPL or
  limit commercial shipping. A GPL label on a compiler runtime with the GCC exception does not.
- 2026-11-12: Check build tools' licenses too: hatchling and mypy both pull in pathspec (MPL-2.0).
  flit_core is clean. Whether a tool is shipped decides which licenses it may use (ADR 0005).
- 2026-11-12: NumPy's type stubs differ by version: Python 3.10 gets NumPy 2.2, which rejects a bare
  `np.ndarray` under strict mypy. Annotate with `NDArray[dtype]` and run mypy on both Pythons.
- 2026-11-12: Binary wheels can bundle libraries under other licenses; read the wheel's own
  `LICENSE.txt`, not just the project's top-level license.
- 2026-11-12: The `dotnet new xunit` template is xunit v2; there is no `xunit3` template in the SDK.
- 2026-11-16: `np.convolve(..., "same")` returns the longer input's length, so it pads a short
  signal out to the kernel. Pad explicitly when the data can be shorter than the kernel.
- 2026-11-12: Avoid long bash heredocs with quotes in JSON or C#; write such files directly.
- 2026-11-13: Windows PowerShell 5.1 splits a splatted `-m:1` into `- m : 1` for native commands;
  pass MSBuild switches as `/m:1`. Git Bash does the opposite: it turns `/m:1` into a path, so
  type `-m:1` there.
- 2026-11-13: Git Bash mangles backslash paths passed through `cmd /c`; run cmd invocations from
  the PowerShell tool instead.
- 2026-11-13: A conformance runner needs its own tests. Hand-written wrong cases
  (`vectors/selftest`) caught a C# runner that passed cases it never really ran.
- 2026-11-13: NumPy wheels bundle different native libraries per platform (Linux ships
  libquadmath, Windows doesn't). Check the wheels for every platform CI or users install, not
  only the local one.
- 2026-11-13: For a special function, check relative error over the whole range against the C
  library before trusting it. The naive `exp(-x*x)` in erfc costs about 1e-13 near x = 25 from
  the rounding of x²; splitting x into a short `z` plus a remainder fixes it. Below about 1e-308
  results are subnormal and relative error stops meaning anything.
- 2026-11-13: Test an estimator inside the whole chain, at the SNR it will be used at, before
  trusting it. The fourth-power frequency estimate looked fine at 20 dB and on clean vectors, but
  at 6 dB its error (0.1 to 0.5 Hz at Rs = 1000) turned a long frame by whole turns. A link test
  that skips a step when its parameter is zero (no frequency correction at 0 Hz) hides exactly this.
- 2026-11-13: Diff the two languages' full results, not just each against a partial expected
  value. A vector checks only the fields it lists, so a field one runner never sees (a Python
  property, where C# reflection sees every property) passes everywhere until the results are
  compared with each other.
- 2026-11-13: `np.asarray` returns the caller's own array when it already has the right dtype,
  so an object that keeps an argument (filter taps) must copy it with `np.array`. C# copies
  with `ToArray()` by habit; Python needs the same care, and a test that mutates the input.
- 2026-11-13: Size a Monte Carlo test from its expected error count, not by trying seeds: a
  window of ±k% needs about `(300/k)²` errors to sit at 3σ (500 for ±15 %). The FSK tests first
  had about 200 errors and ±12 %, passed in Python and failed in C# with unbiased code; ten
  seeds showed no bias, and resizing fixed it.
- 2026-12-01: A relative-error probe divides by the expected value, so where that value
  underflows to 0 it reports NaN (0/0) for a correct result. Print the raw values before
  recording a lead.
- 2026-11-13: A statistic over many symbols is only as tight as its least-averaged part. An
  OFDM run's channel estimate comes from `P` preamble blocks and is shared by every data block,
  so its error does not average out over the data: a binomial or per-symbol sd understates the
  spread of the BER and EVM when `P` is small. Make `P` large enough that the estimate's share is
  small (64 blocks here), or count runs, not symbols.
- 2026-11-13: Averaging estimates over time assumes nothing moved in between. A residual
  frequency error or phase noise turns each preamble block a little, and the plain mean of the
  blocks' channel estimates then starts with a phase off by the average turn, enough to lock a
  decision-directed loop a quadrant off. Align each block to a reference (or track through the
  preamble) before averaging.
- 2026-11-13: When a new stage makes the old metrics look broken, find where in the frame the
  errors are before tuning it. The equalized link's errors did not move with preamble length,
  because every one of them was in the preamble, made while the taps were still converging; and
  the one run that failed outright had the wrong frame start, from a coarse frequency error that a
  long preamble turned through a cycle, not from the equalizer at all.
