# ADR 0749: Wavelet denoising's scale, pinned by tests; ADR 0747's account corrected

Status: accepted, 2026-12-07. Corrects [ADR 0747](0747-wavelet-denoise-top-960.md).

## Context

The review of ADR 0747 found its code sound but its account wrong in places, and the scale it
chose unpinned by any test:

- **The exponent.** ADR 0747 said a six-level haar constant "overflows with a top at `2^1020`,
  which the tests check". It does not: `−0.9·BIG` scales to `−1.8·2^1020` and `a_6 = 8·top` is
  `1.8·2^1023`, finite. The tests and vectors passed with the scaled top at any exponent from 40 to
  1020, so its mutant counts ("Python 6 of 6, C# 4 of 4", "10 of 10") were overstated.
- **ADR 0745's fault.** ADR 0747 said ADR 0745's code removed a detail with a threshold 3% below
  it. Re-run, ADR 0745's code made the right decision at every factor from 0.9 to 1.03; what it got
  wrong was the values (`3.8·10⁻⁵` relative, kept or removed). The subnormal detail carries about
  14 bits, so a decision could flip only within about `10⁻⁴` of the threshold. Commit b8ba3f6b's
  message and the status entry repeat the claim.
- **Untested paths.** A given threshold that overflows when scaled (now any threshold more than
  about `2^64` above the top, against `2^1024` under ADR 0745) reached `_ldexp_or_inf`'s infinite
  branch untested; a plain `ldexp` there passed every test and vector. Taking the scale from all
  but the last sample passed too.
- **The bound.** `√N·top < 2^992.5` times `Σ|h| < 1.7` is `2^993.3`, not below `2^993` as written;
  and the level limit does not bound `N`. Every quantity still stays below `2^1000`.

## Decision

- No change to the code. New tests in both languages, and vectors where the file stays small:
  - twenty haar levels of `−0.9·BIG` on `2^20` samples, `a_20 = 2^10·top`: overflows with the top
    at `2^1014` or above (not a vector: `2^20` samples);
  - `[2^1022, 2^1022, 0, 1.3·2^−959]`, threshold 0: the small sample is normal only if the top is
    scaled to above about `2^959`; at `2^900` it comes back as 0;
  - subnormal samples with a given threshold of 1, which scales past the doubles: every detail
    removed, the threshold reported as 1;
  - the largest magnitude in the last sample.
- ADR 0747's bound reads: every coefficient is at most `√N·top` and a partial sum at most 1.7 times
  a level's largest input; for `N` below `2^63` (an array that long cannot be held), that is below
  `2^960 · 2^31.5 · 1.7 < 2^994`.

## Consequences

- The tests pin the scaled top to about `[2^959, 2^1013]`, not to 960 exactly: anywhere there is
  correct, and 960 is the choice.
- The docstrings say the largest magnitude is scaled into `[2^960, 2^961)`, not the samples.
- Not fixed: an exact haar tie that lands in the subnormals rounds toward 0, not half to even
  (`[0, 4.68·10⁻³²¹]`, hard, threshold BIG: 473 units of `2^−1074` for 473.5), from three
  roundings through `1/√2`; older than ADR 0747, and no vector has such a pair. In status → Not
  built.
