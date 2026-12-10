# ADR 0800: Memory polynomial terms taken at a power of two

Status: accepted, 2026-12-10. It refines how `memory_polynomial`
([ADR 0647](0647-memory-polynomial.md)) and `generalized_memory_polynomial`
([ADR 0796](0796-generalized-memory-polynomial.md)) evaluate each term. The definitions are
unchanged.

## Context

Each term `a·x[n−q]·|x[j]|^p` was formed as `(a·x)·r^p`, with the power `r^p` as a running
product. A term that is itself a double could still come out wrong:
- **A zero coefficient on a power past the doubles** gave `0·∞ = NaN`. For example,
  `memory_polynomial([2^700], [[1], [0], [0]])` gave NaN, not `2^700`.
- **A power below the doubles** flushed to 0. `2^1023·(2^-600)^3` gave 0, not `2^-777`.
- **A cross power past the doubles** gave `∞ + NaN·j`. In the generalized form,
  `x[1]·|x[0]|²` with `x = [2^700, 2^-700]` is `2^700`.
- Python warned about the overflow.

## Decision

- Write each sample as `x = u·2^e` with `|u|` in `[½, 1)`. In Python this is `frexp` of `|x|`;
  in C# it is `ILogB(|x|) + 1`.
- Take `e = 0` where `|x|` is 0, infinite or NaN. That includes a finite sample whose modulus is
  past the doubles: NumPy's `frexp` gives `−1` there, and that would double such a sample to
  infinity.
- Each term is then `(a·u)·|u'|^p`, the power still the running product. The result is scaled by
  `2^(e + p·e')` (`2^((k+1)·e)` when `u' = u`), applied to the real and imaginary parts
  separately, so an infinite part never makes the other part NaN.
- Scaling by a power of two is exact. Every product is therefore bit for bit the old one
  wherever the old one stayed in the doubles. A random check over a range of sizes confirmed
  the outputs are identical.
- With `|u| < 1`, a coefficient up to the largest double times `u` and the power cannot
  overflow. A mantissa in `[1, 2)` could overflow, which is why both languages use `[½, 1)`.
- A term past the doubles is infinite, without a warning. Terms of opposite sign past the
  doubles still sum to NaN.

## Consequences

- **Vectors.** Six vectors are worked by hand in exact powers of two: three in `amplifier.py`
  and three in `generalized_memory_polynomial.py`. That generator's definition would itself
  form `0·∞`, so those cases carry their expected values directly.
- **Cost.** Each term costs one more exact scaling.
