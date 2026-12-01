# ADR 0674: Root-MUSIC frequencies

Status: accepted, 2026-12-01.

## Context

MUSIC (ADR 0664) gives a pseudospectrum to search; ESPRIT (ADR 0670) gives frequencies directly.
Root-MUSIC gives them from the same noise subspace as MUSIC: the denominator
`e(f)ᴴ E Eᴴ e(f)` is a Laurent polynomial in `z = e^(2πif/fs)`, and its roots nearest the unit
circle are the tones. Both ADRs listed it as not built.

## Decision

- `root_music_frequencies`, C# `Spectral.RootMusicFrequencies`, with MUSIC's and ESPRIT's
  arguments, checks and output (`p` frequencies in `(−fs/2, fs/2]`, ascending).
- The coefficients are built Hermitian-symmetric exactly (`d_−l = conj(d_l)`), so the roots pair
  as `z` and `1/conj(z)`. Roots come from the companion matrix's eigenvalues: NumPy's `eigvals`
  in Python, the ESPRIT eigensolver (ADR 0671) in C#. That eigensolver scaled the matrix by
  powers of 2 and returned the eigenvalues scaled, which ESPRIT never noticed (it reads only
  angles); it now scales them back.
- Selection: the root nearest the circle, then its partner (the root nearest its mirror) is
  dropped and the frequency is the angle of `z + mirror(partner)`. An undamped tone is a double
  root on the circle; rounding splits it by about `√eps`, along the circle or across it. Taking
  the closest root alone was off by about `10⁻⁹·fs` on noise-free records and could count one
  tone twice; the sum is `2z` for a pair across the circle and the bisector of a pair along it,
  and the noise-free records then agree to `10⁻¹⁶·fs`.
- Real samples: a value within `2^−30` of the real axis is real, as for ESPRIT. Without it the
  C# solver reported the Nyquist root as `−fs/2 + 4·10⁻¹⁶` on 864 of 4464 noise-free probes;
  NumPy's pairs come out conjugate exactly, so Python never needed it (the mutant survives in
  Python, and five vectors catch it in C#).
- A polynomial whose leading coefficient is exactly 0 loses a root at infinity and its mirror
  at 0; fewer than `p` roots left is `invalid_argument`. That happens when `R` has rank below
  `p` and the noise vectors are any in its null space.

## Consequences

- 37 vectors from the frequencies the samples were built from: ESPRIT's records except the
  graded ones (dampings to `2^−39` put those roots far inside the circle, behind spurious roots),
  and six real records whose Nyquist root splits.
- Parity: 300 noisy records (complex, or real with even `p`; `2^±300`; both forms) agree within
  `10⁻⁹` on 296. Of the other four, three are real records whose candidate roots tie in distance
  to the circle within rounding, so the eigensolvers' rounding picks; the fourth (`p = m − 1`,
  fifteen double roots) agrees to `3·10⁻⁹`. Not specified; listed in Next.
