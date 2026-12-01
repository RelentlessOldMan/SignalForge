# ADR 0673: Signal count selection

Status: accepted, 2026-12-01.

## Context

MUSIC and ESPRIT need the signal count `p`. ADR 0672 added the correlation eigenvalues; the
standard way to choose `p` from them is Wax and Kailath's information-theoretic criteria (IEEE
Trans. ASSP 33(2), 1985): AIC and MDL on the log ratio of the geometric to the arithmetic mean of
the smallest eigenvalues.

## Decision

- `signal_count_selection(eigenvalues, num_snapshots)`, C# `Spectral.SignalCountSelection`,
  returning both criteria for `k = 0 … m − 1` and the count minimizing each (lowest on a tie, as
  `ar_order_selection` does). Both, because AIC is known to overestimate and MDL is consistent;
  the caller picks.
- The complex-data penalties, `k(2m − k)` free parameters. They are the form in the paper and
  the one usually quoted; real data would want a different count, which is not specified here.
- The caller passes `N`. For the sliding snapshots of `correlation_eigenvalues` it is
  `N − m + 1`; the snapshots overlap, so the criteria are a heuristic there, and with
  forward-backward the effective `N` is not settled in the literature. The function does not
  guess.
- The eigenvalues are sorted here, so any order is accepted. Zero and negative values are
  `invalid_argument`: the logs are undefined. `correlation_eigenvalues` can return a slightly
  negative value for an exactly rank-deficient `R`; the caller clips or reduces `m`.
- `L_k` is taken with both means relative to the largest noise value: equal values then give
  `L_k = 0` exactly (the plain form left `10⁻¹²` at `1e308`), and the sum cannot overflow.

## Consequences

- 14 vectors (`signal_count_selection.json`) with `L_k` derived by hand in each source.
- Tests in both languages count two tones in noise as 2 with MDL, with and without
  forward-backward.
