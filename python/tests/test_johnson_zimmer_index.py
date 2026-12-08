"""The Johnson-Zimmer index (ADR 0645)."""

from __future__ import annotations

import numpy as np
import pytest

import signalforge as sf


def test_matches_the_definition() -> None:
    rng = np.random.default_rng(645)
    for _ in range(20):
        u = rng.uniform(0.0, 2.0, 30)
        x = u**2
        got = sf.johnson_zimmer_index(u)
        want = (u.size + 1) * float(np.sum(x**2)) / float(np.sum(x)) ** 2
        assert got == pytest.approx(want, rel=1e-14, abs=0)
        assert sf.johnson_zimmer_index(7.0 * u) == pytest.approx(got, rel=1e-14, abs=0)
        assert (u.size + 1) / u.size <= got <= u.size + 1


def test_rayleigh_distances_give_two_on_average_at_any_size() -> None:
    # x = u^2 is exponential, x/sum(x) flat Dirichlet: E[sum x^2/(sum x)^2] = 2/(n + 1)
    rng = np.random.default_rng(1)
    for n in (3, 10):
        u = rng.rayleigh(1.0, (40_000, n))
        mean = float(np.mean([sf.johnson_zimmer_index(row) for row in u]))
        assert mean == pytest.approx(2.0, abs=0.02)


def test_special_cases() -> None:
    assert sf.johnson_zimmer_index([2.5]) == 2.0
    assert sf.johnson_zimmer_index([3.0, 3.0, 3.0]) == 4 / 3
    assert sf.johnson_zimmer_index([0.0, 0.0, 4.0]) == 4.0
    assert sf.johnson_zimmer_index([1e300, 3e300]) == pytest.approx(2.46, rel=1e-15, abs=0)


def test_rounding_below_the_least_is_held_to_it() -> None:
    # within 4 ulps of 1 the sums round to 1.0999999999999999 unheld; the exact value, worked
    # with fractions, is 1.1 plus about 1e-31, so 1.1 as a double
    a = [1 - 2.0**-52, 1 - 2.0**-52, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1 - 2.0**-51, 1 - 2.0**-52]
    assert sf.johnson_zimmer_index(a) == 1.1


def test_matches_a_left_to_right_loop() -> None:
    rng = np.random.default_rng(6450)
    a = rng.uniform(0.0, 1.0, 3001) ** 3
    top = float(np.max(a))
    s1 = s2 = 0.0
    for v in a.tolist():
        u = v / top
        w = u * u
        s1 += w
        s2 += w * w
    n = a.size
    want = min(max((n + 1) * s2 / (s1 * s1), (n + 1) / n), float(n + 1))
    assert sf.johnson_zimmer_index(a) == want


@pytest.mark.parametrize(
    "u",
    [[], [0.0, 0.0], [1.0, -1.0], [1.0, np.nan], [1.0, np.inf], [[1.0, 2.0]], [1.0, 1j]],
)
def test_rejects_bad_arguments(u: list[float]) -> None:
    with pytest.raises(ValueError):
        sf.johnson_zimmer_index(u)
