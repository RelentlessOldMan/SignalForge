"""ERB-spaced frequencies (conventions: ERB-spaced frequencies; ADR 0162)."""

from __future__ import annotations

import numpy as np
import pytest

import signalforge as sf


def test_ascending_with_exact_endpoints_and_equal_erb_steps() -> None:
    f = sf.erb_space(80.0, 7600.0, 40)
    assert f[0] == 80.0 and f[-1] == 7600.0
    assert np.all(np.diff(f) > 0)
    steps = np.diff(np.asarray(sf.hz_to_erb_rate(f)))
    assert steps == pytest.approx(np.full(39, steps.mean()), rel=1e-10, abs=0)


@pytest.mark.parametrize(
    ("lo", "hi", "n"),
    [
        (28139.951487260827, 28139.951487260834, 6),
        (0.019835196831098273, 0.019835196831098294, 11),
        (6048.086280478664, 6048.086280478669, 7),
    ],
)
def test_never_descends_nor_leaves_the_range_where_min_and_max_are_close(
    lo: float, hi: float, n: int
) -> None:
    """The round trip through the ERB rate is not exact, so a point a few steps of the doubles
    from an end could pass it (ADR 1000)."""
    f = sf.erb_space(lo, hi, n)
    assert f[0] == lo and f[-1] == hi
    assert np.all(np.diff(f) >= 0) and np.all((f >= lo) & (f <= hi))


def test_never_descends_nor_leaves_the_range_for_random_close_ends() -> None:
    rng = np.random.default_rng(1000)
    for _ in range(2000):
        lo = float(10 ** rng.uniform(-3, 4.5))
        hi = float(np.nextafter(lo, np.inf))
        for _ in range(int(rng.integers(1, 8))):
            hi = float(np.nextafter(hi, np.inf))
        f = sf.erb_space(lo, hi, int(rng.integers(3, 12)))
        assert np.all(np.diff(f) >= 0) and np.all((f >= lo) & (f <= hi)), (lo, hi, f)
