"""Inharmonicity (conventions: Spectra, Inharmonicity; ADR 0140)."""

from __future__ import annotations

import itertools

import numpy as np
import pytest

import signalforge as sf

TONES = np.array([100.0, 203.0, 298.5, 404.0])
HEIGHTS = np.array([5.0, 3.0, 2.0, 1.0])
ORDERS = np.array([1, 2, 3, 4])


def test_scaling_frequencies_and_fundamental_leaves_it_unchanged() -> None:
    a = sf.inharmonicity(TONES, HEIGHTS, 100.0, ORDERS)
    b = sf.inharmonicity(3.5 * TONES, HEIGHTS, 350.0, ORDERS)
    assert b == pytest.approx(a, rel=1e-12, abs=0)


def test_scaling_heights_leaves_it_unchanged() -> None:
    a = sf.inharmonicity(TONES, HEIGHTS, 100.0, ORDERS)
    b = sf.inharmonicity(TONES, 7.0 * HEIGHTS, 100.0, ORDERS)
    assert b == pytest.approx(a, rel=1e-12, abs=0)


@pytest.mark.parametrize("j", [-1070, -1000, 1000, 1020])
def test_powers_of_two_on_the_heights_change_nothing(j: int) -> None:
    # ADR 0812: the heights' sum past the doubles or subnormal
    a = sf.inharmonicity(TONES, HEIGHTS, 100.0, ORDERS)
    assert sf.inharmonicity(TONES, np.ldexp(HEIGHTS, j), 100.0, ORDERS) == a


@pytest.mark.parametrize("j", [-1000, 1000, 1014])
def test_powers_of_two_on_the_frequencies_change_nothing(j: int) -> None:
    # ADR 0812: an order times the fundamental, and a height times a spread, past the doubles
    heights = np.ldexp(HEIGHTS, 1000)
    a = sf.inharmonicity(TONES, heights, 100.0, ORDERS)
    b = sf.inharmonicity(np.ldexp(TONES, j), heights, np.ldexp(100.0, j), ORDERS)
    assert b == a


def test_an_order_past_the_doubles_counts() -> None:
    assert sf.inharmonicity([2.0**1023], [1.0], 2.0**1022, [4]) == 4.0


def test_stiff_string_grows_with_stiffness() -> None:
    m = np.arange(1, 9)
    values = [
        sf.inharmonicity(110.0 * m * np.sqrt(1 + b * m**2), 1.0 / m, 110.0, m)
        for b in (0.0, 1e-4, 1e-3, 1e-2)
    ]
    assert values[0] == 0.0
    assert all(x < y for x, y in itertools.pairwise(values))


def test_arrays_are_checked_whole_and_before_the_fundamental() -> None:
    # every frequency before any height, and the arrays before the fundamental, as in C#
    with pytest.raises(ValueError, match="frequencies must be"):
        sf.inharmonicity([100.0, -1.0], [-1.0, 1.0], 100.0, [1, 1])
    with pytest.raises(ValueError, match="heights must be"):
        sf.inharmonicity([100.0, 200.0], [-1.0, 1.0], 0.0, [1, 2])
