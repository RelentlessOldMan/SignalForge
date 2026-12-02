"""Diversities of shares do not depend on the scale of the record, even past the doubles
(ADR 0688)."""

from __future__ import annotations

from collections.abc import Callable

import numpy as np
import pytest
from numpy.typing import NDArray

import signalforge as sf

# twelve dyadic values with four bits each, so every power-of-2 scaling below is exact
_X = np.array([3, 0, 15, 7, 1, 12, 0, 5, 9, 2, 14, 6], dtype=np.float64) / 8

CASES: dict[str, Callable[[NDArray[np.float64]], float]] = {
    "hill_number_0": lambda x: sf.hill_number(x, 0.0),
    "hill_number_0.7": lambda x: sf.hill_number(x, 0.7),
    "hill_number_1": lambda x: sf.hill_number(x, 1.0),
    "hill_number_3": lambda x: sf.hill_number(x, 3.0),
    "hill_evenness": lambda x: sf.hill_evenness(x, 2.0),
    "renyi_diversity_1": lambda x: sf.renyi_diversity(x, 1.0),
    "renyi_diversity_2.5": lambda x: sf.renyi_diversity(x, 2.5),
    "renyi_evenness": lambda x: sf.renyi_evenness(x, 0.5),
    "tsallis_diversity_1": lambda x: sf.tsallis_diversity(x, 1.0),
    "tsallis_diversity_2": lambda x: sf.tsallis_diversity(x, 2.0),
    "tsallis_evenness": lambda x: sf.tsallis_evenness(x, 3.0),
    "patil_taillie_0": lambda x: sf.patil_taillie_diversity(x, 0.0),
    "patil_taillie_-0.5": lambda x: sf.patil_taillie_diversity(x, -0.5),
    "sharma_mittal": lambda x: sf.sharma_mittal_diversity(x, 2.0, 0.5),
}


@pytest.mark.parametrize("shift", [1023, -1060])
@pytest.mark.parametrize("name", list(CASES))
def test_the_record_times_a_power_of_2_gives_the_same_value(name: str, shift: int) -> None:
    # at 2^1023 the plain total overflows; at 2^-1060 the values are subnormal
    f = CASES[name]
    assert f(np.ldexp(_X, shift)) == f(_X)
