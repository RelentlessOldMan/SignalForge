"""Bits are integers 0 or 1, or bools: a float, complex or string 0 or 1 is refused, as C#'s
``byte`` bits can't be given one (ADR 0984)."""

from __future__ import annotations

from collections.abc import Callable
from typing import Any

import numpy as np
import pytest

import signalforge as sf

CALLS: dict[str, Callable[[Any], object]] = {
    "bpsk_map": sf.bpsk_map,
    "qpsk_map": sf.qpsk_map,
    "crc": lambda b: sf.crc(b, 8, 0x07),
    "convolutional_encode": lambda b: sf.convolutional_encode(b, 3, [7, 5]),
    "bit_errors.reference": lambda b: sf.bit_errors(b, [1, 0]),
    "bit_errors.received": lambda b: sf.bit_errors([1, 0], b),
    "lempel_ziv_complexity": sf.lempel_ziv_complexity,
    "puncture": lambda b: sf.puncture([1, 0, 1, 0], b),
}

BAD = [
    pytest.param([1.0, 0.0], id="float"),
    pytest.param(np.array([1.0, 0.0], dtype=np.float32), id="float32"),
    pytest.param([1 + 0j, 0j], id="complex"),
    pytest.param(np.array([1, 0.0], dtype=object), id="object_float"),
    pytest.param(np.array(["1", "0"]), id="string"),
]


@pytest.mark.parametrize("name", sorted(CALLS))
@pytest.mark.parametrize("bad", BAD)
def test_bits_must_be_integers(name: str, bad: object) -> None:
    with pytest.raises(ValueError, match="must be 0 or 1"):
        CALLS[name](bad)


@pytest.mark.parametrize("name", sorted(CALLS))
@pytest.mark.parametrize(
    "good",
    [
        pytest.param([1, 0], id="int"),
        pytest.param([True, False], id="bool"),
        pytest.param(np.array([1, 0], dtype=np.uint8), id="uint8"),
        pytest.param(np.array([1, 0], dtype=object), id="object_int"),
        pytest.param(np.array([np.True_, 0], dtype=object), id="object_mixed"),
    ],
)
def test_integer_and_bool_bits_are_taken(name: str, good: object) -> None:
    CALLS[name](good)


def test_no_bits_of_any_dtype_are_no_bits() -> None:
    empties: list[Any] = [[], np.array([], dtype=np.float32), np.array([], dtype=complex)]
    for empty in empties:
        assert sf.bpsk_map(empty).size == 0
        assert sf.bit_errors(empty, empty).compared == 0
