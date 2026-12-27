"""The units conversions take arrays of real numbers as ``real_values`` does (ADRs 0621, 1002)."""

from __future__ import annotations

import datetime

import numpy as np
import pytest

import signalforge as sf

NAMES = [
    "lin_to_db",
    "db_to_lin",
    "amp_to_db",
    "db_to_amp",
    "w_to_dbm",
    "dbm_to_w",
    "vrms_to_dbm",
    "dbm_to_vrms",
    "hz_to_mel",
    "mel_to_hz",
    "hz_to_erb_rate",
    "erb_rate_to_hz",
    "hz_to_bark",
    "bark_to_hz",
    "a_weighting",
    "c_weighting",
]


@pytest.mark.parametrize("name", NAMES)
@pytest.mark.parametrize(
    "bad",
    [
        pytest.param([True], id="bool"),
        pytest.param(np.array([True]), id="bool_array"),
        pytest.param(["4"], id="string"),
        pytest.param([b"4"], id="bytes"),
        pytest.param(np.array(["2020-01-01"], dtype="datetime64[D]"), id="datetime64"),
        pytest.param(np.array([4], dtype="timedelta64[s]"), id="timedelta64"),
        pytest.param([datetime.date(2020, 1, 1)], id="date"),
        pytest.param([4 + 0j], id="complex"),
        pytest.param([10**400], id="huge_int"),
        pytest.param([None], id="none"),
        pytest.param(None, id="bare_none"),
    ],
)
def test_refuses_what_is_not_an_array_of_real_numbers(name: str, bad: object) -> None:
    with pytest.raises(ValueError):
        getattr(sf, name)(bad)


@pytest.mark.parametrize("name", NAMES)
def test_takes_integers_floats_and_object_arrays_of_numbers_as_doubles(name: str) -> None:
    f = getattr(sf, name)
    want = np.asarray(f(np.array([4.0, 6.0])))
    for good in (
        [4, 6],
        np.array([4, 6], dtype=np.uint8),
        np.array([4.0, 6.0], dtype=np.float32),
        np.array([4, 6.0], dtype=object),
        np.array([np.int64(4), np.float32(6.0)], dtype=object),
    ):
        got = np.asarray(f(good))
        assert got.dtype == np.float64
        np.testing.assert_array_equal(got, want)
    assert f(np.float32(4.0)) == f(4.0) and type(f(np.float32(4.0))) is float
