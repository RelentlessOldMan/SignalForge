"""Range reads of .npy files (ADR 0957)."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

import signalforge as sf

RANGES = [(0, None), (2, None), (1, 3), (3, 99), (7, None), (7, 0), (0, 0), (6, 1)]


@pytest.mark.parametrize(("start", "count"), RANGES)
@pytest.mark.parametrize("dtype", ["<f8", ">f4", "<c8", ">i2", "|u1"])
def test_range_of_a_1d_file(tmp_path: Path, dtype: str, start: int, count: int | None) -> None:
    x = (np.arange(7) * 3 + 1).astype(dtype)
    np.save(tmp_path / "x.npy", x)
    stop = None if count is None else start + count
    got = sf.read_npy(tmp_path / "x.npy", start=start, count=count)
    assert got.tolist() == x[start:stop].tolist()
    assert got.dtype == (np.complex128 if x.dtype.kind == "c" else np.float64)


@pytest.mark.parametrize(("start", "count"), RANGES)
@pytest.mark.parametrize("fortran", [False, True])
@pytest.mark.parametrize("dtype", ["<f8", ">c16", "<i4"])
def test_rows_of_a_2d_file(
    tmp_path: Path, dtype: str, fortran: bool, start: int, count: int | None
) -> None:
    x = (np.arange(21).reshape(7, 3) * 5 - 9).astype(dtype)
    np.save(tmp_path / "x.npy", np.asfortranarray(x) if fortran else x)
    stop = None if count is None else start + count
    got = sf.read_npy_2d(tmp_path / "x.npy", start=start, count=count)
    assert got.shape == x[start:stop].shape
    assert got.tolist() == x[start:stop].tolist()
    assert got.flags.c_contiguous


@pytest.mark.parametrize(
    ("start", "count", "match"),
    [(-1, None, "start"), (1.0, None, "start"), (True, None, "start"), (0, -1, "count"),
     (0, 2.0, "count"), (8, None, "past"), (8, 0, "past")],
)  # fmt: skip
@pytest.mark.parametrize("ndim", [1, 2])
def test_bad_ranges(tmp_path: Path, ndim: int, start: object, count: object, match: str) -> None:
    np.save(tmp_path / "x.npy", np.zeros((7, 2) if ndim == 2 else 7))
    read = sf.read_npy_2d if ndim == 2 else sf.read_npy
    with pytest.raises(ValueError, match=match):
        read(tmp_path / "x.npy", start=start, count=count)  # type: ignore[arg-type]


def test_whole_file_checked_whatever_the_range(tmp_path: Path) -> None:
    np.save(tmp_path / "x.npy", np.zeros(7))
    data = (tmp_path / "x.npy").read_bytes()
    (tmp_path / "x.npy").write_bytes(data[:-1])
    with pytest.raises(ValueError, match="data bytes"):
        sf.read_npy(tmp_path / "x.npy", start=0, count=1)
    (tmp_path / "x.npy").write_bytes(data[:20])
    with pytest.raises(ValueError, match="header"):
        sf.read_npy(tmp_path / "x.npy", start=0, count=0)
    np.save(tmp_path / "y.npy", np.zeros((2, 2)))
    with pytest.raises(ValueError, match="1-D"):
        sf.read_npy(tmp_path / "y.npy", start=0, count=0)
