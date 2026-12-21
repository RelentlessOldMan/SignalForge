"""Appending to a .npy file (conventions: Signal files, NumPy .npy, Appending; ADR 0959)."""

from __future__ import annotations

import struct
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from signalforge import append_npy, read_npy, read_npy_2d, write_npy


def npy(text: str, data: bytes, size: int = 118, version: tuple[int, int] = (1, 0)) -> bytes:
    """A .npy file with header ``text`` padded with spaces and a newline to ``size`` bytes."""
    width = "<H" if version == (1, 0) else "<I"
    head = (text.ljust(size - 1) + "\n").encode("ascii")
    return b"\x93NUMPY" + bytes(version) + struct.pack(width, size) + head + data


@pytest.mark.parametrize(
    "parts",
    [
        [np.array([1.5, -2.0]), np.array([3.0]), np.array([]), np.array([np.inf, -0.0])],
        [np.array([1 + 2j]), np.array([-3.5j, 4.0]), np.array([], dtype=complex)],
        [np.arange(6.0).reshape(2, 3), np.ones((1, 3)), np.empty((0, 3))],
        [np.array([[1j], [2.0]]), np.array([[-1 - 1j]])],
        [np.empty((0, 2)), np.full((2, 2), 0.25)],
    ],
)
def test_append_gives_the_bytes_of_one_write(tmp_path: Path, parts: list[Any]) -> None:
    a, w = tmp_path / "a.npy", tmp_path / "w.npy"
    write_npy(a, parts[0])
    for p in parts[1:]:
        append_npy(a, p)
    write_npy(w, np.concatenate(parts))
    assert a.read_bytes() == w.read_bytes()


@pytest.mark.parametrize("descr", [">f8", "<f4", ">f4", "<c16", ">c16", "<c8", ">c8"])
def test_numpy_save_of_the_joined_array(tmp_path: Path, descr: str) -> None:
    # numpy.save pads its header the same way, so its file of the joined array is the reference.
    x = np.array([1.0, -2.5, 3.25], dtype=descr)
    more = np.array([0.1, 1e39, -1e-50, np.inf]) * (1 if "f" in descr else (1 + 1j))
    p, q = tmp_path / "x.npy", tmp_path / "q.npy"
    np.save(p, x)
    append_npy(p, more)
    with np.errstate(over="ignore"):
        np.save(q, np.concatenate([x, more.astype(descr)]).astype(descr))
    assert p.read_bytes() == q.read_bytes()


def test_real_values_into_a_complex_file(tmp_path: Path) -> None:
    p = tmp_path / "x.npy"
    write_npy(p, np.array([1j]))
    append_npy(p, [2, 3])
    assert read_npy(p).tolist() == [1j, 2, 3]
    write_npy(p, np.array([[1j, 2]]))
    append_npy(p, np.array([[3.0, 4.0]]))
    assert read_npy_2d(p).tolist() == [[1j, 2], [3, 4]]


def test_binary32_rounding(tmp_path: Path) -> None:
    p = tmp_path / "x.npy"
    np.save(p, np.array([], dtype="<f4"))
    ulp = 2.0**-23
    append_npy(p, [1 + ulp / 2, 1 + 1.5 * ulp, 1 + ulp / 2 + 2.0**-40, 2.0**128, -(2.0**128)])
    assert read_npy(p).tolist() == [1, 1 + 2 * ulp, 1 + ulp, np.inf, -np.inf]


def test_other_headers(tmp_path: Path) -> None:
    p = tmp_path / "x.npy"
    # Version 2.0, a Fortran-order 1-D file with its keys in another order, a header of 60 bytes.
    text = "{'shape':(1,),'fortran_order':True,'descr':'>f8'}"
    p.write_bytes(npy(text, struct.pack(">d", 1.0), 60, (2, 0)))
    append_npy(p, [2.0])
    want = "{'descr': '>f8', 'fortran_order': True, 'shape': (2,), }"
    assert p.read_bytes() == npy(want, struct.pack(">2d", 1.0, 2.0), 60, (2, 0))
    # A 2-D file with no columns.
    write_npy(p, np.empty((3, 0)))
    append_npy(p, np.empty((2, 0)))
    assert read_npy_2d(p).shape == (5, 0)


def test_the_tight_header_that_does_not_fit(tmp_path: Path) -> None:
    p = tmp_path / "x.npy"
    text = "{'descr': '<f8', 'fortran_order': False, 'shape': (9,), }"
    raw = npy(text, bytes(72), len(text) + 1)
    p.write_bytes(raw)
    with pytest.raises(ValueError, match="no room"):
        append_npy(p, [0.0] * 1)
    # One more item fits (the shape stays one digit); the header is the same length.
    p.write_bytes(npy(text.replace("(9,)", "(8,)"), bytes(64), len(text) + 1))
    append_npy(p, [0.0])
    assert p.read_bytes() == raw


def f8(order: str, shape: str, descr: str = "<f8") -> str:
    return f"{{'descr': '{descr}', 'fortran_order': {order}, 'shape': {shape}, }}"


BAD_FILES: list[tuple[bytes, Any, str]] = [
    (npy(f8("False", "(0,)", "<f2"), b""), [0.0], "f2"),
    (npy(f8("False", "(0,)", "<i4"), b""), [0.0], "i4"),
    (npy(f8("False", "(0,)", "|u1"), b""), [0.0], "u1"),
    (npy(f8("True", "(1, 1)"), bytes(8)), np.zeros((1, 1)), "Fortran"),
    (npy(f8("False", "(2,)"), bytes(8)), [0.0], "data bytes"),
    (b"\x93NUMPX\x01\x00", [0.0], "not a .npy file"),
    (npy(f8("False", "(2147483591, 0)"), b""), np.zeros((1, 0)), "2147483591"),
]


@pytest.mark.parametrize(("raw", "x", "match"), BAD_FILES)
def test_bad_files_are_left_alone(tmp_path: Path, raw: bytes, x: Any, match: str) -> None:
    p = tmp_path / "x.npy"
    p.write_bytes(raw)
    with pytest.raises(ValueError, match=match):
        append_npy(p, x)
    assert p.read_bytes() == raw


BAD_X: list[tuple[str, Any, str]] = [
    ("1d", np.zeros((1, 1)), "1-D file"),
    ("1d", 1j * np.ones(1), "complex"),
    ("1d", np.zeros((1, 1, 1)), "1-D or 2-D"),
    ("1d", np.array(["a"]), "numeric"),
    ("1d", np.array([True]), "numeric"),
    ("2d", np.zeros(2), "2-D file"),
    ("2d", np.zeros((1, 3)), "2 columns"),
    ("2d", 1j * np.ones((1, 2)), "complex"),
]


@pytest.mark.parametrize(("kind", "x", "match"), BAD_X)
def test_bad_x_leaves_the_file_alone(tmp_path: Path, kind: str, x: Any, match: str) -> None:
    p = tmp_path / "x.npy"
    write_npy(p, np.ones(3) if kind == "1d" else np.ones((1, 2)))
    raw = p.read_bytes()
    with pytest.raises(ValueError, match=match):
        append_npy(p, x)
    assert p.read_bytes() == raw
