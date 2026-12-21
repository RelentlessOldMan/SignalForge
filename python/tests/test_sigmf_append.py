"""Appending to a SigMF recording (conventions: Signal files, SigMF, Appending; ADR 0960)."""

from __future__ import annotations

import json
import struct
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from signalforge import (
    Signal,
    append_sigmf,
    read_sigmf_captures,
    read_sigmf_channels,
    write_sigmf_channels,
)

MD = {"core:author": "someone", "note": [1, 2], "core:annotations": [{"core:sample_start": 1}]}


def chans(n: int, nch: int, seed: int, is_complex: bool, **kw: Any) -> list[Signal]:
    rng = np.random.default_rng(seed)
    out = []
    for _ in range(nch):
        x = rng.uniform(-0.9, 0.9, n)
        if is_complex:
            x = x + 1j * rng.uniform(-0.9, 0.9, n)
        out.append(Signal(x, 1000.0, center_frequency=2e6, **kw))
    return out


def files(base: Path) -> tuple[bytes, bytes]:
    meta, data = base.with_suffix(".sigmf-meta"), base.with_suffix(".sigmf-data")
    return meta.read_bytes(), data.read_bytes()


@pytest.mark.parametrize(
    ("datatype", "nch"),
    [("cf32_le", 1), ("cf64_be", 2), ("ri16_le", 3), ("cu8", 2), ("rf64_be", 1), ("ri32_be", 1)],
)
def test_append_gives_the_files_of_one_write(tmp_path: Path, datatype: str, nch: int) -> None:
    is_complex = datatype.startswith("c")
    a = chans(3, nch, 1, is_complex, time_origin=2.5, units="V", impedance=50.0, metadata=MD)
    b, c, e = (
        chans(4, nch, 2, is_complex),
        chans(5, nch, 3, is_complex),
        chans(0, nch, 4, is_complex),
    )
    write_sigmf_channels(tmp_path / "a", a, datatype)
    append_sigmf(tmp_path / "a", b)
    append_sigmf(tmp_path / "a.sigmf-data", e)
    append_sigmf(tmp_path / "a.sigmf-meta", c[0] if nch == 1 else c)
    joined = [
        Signal(
            np.concatenate([a[k].samples, b[k].samples, c[k].samples]),
            1000.0,
            center_frequency=2e6,
            time_origin=2.5,
            units="V",
            impedance=50.0,
            metadata=MD,
        )
        for k in range(nch)
    ]
    write_sigmf_channels(tmp_path / "w", joined, datatype)
    assert files(tmp_path / "a") == files(tmp_path / "w")


def recording(base: Path, glob: dict[str, Any], data: bytes, **top: Any) -> None:
    meta = {"global": {"core:version": "1.0.0", **glob}, **top}
    base.with_suffix(".sigmf-meta").write_text(json.dumps(meta), encoding="utf-8")
    base.with_suffix(".sigmf-data").write_bytes(data)


def test_another_writers_recording(tmp_path: Path) -> None:
    # No captures (frequency 0), no extensions: the metadata file is left byte for byte.
    base = tmp_path / "x"
    recording(base, {"core:datatype": "ri8", "core:sample_rate": 4}, b"\x01\x02")
    meta = base.with_suffix(".sigmf-meta").read_bytes()
    append_sigmf(base, Signal(np.array([0.5, -1.0, 127 / 128]), 4.0))
    assert files(base) == (meta, b"\x01\x02\x40\x80\x7f")


def test_samples_join_the_last_capture(tmp_path: Path) -> None:
    base = tmp_path / "x"
    caps = [{"core:sample_start": k, "core:frequency": 5.0} for k in (0, 2)]
    recording(base, {"core:datatype": "rf32_le", "core:sample_rate": 10}, bytes(12), captures=caps)
    append_sigmf(base, Signal(np.array([0.25, 0.5]), 10.0, center_frequency=5.0))
    segs = read_sigmf_captures(base)
    assert [len(s) for s in segs] == [2, 3]
    assert segs[1].samples.tolist() == [0.0, 0.25, 0.5]


def test_annotations_and_time_origin_stay(tmp_path: Path) -> None:
    base = tmp_path / "x"
    write_sigmf_channels(base, chans(4, 2, 5, False, time_origin=1.0, metadata=MD), "rf32_le")
    append_sigmf(base, chans(3, 2, 6, False, time_origin=-7.0, units="A", metadata={"k": 1}))
    got = read_sigmf_channels(base)
    assert len(got[0]) == 7
    assert got[0].time_origin == 1.0
    assert got[0].units is None
    assert got[0].metadata == {**MD, "core:annotations": [{"core:sample_start": 1}]}


def real(x: list[float], rate: float = 1000.0, cf: float = 2e6) -> Signal:
    return Signal(np.array(x), rate, center_frequency=cf)


BAD_CHANNELS: list[tuple[Any, str]] = [
    ([real([0.1])], "2 channels"),
    ([real([0.1])] * 3, "2 channels"),
    ([real([0.1]), real([0.1, 0.2])], "same length"),
    ([real([0.1], rate=1001.0)] * 2, "sample rate"),
    ([real([0.1], cf=2e6 + 1)] * 2, "center frequency"),
    ([Signal(np.array([0.1j]), 1000.0, center_frequency=2e6)] * 2, "needs real"),
    ([real([0.1]), Signal(np.array([0.1j]), 1000.0, center_frequency=2e6)], "one kind"),
    ([real([1.0])] * 2, "range"),
    ([], "non-empty"),
    ([np.array([0.1])] * 2, "non-empty"),
]


@pytest.mark.parametrize(("channels", "match"), BAD_CHANNELS)
def test_bad_channels_leave_the_recording_alone(tmp_path: Path, channels: Any, match: str) -> None:
    base = tmp_path / "x"
    write_sigmf_channels(base, chans(3, 2, 7, False), "ri16_le")
    before = files(base)
    with pytest.raises(ValueError, match=match):
        append_sigmf(base, channels)
    assert files(base) == before


def test_real_samples_into_a_complex_recording(tmp_path: Path) -> None:
    base = tmp_path / "x"
    write_sigmf_channels(base, chans(2, 1, 8, True), "cf32_le")
    before = files(base)
    with pytest.raises(ValueError, match="complex"):
        append_sigmf(base, real([0.5]))
    assert files(base) == before


BAD_RECORDINGS: list[tuple[dict[str, Any], bytes, dict[str, Any], str]] = [
    ({"core:datatype": "rf32_le", "core:sample_rate": 10, "core:sha512": "00"}, b"", {}, "sha512"),
    (
        {"core:datatype": "rf32_le", "core:sample_rate": 10},
        b"",
        {"captures": [{"core:sample_start": 0, "core:frequency": 1.0}, {"core:sample_start": 0}]},
        "different frequencies",
    ),
    ({"core:datatype": "rf32_le", "core:sample_rate": 10}, bytes(3), {}, "whole number"),
    (
        {"core:datatype": "rf32_le", "core:sample_rate": 10, "core:num_channels": 2},
        bytes(4),
        {},
        "frames",
    ),
    ({"core:datatype": "rf32_le", "core:sample_rate": 10, "core:dataset": "x"}, b"", {}, "dataset"),
    ({"core:datatype": "rf99", "core:sample_rate": 10}, b"", {}, "rf99"),
]


@pytest.mark.parametrize(("glob", "data", "top", "match"), BAD_RECORDINGS)
def test_bad_recordings_are_left_alone(
    tmp_path: Path, glob: dict[str, Any], data: bytes, top: dict[str, Any], match: str
) -> None:
    base = tmp_path / "x"
    recording(base, glob, data, **top)
    before = files(base)
    with pytest.raises(ValueError, match=match):
        append_sigmf(base, real([0.5], rate=10.0, cf=0.0))
    assert files(base) == before


def test_struct_layout(tmp_path: Path) -> None:
    # Two channels of big-endian binary32, frame by frame.
    base = tmp_path / "x"
    recording(
        base, {"core:datatype": "rf32_be", "core:sample_rate": 8, "core:num_channels": 2}, b""
    )
    append_sigmf(base, [real([0.5, 2.0], 8.0, 0.0), real([-1.0, 1e39], 8.0, 0.0)])
    assert files(base)[1] == struct.pack(">4f", 0.5, -1.0, 2.0, np.inf)


def test_sha512_only_in_global(tmp_path: Path) -> None:
    # A core:sha512 key inside signalforge:metadata is the user's data, not the recording's hash.
    base = tmp_path / "x"
    md = {"signalforge:metadata": {"core:sha512": "abc"}}
    recording(base, {"core:datatype": "ri8", "core:sample_rate": 4, **md}, b"\x01")
    append_sigmf(base, Signal(np.array([0.5]), 4.0))
    assert files(base)[1] == b"\x01\x40"
