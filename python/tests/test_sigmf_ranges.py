"""Range reads of SigMF recordings (ADR 0956)."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
import pytest

import signalforge as sf

MARKS: list[dict[str, Any]] = [
    {"core:sample_start": 0, "core:sample_count": 9, "core:label": "a"},
    {"core:sample_start": 2, "core:label": "b"},
    {"core:sample_start": 4, "core:label": "c"},
    {"core:sample_start": 7, "core:label": "past"},
]


def _write(tmp_path: Path, channels: int = 2) -> tuple[Path, np.ndarray]:
    x = (np.arange(5 * channels).reshape(channels, 5) + 1j) / 64.0
    sigs = [sf.Signal(row, 8.0, time_origin=0.5, metadata={"core:annotations": MARKS}) for row in x]
    path = tmp_path / "r"
    sf.write_sigmf_channels(path, sigs, "ci16_le")
    return path, x


@pytest.mark.parametrize(
    ("start", "count", "rows", "kept"),
    [(0, None, slice(0, 5), [0, 1, 2, 3]), (1, 3, slice(1, 4), [1]),
     (2, 2, slice(2, 4), [1]), (2, None, slice(2, 5), [1, 2, 3]), (4, 9, slice(4, 5), [2, 3]),
     (5, None, slice(5, 5), [3]), (1, 0, slice(1, 1), []), (0, 2, slice(0, 2), [0])],
)  # fmt: skip
def test_range_reads_the_samples(
    tmp_path: Path, start: int, count: int | None, rows: slice, kept: list[int]
) -> None:
    path, x = _write(tmp_path)
    marks = [{**MARKS[i], "core:sample_start": MARKS[i]["core:sample_start"] - start} for i in kept]
    got = sf.read_sigmf_channels(path, start=start, count=count)
    assert len(got) == 2
    for c in range(2):
        assert got[c].samples.tolist() == x[c, rows].tolist()
        assert got[c].time_origin == 0.5 + start / 8.0
        assert got[c].metadata.get("core:annotations", []) == marks
    (tmp_path / "one").mkdir()
    one, _ = _write(tmp_path / "one", 1)
    r = sf.read_sigmf(one, start=start, count=count)
    assert r.samples.tolist() == x[0, rows].tolist()
    assert r.time_origin == 0.5 + start / 8.0
    assert r.metadata.get("core:annotations", []) == marks


@pytest.mark.parametrize(
    ("start", "count", "match"),
    [(-1, None, "start"), (1.0, None, "start"), (True, None, "start"), (0, -1, "count"),
     (0, 2.0, "count"), (6, None, "past"), (6, 0, "past")],
)  # fmt: skip
def test_bad_ranges(tmp_path: Path, start: object, count: object, match: str) -> None:
    path, _ = _write(tmp_path)
    with pytest.raises(ValueError, match=match):
        sf.read_sigmf_channels(path, start=start, count=count)  # type: ignore[arg-type]


def test_zero_rate_is_rejected_by_value(tmp_path: Path) -> None:
    path, _ = _write(tmp_path)
    meta = Path(str(path) + ".sigmf-meta")
    text = meta.read_text(encoding="utf-8")
    meta.write_text(text.replace('"core:sample_rate": 8.0', '"core:sample_rate": 0'), "utf-8")
    with pytest.raises(ValueError, match="sample_rate"):
        sf.read_sigmf_channels(path, start=1)


def test_whole_file_checked_whatever_the_range(tmp_path: Path) -> None:
    path, _ = _write(tmp_path)
    data = Path(str(path) + ".sigmf-data")
    data.write_bytes(data.read_bytes()[:-4])  # one sample short of whole frames
    with pytest.raises(ValueError, match="frames"):
        sf.read_sigmf_channels(path, start=0, count=1)
    data.write_bytes(data.read_bytes() + b"\0")  # a partial sample
    with pytest.raises(ValueError, match="whole number"):
        sf.read_sigmf_channels(path, start=0, count=0)
