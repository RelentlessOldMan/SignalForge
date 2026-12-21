"""Reading multi-capture SigMF recordings (conventions: Signal files, Captures; ADR 0097)."""

from __future__ import annotations

import json
import struct
from pathlib import Path
from typing import Any

import numpy as np
import pytest

import signalforge as sf


def _write(path: Path, captures: Any, annotations: Any = (), glob: Any = None, n: int = 6) -> Path:
    g = {"core:datatype": "ri16_le", "core:version": "1.0.0", "core:sample_rate": 8, **(glob or {})}
    doc = {"global": g, "captures": captures, "annotations": list(annotations)}
    (path.parent / f"{path.name}.sigmf-meta").write_text(json.dumps(doc), encoding="utf-8")
    (path.parent / f"{path.name}.sigmf-data").write_bytes(struct.pack(f"<{n}h", *range(1, n + 1)))
    return path


def _codes(s: sf.Signal) -> list[float]:
    return list(s.samples * 32768)


def test_segments_split_at_each_start(tmp_path: Path) -> None:
    caps = [{"core:sample_start": 0, "core:frequency": 1e6}, {"core:sample_start": 1}]
    caps.append({"core:sample_start": 4, "core:frequency": -5.5})
    segs = sf.read_sigmf_captures(_write(tmp_path / "s", caps, glob={"signalforge:time_origin": 2}))
    assert [_codes(s) for s in segs] == [[1], [2, 3, 4], [5, 6]]
    assert [s.center_frequency for s in segs] == [1e6, 0.0, -5.5]
    assert [s.time_origin for s in segs] == [2.0, 2 + 1 / 8, 2 + 4 / 8]
    assert all(s.sample_rate == 8 for s in segs)


def test_annotations_are_rebased_into_their_segment(tmp_path: Path) -> None:
    caps = [{"core:sample_start": 0}, {"core:sample_start": 3}]
    spans = [
        {"core:sample_start": 2, "core:sample_count": 4, "x:k": [1]},
        {"core:sample_start": 3, "core:label": "edge"},
        {"core:sample_start": 9},
    ]
    a, b = sf.read_sigmf_captures(_write(tmp_path / "a", caps, spans))
    assert a.metadata["core:annotations"] == [spans[0]]
    assert b.metadata["core:annotations"] == [
        {"core:sample_start": 0, "core:label": "edge"},
        {"core:sample_start": 6},
    ]


def test_a_segment_without_annotations_has_no_key(tmp_path: Path) -> None:
    caps = [{"core:sample_start": 0}, {"core:sample_start": 3}]
    a, b = sf.read_sigmf_captures(_write(tmp_path / "k", caps, [{"core:sample_start": 4}]))
    assert "core:annotations" not in a.metadata
    assert b.metadata["core:annotations"] == [{"core:sample_start": 1}]


def test_segments_share_no_metadata(tmp_path: Path) -> None:
    caps = [{"core:sample_start": 0}, {"core:sample_start": 3}]
    a, b = sf.read_sigmf_captures(_write(tmp_path / "m", caps, glob={"x:tags": ["t"]}))
    a.metadata["x:tags"].append("changed")
    assert b.metadata["x:tags"] == ["t"]


def test_no_captures_is_one_segment(tmp_path: Path) -> None:
    [s] = sf.read_sigmf_captures(_write(tmp_path / "n", []))
    assert (_codes(s), s.center_frequency, s.time_origin) == ([1, 2, 3, 4, 5, 6], 0.0, 0.0)


def test_a_segment_round_trips_through_write_sigmf(tmp_path: Path) -> None:
    caps: list[dict[str, Any]] = [{"core:sample_start": 0, "core:frequency": 1.0}]
    caps.append({"core:sample_start": 2})
    caps[1]["core:frequency"] = 2.0
    seg = sf.read_sigmf_captures(_write(tmp_path / "w", caps))[1]
    sf.write_sigmf(tmp_path / "seg", seg)
    back = sf.read_sigmf(tmp_path / "seg")
    np.testing.assert_array_equal(back.samples, seg.samples)
    assert (back.center_frequency, back.time_origin) == (2.0, 2 / 8)


def test_read_sigmf_names_the_capture_reader(tmp_path: Path) -> None:
    caps = [{"core:sample_start": 0, "core:frequency": 1.0}, {"core:sample_start": 2}]
    with pytest.raises(ValueError, match="read_sigmf_captures"):
        sf.read_sigmf(_write(tmp_path / "r", caps))


@pytest.mark.parametrize(
    ("captures", "glob"),
    [
        ([{"core:sample_start": 2}], {}),
        ([{"core:sample_start": 0}, {"core:sample_start": 3}, {"core:sample_start": 3}], {}),
        ([{"core:sample_start": 0}, {"core:sample_start": 4}, {"core:sample_start": 3}], {}),
        ([{"core:sample_start": 0}, {"core:sample_start": 7}], {}),
        ([{"core:sample_start": 0}, {}], {}),
        ([{"core:sample_start": 0}, {"core:sample_start": "3"}], {}),
        ([{"core:sample_start": 0}, {"core:sample_start": True}], {}),
        ([{"core:sample_start": 0}], {"core:num_channels": 2}),
        ([{"core:sample_start": 0, "core:header_bytes": 2}], {}),
    ],
)
def test_bad_captures_are_rejected(tmp_path: Path, captures: Any, glob: Any) -> None:
    with pytest.raises(ValueError):
        sf.read_sigmf_captures(_write(tmp_path / "b", captures, glob=glob))


def test_a_start_at_the_end_is_an_empty_last_segment(tmp_path: Path) -> None:
    caps = [{"core:sample_start": 0}, {"core:sample_start": 6}]
    a, b = sf.read_sigmf_captures(_write(tmp_path / "e", caps, [{"core:sample_start": 6}]))
    assert (len(a.samples), len(b.samples), b.time_origin) == (6, 0, 6 / 8)
    assert b.metadata["core:annotations"] == [{"core:sample_start": 0}]


def test_a_zero_rate_is_a_value_error(tmp_path: Path) -> None:
    # The segment's time origin divided by the rate before Signal could reject it.
    path = _write(tmp_path / "z", [{"core:sample_start": 0}], glob={"core:sample_rate": 0})
    with pytest.raises(ValueError, match="sample_rate"):
        sf.read_sigmf_captures(path)


_THREE = [
    {"core:sample_start": 0, "core:frequency": 1.0},
    {"core:sample_start": 2, "core:frequency": 2.0},
    {"core:sample_start": 4, "core:frequency": 3.0},
]
_MARKS = [{"core:sample_start": k} for k in (1, 3, 4, 5, 9)]


def _ranged(tmp_path: Path, start: int, count: int | None) -> list[sf.Signal]:
    path = _write(tmp_path / "r", _THREE, _MARKS, glob={"signalforge:time_origin": 2})
    return sf.read_sigmf_captures(path, start=start, count=count)


def _starts(s: sf.Signal) -> list[int]:
    return [x["core:sample_start"] for x in s.metadata.get("core:annotations", [])]


def test_a_range_cuts_the_captures_it_reaches(tmp_path: Path) -> None:
    segs = _ranged(tmp_path, 1, 2)
    assert [_codes(s) for s in segs] == [[2], [3]]
    assert [s.center_frequency for s in segs] == [1.0, 2.0]
    assert [s.time_origin for s in segs] == [2 + 1 / 8, 2 + 2 / 8]
    assert [_starts(s) for s in segs] == [[0], []]


def test_a_range_to_the_end_keeps_annotations_past_it(tmp_path: Path) -> None:
    segs = _ranged(tmp_path, 3, None)
    assert [_codes(s) for s in segs] == [[4], [5, 6]]
    assert [s.center_frequency for s in segs] == [2.0, 3.0]
    assert [s.time_origin for s in segs] == [2 + 3 / 8, 2 + 4 / 8]
    assert [_starts(s) for s in segs] == [[0], [0, 1, 5]]


@pytest.mark.parametrize(
    ("start", "count", "codes", "freqs", "marks"),
    [
        (0, 2, [[1, 2]], [1.0], [[1]]),
        (2, 0, [[]], [2.0], [[]]),
        (6, None, [[]], [3.0], [[3]]),
        (0, None, [[1, 2], [3, 4], [5, 6]], [1.0, 2.0, 3.0], [[1], [1], [0, 1, 5]]),
        (4, 9, [[5, 6]], [3.0], [[0, 1, 5]]),
    ],
)
def test_range_edges(
    tmp_path: Path,
    start: int,
    count: int | None,
    codes: list[list[int]],
    freqs: list[float],
    marks: list[list[int]],
) -> None:
    segs = _ranged(tmp_path, start, count)
    assert [_codes(s) for s in segs] == codes
    assert [s.center_frequency for s in segs] == freqs
    assert [_starts(s) for s in segs] == marks


def test_a_segment_time_origin_counts_from_the_file_start(tmp_path: Path) -> None:
    # 1.5 + 2/1000 is not (1.5 + 1/1000) + 1/1000 in doubles
    glob = {"core:sample_rate": 1000, "signalforge:time_origin": 1.5}
    path = _write(tmp_path / "t", _THREE[:2], glob=glob)
    segs = sf.read_sigmf_captures(path, start=1, count=2)
    assert [s.time_origin for s in segs] == [1.5 + 1 / 1000, 1.5 + 2 / 1000]
    assert segs[1].time_origin != (1.5 + 1 / 1000) + 1 / 1000


@pytest.mark.parametrize(("start", "count"), [(7, None), (-1, None), (0, -1), (1.0, None)])
def test_a_bad_range_is_a_value_error(tmp_path: Path, start: Any, count: Any) -> None:
    with pytest.raises(ValueError):
        _ranged(tmp_path, start, count)


def test_captures_are_checked_whatever_the_range(tmp_path: Path) -> None:
    path = _write(tmp_path / "p", [{"core:sample_start": 0}, {"core:sample_start": 7}])
    with pytest.raises(ValueError, match="past the last of 6"):
        sf.read_sigmf_captures(path, start=0, count=1)
