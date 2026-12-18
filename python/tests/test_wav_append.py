"""Appending samples to a WAV file (conventions: Signal files, WAV, Appending; ADR 0958)."""

from __future__ import annotations

import struct
from pathlib import Path

import numpy as np
import pytest

from signalforge import Signal, append_wav, read_wav, read_wav_cues, read_wav_info, write_wav

FORMATS = ["u8", "i16", "i24", "i32", "f32", "f64"]
INFO = {"INAM": "take", "ICMT": "odd"}


def sig(x: list[float] | list[complex], rate: float) -> Signal:
    return Signal(np.asarray(x), rate)


def chans(n: int, nch: int, seed: int, rate: float = 8000.0) -> list[Signal]:
    rng = np.random.default_rng(seed)
    return [Signal(rng.uniform(-0.9, 0.9, n), rate) for _ in range(nch)]


def joined(*parts: list[Signal]) -> list[Signal]:
    return [
        Signal(np.concatenate([p[c].samples for p in parts]), parts[0][0].sample_rate)
        for c in range(len(parts[0]))
    ]


@pytest.mark.parametrize("fmt", FORMATS)
@pytest.mark.parametrize("nch", [1, 3])
@pytest.mark.parametrize("tags", [False, True])
def test_append_gives_the_bytes_of_one_write(
    tmp_path: Path, fmt: str, nch: int, tags: bool
) -> None:
    # odd frame counts, so a one-byte-per-frame file changes its pad byte each time
    a, b, c, e = chans(3, nch, 1), chans(4, nch, 2), chans(5, nch, 3), chans(0, nch, 4)
    info = INFO if tags else None
    cues = [(1, 2, "first"), (3, 0, "")] if tags else None
    path, whole = tmp_path / "a.wav", tmp_path / "w.wav"
    write_wav(path, a, fmt, info=info, cues=cues)
    append_wav(path, b)
    append_wav(path, e)
    append_wav(path, c if nch > 1 else c[0])
    write_wav(whole, joined(a, b, c), fmt, info=info, cues=cues)
    assert path.read_bytes() == whole.read_bytes()


def foreign(fmt_body: bytes, data: bytes, before: bytes = b"", after: bytes = b"") -> bytes:
    def chunk(cid: bytes, body: bytes) -> bytes:
        return cid + struct.pack("<I", len(body)) + body + b"\0" * (len(body) % 2)

    body = b"WAVE" + chunk(b"fmt ", fmt_body) + before + chunk(b"data", data) + after
    return b"RIFF" + struct.pack("<I", 0) + body  # a wrong RIFF size: the reader ignores it


GUID = b"\x00\x00\x00\x00\x10\x00\x80\x00\x00\xaa\x00\x38\x9b\x71"


def test_other_layouts(tmp_path: Path) -> None:
    path = tmp_path / "x.wav"
    # extensible 16-bit PCM, stereo, an unknown chunk and a PCM fact chunk before data, an odd
    # unknown chunk after it
    ext = struct.pack("<HHIIHHHHI", 0xFFFE, 2, 1000, 4000, 4, 16, 22, 16, 3) + b"\x01\x00" + GUID
    before = b"junk" + struct.pack("<I", 3) + b"abc\0" + b"fact" + struct.pack("<I", 4) + bytes(4)
    after = b"zzzz" + struct.pack("<I", 1) + b"q\0"
    data = struct.pack("<4h", 1, -2, 3, -4)
    path.write_bytes(foreign(ext, data, before, after))
    append_wav(path, [sig([0.5], 1000.0), sig([-0.25], 1000.0)])
    raw = path.read_bytes()
    new = data + struct.pack("<2h", 16384, -8192)
    want = foreign(ext, new, before[:12] + b"fact" + struct.pack("<II", 4, 3), after)
    want = want[:4] + struct.pack("<I", len(want) - 8) + want[8:]
    assert raw == want
    # mono u8 whose odd data has no pad at the end of the file
    pcm8 = struct.pack("<HHIIHH", 1, 1, 8, 8, 1, 8)
    path.write_bytes(foreign(pcm8, b"\x80\x90\xa0")[:-1])
    append_wav(path, sig([-1.0, 0.5], 8.0))
    want = foreign(pcm8, b"\x80\x90\xa0\x00\xc0")
    assert path.read_bytes() == want[:4] + struct.pack("<I", len(want) - 8) + want[8:]
    # a fact chunk shorter than 4 bytes is left alone
    f32 = struct.pack("<HHIIHHH", 3, 1, 8, 32, 4, 32, 0)
    short = b"fact" + struct.pack("<I", 2) + b"\x07\x07"
    path.write_bytes(foreign(f32, b"", short))
    append_wav(path, sig([0.5], 8.0))
    want = foreign(f32, struct.pack("<f", 0.5), short)
    assert path.read_bytes() == want[:4] + struct.pack("<I", len(want) - 8) + want[8:]


def test_cues_and_tags_survive(tmp_path: Path) -> None:
    path = tmp_path / "x.wav"
    write_wav(path, chans(5, 2, 7), "i24", info=INFO, cues=[(2, 3, "region")])
    append_wav(path, chans(6, 2, 8))
    assert read_wav_info(path) == INFO
    assert read_wav_cues(path) == [(2, 3, "region")]
    assert len(read_wav(path)[0]) == 11


@pytest.mark.parametrize(
    ("channels", "match"),
    [
        ([sig([0.1], 8000.0)], "2 channels"),
        ([sig([0.1], 8000.0)] * 3, "2 channels"),
        ([sig([0.1], 8001.0)] * 2, "sample rate"),
        ([sig([0.1], 8000.0), sig([0.1, 0.2], 8000.0)], "same sample rate and length"),
        ([sig([0.1j], 8000.0)] * 2, "real"),
        ([sig([1.0], 8000.0)] * 2, "outside the range"),
        ([sig([np.nan], 8000.0)] * 2, "non-finite"),
        ([], "non-empty"),
        ("x", "non-empty"),
    ],
)
def test_bad_channels_leave_the_file_alone(tmp_path: Path, channels: object, match: str) -> None:
    path = tmp_path / "x.wav"
    write_wav(path, chans(3, 2, 5), "i16", info=INFO)
    before = path.read_bytes()
    with pytest.raises(ValueError, match=match):
        append_wav(path, channels)  # type: ignore[arg-type]
    assert path.read_bytes() == before


@pytest.mark.parametrize(
    ("raw", "match"),
    [
        (b"RIFX" + bytes(8), "RIFF WAVE"),
        (foreign(struct.pack("<HHIIHH", 1, 1, 8, 16, 2, 16), b"\0\0\0"), "whole number"),
        (foreign(struct.pack("<HHIIHH", 2, 1, 8, 16, 2, 16), b""), "format 2"),
        (b"RIFF" + bytes(4) + b"WAVE" + b"fmt " + struct.pack("<I", 16), "past the end"),
    ],
)
def test_bad_files_are_left_alone(tmp_path: Path, raw: bytes, match: str) -> None:
    path = tmp_path / "x.wav"
    path.write_bytes(raw)
    with pytest.raises(ValueError, match=match):
        append_wav(path, sig([0.0], 8.0))
    assert path.read_bytes() == raw


def test_sizes_past_32_bits(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    import signalforge.files as files

    path = tmp_path / "x.wav"
    write_wav(path, sig([0.0] * 10, 8.0), "i16")
    before = path.read_bytes()
    # the RIFF size of this file after appending 5 frames is 36 + 30 = 66; data size is 30
    monkeypatch.setattr(files, "_U32", 65)
    with pytest.raises(ValueError, match="too many samples"):
        append_wav(path, sig([0.0] * 5, 8.0))
    assert path.read_bytes() == before
    monkeypatch.setattr(files, "_U32", 66)
    append_wav(path, sig([0.0] * 5, 8.0))
    assert len(read_wav(path)[0]) == 15
