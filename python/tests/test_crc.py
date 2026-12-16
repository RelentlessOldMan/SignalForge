"""CRCs in the Rocksoft model (conventions: CRCs; ADR 0906)."""

import binascii
import zlib

import numpy as np
import pytest

import signalforge as sf


def _bits(data: bytes) -> list[int]:
    return [(byte >> (7 - i)) & 1 for byte in data for i in range(8)]


def _value(bits: np.ndarray) -> int:
    return int("".join(str(int(b)) for b in bits), 2)


def test_by_hand() -> None:
    # 11010011101100 000 divided by 1011 leaves 100
    got = sf.crc([1, 1, 0, 1, 0, 0, 1, 1, 1, 0, 1, 1, 0, 0], 3, 0b011)
    assert got.dtype == np.uint8
    assert got.tolist() == [1, 0, 0]
    assert sf.crc([], 8, 0x07, init=0xA5).tolist() == [1, 0, 1, 0, 0, 1, 0, 1]


@pytest.mark.parametrize(
    ("w", "poly", "init", "ri", "ro", "xo", "check"),
    [
        (3, 0x3, 0x0, False, False, 0x7, 0x4),
        (5, 0x05, 0x1F, True, True, 0x1F, 0x19),
        (8, 0x07, 0x00, False, False, 0x00, 0xF4),
        (16, 0x8005, 0x0000, True, True, 0x0000, 0xBB3D),
        (16, 0x1021, 0xFFFF, False, False, 0x0000, 0x29B1),
        (32, 0x04C11DB7, 0xFFFFFFFF, True, True, 0xFFFFFFFF, 0xCBF43926),
        (32, 0x1EDC6F41, 0xFFFFFFFF, True, True, 0xFFFFFFFF, 0xE3069283),
        (64, 0x42F0E1EBA9EA3693, 0, False, False, 0, 0x6C40DF5F0B497347),
        (64, 0x42F0E1EBA9EA3693, 2**64 - 1, True, True, 2**64 - 1, 0x995DC9BBDF1939FA),
    ],
)
def test_published_check_values(
    w: int, poly: int, init: int, ri: bool, ro: bool, xo: int, check: int
) -> None:
    # the CRC of the ASCII string 123456789 in the CRC catalogue
    got = sf.crc(_bits(b"123456789"), w, poly, init=init, reflect_in=ri, reflect_out=ro, xor_out=xo)
    assert len(got) == w
    assert _value(got) == check


def test_zlib_and_binascii() -> None:
    rng = np.random.default_rng(906)
    for n in range(0, 60, 7):
        d = rng.integers(0, 256, n, dtype=np.uint8).tobytes()
        b = _bits(d)
        crc32 = sf.crc(
            b, 32, 0x04C11DB7, init=2**32 - 1, reflect_in=True, reflect_out=True, xor_out=2**32 - 1
        )
        assert _value(crc32) == zlib.crc32(d)
        assert _value(sf.crc(b, 16, 0x1021)) == binascii.crc_hqx(d, 0)
        assert _value(sf.crc(b, 16, 0x1021, init=0xFFFF)) == binascii.crc_hqx(d, 0xFFFF)


def test_appended_crc_leaves_zero() -> None:
    # with init and xor_out 0 and no reflection, the message followed by its CRC divides exactly
    rng = np.random.default_rng(1)
    for w, poly in ((8, 0x07), (24, 0x864CFB), (64, 0x42F0E1EBA9EA3693)):
        m = rng.integers(0, 2, 101)
        c = sf.crc(m, w, poly)
        assert not sf.crc(np.concatenate([m, c]), w, poly).any()


def test_detects_every_single_bit_error() -> None:
    m = [1, 0, 1, 1, 0, 0, 1, 0] * 4
    ref = sf.crc(m, 16, 0x1021, init=0xFFFF).tolist()
    for i in range(len(m)):
        e = list(m)
        e[i] ^= 1
        assert sf.crc(e, 16, 0x1021, init=0xFFFF).tolist() != ref


def test_bool_and_int_bits_alike() -> None:
    m = [True, False, True, True, False, True, False, False, True]
    assert sf.crc(m, 5, 0x05).tolist() == sf.crc([int(v) for v in m], 5, 0x05).tolist()


@pytest.mark.parametrize(
    ("kw", "what"),
    [
        ({"bits": [0, 2], "width": 8, "poly": 7}, "bits"),
        ({"bits": [[0, 1]], "width": 8, "poly": 7}, "bits"),
        ({"bits": [0.5], "width": 8, "poly": 7}, "bits"),
        ({"bits": [1], "width": 0, "poly": 0}, "width"),
        ({"bits": [1], "width": 65, "poly": 1}, "width"),
        ({"bits": [1], "width": 8.0, "poly": 7}, "width"),
        ({"bits": [1], "width": True, "poly": 1}, "width"),
        ({"bits": [1], "width": 8, "poly": 256}, "poly"),
        ({"bits": [1], "width": 8, "poly": -1}, "poly"),
        ({"bits": [1], "width": 8, "poly": 7.0}, "poly"),
        ({"bits": [1], "width": 8, "poly": 7, "init": 256}, "init"),
        ({"bits": [1], "width": 8, "poly": 7, "init": -1}, "init"),
        ({"bits": [1], "width": 3, "poly": 3, "xor_out": 8}, "xor_out"),
        ({"bits": [1], "width": 3, "poly": 3, "xor_out": None}, "xor_out"),
        ({"bits": [1, 0, 1], "width": 8, "poly": 7, "reflect_in": True}, "reflect_in"),
        ({"bits": [1] * 12, "width": 8, "poly": 7, "reflect_in": True}, "reflect_in"),
        ({"bits": [3], "width": 0, "poly": 0}, "bits"),
        ({"bits": [1], "width": 0, "poly": 9}, "width"),
    ],
)
def test_bad_arguments(kw: dict[str, object], what: str) -> None:
    with pytest.raises(ValueError, match=f"^{what}"):
        sf.crc(**kw)  # type: ignore[arg-type]
