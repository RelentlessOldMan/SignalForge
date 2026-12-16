"""Writes vectors/cases/crc.json from first principles, using only the Python standard library.
It does not import NumPy or SignalForge.

- crc: the CRC of a bit string in the Rocksoft model (Williams, "A painless guide to CRC error
  detection algorithms", 1993): width W, polynomial P (without its x^W term), init, reflect_in,
  reflect_out, xor_out (conventions: CRCs; ADR 0906). The result is W bits, MSB first.

Expected values come from polynomial division, not a shift register: with the message bits
m_0 .. m_{L-1} (each byte's bits reversed first when reflect_in) read as M(x) with m_0 the highest
power, the register is (M(x) x^W + init(x) x^L) mod (x^W + P(x)), computed on Python integers;
then its W bits reversed when reflect_out, then XOR xor_out. The generator checks that division
against independent references: zlib.crc32 (CRC-32) and binascii.crc_hqx (CRC-16/XMODEM and
CRC-16/IBM-3740) on random byte strings, and the published check values (the CRC of the ASCII
string "123456789") of every named parameter set it uses.

Run from the repo root: python vectors/generators/crc.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import binascii
import json
import pathlib
import random
import sys
import zlib

cases = []
CHECK = b"123456789"


def bits_of(data):
    """Bytes to bits, MSB first within each byte."""
    return [(byte >> (7 - i)) & 1 for byte in data for i in range(8)]


def reflect(v, w):
    return int(format(v, f"0{w}b")[::-1], 2)


def crc_int(bits, w, poly, init=0, ref_in=False, ref_out=False, xor_out=0):
    """The CRC as an integer, by polynomial division over GF(2)."""
    if ref_in:
        bits = [b for i in range(0, len(bits), 8) for b in bits[i : i + 8][::-1]]
    m = int("".join(map(str, bits)) or "0", 2)
    r = (m << w) ^ (init << len(bits))
    p = (1 << w) | poly
    while r.bit_length() > w:
        r ^= p << (r.bit_length() - w - 1)
    if ref_out:
        r = reflect(r, w)
    return r ^ xor_out


def out_bits(v, w):
    return [(v >> (w - 1 - i)) & 1 for i in range(w)]


# the independent references: zlib and binascii, on random strings of 0 to 40 bytes
rng = random.Random(906)
for _ in range(300):
    d = bytes(rng.randrange(256) for _ in range(rng.randrange(41)))
    assert crc_int(
        bits_of(d), 32, 0x04C11DB7, 0xFFFFFFFF, True, True, 0xFFFFFFFF
    ) == zlib.crc32(d)
    assert crc_int(bits_of(d), 16, 0x1021) == binascii.crc_hqx(d, 0)
    assert crc_int(bits_of(d), 16, 0x1021, 0xFFFF) == binascii.crc_hqx(d, 0xFFFF)

# named parameter sets: (width, poly, init, reflect_in, reflect_out, xor_out, published check)
NAMED = {
    "crc3_gsm": (3, 0x3, 0x0, False, False, 0x7, 0x4),
    "crc5_usb": (5, 0x05, 0x1F, True, True, 0x1F, 0x19),
    "crc8_smbus": (8, 0x07, 0x00, False, False, 0x00, 0xF4),
    "crc16_arc": (16, 0x8005, 0x0000, True, True, 0x0000, 0xBB3D),
    "crc16_modbus": (16, 0x8005, 0xFFFF, True, True, 0x0000, 0x4B37),
    "crc16_xmodem": (16, 0x1021, 0x0000, False, False, 0x0000, 0x31C3),
    "crc16_ibm_3740": (16, 0x1021, 0xFFFF, False, False, 0x0000, 0x29B1),
    "crc32_iso_hdlc": (32, 0x04C11DB7, 0xFFFFFFFF, True, True, 0xFFFFFFFF, 0xCBF43926),
    "crc32_iscsi": (32, 0x1EDC6F41, 0xFFFFFFFF, True, True, 0xFFFFFFFF, 0xE3069283),
    "crc64_ecma_182": (64, 0x42F0E1EBA9EA3693, 0, False, False, 0, 0x6C40DF5F0B497347),
    "crc64_xz": (
        64,
        0x42F0E1EBA9EA3693,
        2**64 - 1,
        True,
        True,
        2**64 - 1,
        0x995DC9BBDF1939FA,
    ),
}
for name, (w, poly, init, ri, ro, xo, check) in NAMED.items():
    assert crc_int(bits_of(CHECK), w, poly, init, ri, ro, xo) == check, name


def args(bits, w, poly, init, ri, ro, xo):
    a = {"bits": bits, "width": w, "poly": poly}
    if init:
        a["init"] = init
    if ri:
        a["reflect_in"] = True
    if ro:
        a["reflect_out"] = True
    if xo:
        a["xor_out"] = xo
    return a


def case(cid, bits, w, poly, source, init=0, ri=False, ro=False, xo=0):
    v = crc_int(bits, w, poly, init, ri, ro, xo)
    cases.append(
        {
            "id": f"crc.{cid}",
            "op": "crc",
            "args": args(bits, w, poly, init, ri, ro, xo),
            "expected": out_bits(v, w),
            "tol": {"abs": 0, "rel": 0},
            "source": source,
        }
    )


def err(cid, a, source):
    cases.append(
        {
            "id": f"crc.{cid}",
            "op": "crc",
            "args": a,
            "error": "invalid_argument",
            "source": source,
        }
    )


case(
    "by_hand_14_bits",
    [1, 1, 0, 1, 0, 0, 1, 1, 1, 0, 1, 1, 0, 0],
    3,
    0b011,
    "by hand: 11010011101100 000 divided by 1011 leaves 100 (long division over GF(2))",
)
case(
    "by_hand_one_bit",
    [1],
    1,
    1,
    "by hand: x / (x + 1) leaves 1, the parity of the bits",
)
case(
    "by_hand_parity",
    [1, 0, 1, 1, 0, 1, 1],
    1,
    1,
    "by hand: width 1, poly 1 is even parity: five ones give 1",
)
case("empty_init", [], 8, 0x07, "by hand: no bits leave init itself, 0xA5", init=0xA5)
case(
    "empty_all",
    [],
    16,
    0x8005,
    "by hand: no bits leave init 0x1234, reflected to 0x2C48, XOR 0x00FF gives 0x2CB7",
    init=0x1234,
    ri=True,
    ro=True,
    xo=0x00FF,
)
for name, (w, poly, init, ri, ro, xo, check) in NAMED.items():
    case(
        f"{name}_check",
        bits_of(CHECK),
        w,
        poly,
        f"the published check value 0x{check:X} of {name.upper().replace('_', '-')} for "
        "the ASCII string 123456789; polynomial division gives the same",
        init,
        ri,
        ro,
        xo,
    )
d = bytes(rng.randrange(256) for _ in range(23))
case(
    "crc32_random",
    bits_of(d),
    32,
    0x04C11DB7,
    f"zlib.crc32 of the bytes {d.hex()}, and polynomial division",
    0xFFFFFFFF,
    True,
    True,
    0xFFFFFFFF,
)
case(
    "crc16_xmodem_random",
    bits_of(d),
    16,
    0x1021,
    f"binascii.crc_hqx(0) of the bytes {d.hex()}, and polynomial division",
)
b = [rng.randrange(2) for _ in range(77)]
case(
    "odd_bits_crc24",
    b,
    24,
    0x864CFB,
    "polynomial division of 77 bits (not whole bytes) by "
    "x^24 + 0x864CFB, init 0xB704CE, no reflection",
    init=0xB704CE,
)
case(
    "reflect_out_only",
    bits_of(b"\x01\x80"),
    7,
    0x09,
    "polynomial division, the result reflected but not the input",
    ro=True,
)
case(
    "reflect_in_only",
    bits_of(b"\x01\x80"),
    7,
    0x09,
    "polynomial division of the input with each byte reversed, the result not",
    ri=True,
)
case(
    "even_poly",
    bits_of(b"ab"),
    8,
    0x06,
    "polynomial division by x^8 + x^2 + x, a polynomial with no x^0 term",
)
case(
    "poly_zero",
    bits_of(b"ab"),
    4,
    0x0,
    "polynomial division by x^4: the last 4 bits; init times x^16 is 0 mod x^4",
    init=0x9,
)
err("bit_two", {"bits": [0, 2, 1], "width": 8, "poly": 7}, "a bit must be 0 or 1")
err("width_zero", {"bits": [1], "width": 0, "poly": 0}, "width must be at least 1")
err("width_65", {"bits": [1], "width": 65, "poly": 1}, "width above 64 is refused")
err(
    "poly_too_wide",
    {"bits": [1], "width": 8, "poly": 256},
    "poly must be below 2^width",
)
err(
    "init_too_wide",
    {"bits": [1], "width": 8, "poly": 7, "init": 256},
    "init must be below 2^width",
)
err(
    "xor_out_too_wide",
    {"bits": [1], "width": 3, "poly": 3, "xor_out": 8},
    "xor_out must be below 2^width",
)
err(
    "poly_too_wide_63",
    {"bits": [1], "width": 63, "poly": 2**63},
    "poly must be below 2^63",
)
err(
    "reflect_in_partial_byte",
    {"bits": [1, 0, 1], "width": 8, "poly": 7, "reflect_in": True},
    "reflect_in needs whole bytes: 3 bits",
)
err(
    "reflect_in_twelve_bits",
    {"bits": [1, 0, 1, 1, 0, 0, 1, 0, 1, 1, 1, 0], "width": 8, "poly": 7, "reflect_in": True},
    "reflect_in needs whole bytes: 12 bits",
)
err(
    "bits_before_width",
    {"bits": [3], "width": 0, "poly": 0},
    "both bad: bits are checked first",
)
err(
    "width_before_poly",
    {"bits": [1], "width": 0, "poly": 9},
    "both bad: width is checked first",
)

doc = {
    "schema": 1,
    "suite": "crc",
    "description": "CRCs in the Rocksoft model (conventions: CRCs; ADR 0906).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "crc.json"
if "--check" in sys.argv[1:]:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(json.dumps(doc)):
        sys.exit(f"{out} is out of date: run python vectors/generators/crc.py")
    print(f"{out} is up to date")
    sys.exit(0)
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
out.write_text(
    head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n", encoding="utf-8", newline="\n"
)
print(f"wrote {out} ({len(cases)} cases)")
