"""Writes vectors/cases/files.json and the recordings in vectors/files/, using only the standard library.

It does not import NumPy or SignalForge. Bytes come from the struct module; integer codes from
round() (half to even) of x * 2^(b-1), plus 2^(b-1) for unsigned (offset binary, ADR 0058);
float32 values from a struct round trip; binary16 packed by hand with exact rational rounding
(half_bits), checked against struct's "e" format wherever it can pack the value. The recordings'
metadata is written here as literal JSON, some of it laid out the way another tool would.

Run from the repo root: python vectors/generators/files.py [--check]
With --check it writes nothing and exits 1 unless every file matches what it would write.
"""

import json
import math
import pathlib
import struct
import sys
from fractions import Fraction

ROOT = pathlib.Path(__file__).resolve().parents[1]
TOL = {"abs": 0, "rel": 0}
FMT = {"f64": "d", "f32": "f", "i32": "i", "i16": "h", "i8": "b", "u32": "I", "u16": "H", "u8": "B"}


def half_bits(v):
    """IEEE binary16 bits of the float v: one rounding to nearest, ties to even (ADR 0087)."""
    if math.isnan(v):
        return 0x7E00
    sign = 0x8000 if math.copysign(1.0, v) < 0 else 0
    a = Fraction(abs(v)) if math.isfinite(v) else None
    if a is None:
        return sign | 0x7C00
    if a == 0:
        return sign
    e = max(math.floor(math.log2(a)), -14)  # subnormals share exponent -14
    while Fraction(2) ** e > a:  # log2 of a float can be off by one at a power of two
        e -= 1
    while Fraction(2) ** (e + 1) <= a:
        e += 1
    e = max(e, -14)
    m = a / Fraction(2) ** (e - 10)  # the significand in units of the last place
    q, r = divmod(m.numerator, m.denominator)
    if 2 * r > m.denominator or (2 * r == m.denominator and q % 2):
        q += 1
    if q == 2048:  # rounded up to the next binade
        q, e = 1024, e + 1
    if e > 15:
        return sign | 0x7C00
    if q < 1024:  # subnormal
        bits = sign | q
    else:
        bits = sign | (e + 15) << 10 | (q - 1024)
    try:
        assert struct.pack("<e", v) == struct.pack("<H", bits), (v, hex(bits))
    except OverflowError:  # struct refuses what rounds to inf
        assert bits & 0x7FFF == 0x7C00, v
    return bits


def half_value(bits):
    sign = -1.0 if bits & 0x8000 else 1.0
    e, m = (bits >> 10) & 0x1F, bits & 0x3FF
    if e == 31:
        return sign * math.inf if m == 0 else math.nan
    return sign * (m * 2.0**-24 if e == 0 else (1024 + m) * 2.0 ** (e - 25))


def parts(x):
    out = []
    for v in x:
        out += [v.real, v.imag] if isinstance(v, complex) else [v]
    return out


def stored(v, t):
    """The value as the type holds it: the integer code, or the float after rounding."""
    if t[0] in "iu":
        half = 2 ** (int(t[1:]) - 1)
        return round(v * half) + (half if t[0] == "u" else 0)
    if t == "f16":
        return half_value(half_bits(v))
    return struct.unpack("<f", struct.pack("<f", v))[0] if t == "f32" else v


def pack(x, datatype):
    t, order = datatype[1:].split("_") if "_" in datatype else (datatype[1:], "le")
    end = "<" if order == "le" else ">"
    if t == "f16":
        return b"".join(struct.pack(end + "H", half_bits(v)) for v in parts(x))
    return b"".join(struct.pack(end + FMT[t], stored(v, t)) for v in parts(x))


def back(x, datatype):
    """What decoding the packed bytes gives."""
    t = datatype[1:].split("_")[0]
    vals = []
    for v in parts(x):
        if t[0] in "iu":
            half = 2 ** (int(t[1:]) - 1)
            vals.append((stored(v, t) - (half if t[0] == "u" else 0)) / half)
        else:
            vals.append(stored(v, t))
    if datatype[0] == "r":
        return vals
    return {"re": vals[0::2], "im": vals[1::2]}


def arg(x):
    if x and isinstance(x[0], complex):
        return {"re": [v.real for v in x], "im": [v.imag for v in x]}
    return x


REAL = [0.5, -0.25, 0.123456789, -1.0, 0.0, 2.0**-7]
CPLX = [0.5 - 0.25j, 0.123456789 + 1e-3j, -1.0 + 0j]
SRC_ENC = ("struct.pack of each part (f16: half_bits, by hand; integers: round(x * 2^(b-1)), half to even; unsigned "
           "adds 2^(b-1))")
SRC_DEC = ("struct round trip of the same values; integer codes (less 2^(b-1) for unsigned) "
           "divided by 2^(b-1)")

cases = []
for kind, x in (("r", REAL), ("c", CPLX)):
    for t in ("f64", "f32", "f16", "i32", "i16", "i8", "u32", "u16", "u8"):
        for order in ("le", "be") if t[1:] != "8" else ("",):
            dt = f"{kind}{t}_{order}" if order else f"{kind}{t}"
            h = pack(x, dt).hex()
            cases.append({"id": f"encode_samples.{dt}", "op": "encode_samples",
                          "args": {"x": arg(x), "datatype": dt}, "expected": h, "tol": TOL,
                          "source": SRC_ENC})
            cases.append({"id": f"decode_samples.{dt}", "op": "decode_samples",
                          "args": {"data": h, "datatype": dt}, "expected": back(x, dt),
                          "tol": TOL, "source": SRC_DEC})

ties = [2.5 / 128, 3.5 / 128, -2.5 / 128, -0.5 / 128]
cases += [
    {"id": "encode_samples.ri8_ties_to_even", "op": "encode_samples",
     "args": {"x": ties, "datatype": "ri8"}, "expected": "0204fe00", "tol": TOL,
     "source": "by hand: codes 2.5, 3.5, -2.5, -0.5 round half to even to 2, 4, -2, 0"},
    {"id": "encode_samples.ri8_negative_tie", "op": "encode_samples",
     "args": {"x": [-2.5 / 128], "datatype": "ri8"}, "expected": "fe", "tol": TOL,
     "source": "by hand: -2.5 rounds to -2, two's complement 0xfe"},
    {"id": "encode_samples.rf32_overflow_is_inf", "op": "encode_samples",
     "args": {"x": [1e39, -1e39], "datatype": "rf32_le"}, "expected": "0000807f000080ff",
     "tol": TOL, "source": "by hand: beyond binary32's range rounds to +inf 0x7f800000, -inf 0xff800000"},
    {"id": "encode_samples.rf16_by_hand", "op": "encode_samples",
     "args": {"x": [1.0, 2.0**-24, 65504.0, -2.0, 2.0**-14], "datatype": "rf16_le"},
     "expected": "003c0100ff7b00c00004", "tol": TOL,
     "source": "by hand: 1.0 = 0x3c00 (exponent 15); 2^-24 = 0x0001, the smallest subnormal; "
     "65504 = 0x7bff, the largest finite; -2 = 0xc000; 2^-14 = 0x0400, the smallest normal"},
    {"id": "encode_samples.rf16_overflow_is_inf", "op": "encode_samples",
     "args": {"x": [65519.99, 65520.0, -1e6], "datatype": "rf16_be"},
     "expected": "7bff7c00fc00", "tol": TOL,
     "source": "by hand: below the tie 65520 rounds down to 65504 (0x7bff); 65520 is the tie "
     "between 65504 and 2^16 and rounds to even, the infinite 0x7c00; -1e6 is -inf 0xfc00"},
    {"id": "encode_samples.rf16_rounds_once", "op": "encode_samples",
     "args": {"x": [1 + 2.0**-11 + 2.0**-40, 1 + 2.0**-11, 1 + 3 * 2.0**-11], "datatype": "rf16_le"},
     "expected": "013c003c023c", "tol": TOL,
     "source": "by hand: 1 + 2^-11 + 2^-40 is past the tie, so 1 + 2^-10 (0x3c01); through "
     "binary32 it would be the tie and round to 1. The exact ties 1 + 2^-11 and 1 + 3 2^-11 "
     "round to even: 0x3c00 and 0x3c02"},
    {"id": "encode_samples.rf16_subnormal_tie", "op": "encode_samples",
     "args": {"x": [2.0**-25, 3 * 2.0**-25, -0.0], "datatype": "rf16_le"},
     "expected": "000002000080", "tol": TOL,
     "source": "by hand: 2^-25 is half the smallest subnormal and rounds to even, 0; 3 2^-25 is "
     "1.5 units and rounds to 2 (0x0002); -0.0 keeps its sign, 0x8000"},
    {"id": "decode_samples.f16_special", "op": "decode_samples",
     "args": {"data": "007c00fc0100ff03", "datatype": "rf16_le"},
     "expected": ["inf", "-inf", 2.0**-24, 1023 * 2.0**-24], "tol": TOL,
     "source": "by hand: 0x7c00 +inf, 0xfc00 -inf, 0x0001 = 2^-24, 0x03ff the largest subnormal"},
    {"id": "encode_samples.rf64_inf", "op": "encode_samples",
     "args": {"x": ["inf"], "datatype": "rf64_be"}, "expected": "7ff0000000000000", "tol": TOL,
     "source": "by hand: binary64 +inf, big-endian"},
    {"id": "encode_samples.empty", "op": "encode_samples",
     "args": {"x": [], "datatype": "rf32_le"}, "expected": "", "tol": TOL,
     "source": "no samples, no bytes"},
    {"id": "decode_samples.i16_extremes", "op": "decode_samples",
     "args": {"data": "0080ff7f", "datatype": "ri16_le"}, "expected": [-1.0, 32767 / 32768],
     "tol": TOL, "source": "by hand: codes -32768 and 32767 over 2^15"},
    {"id": "decode_samples.i32_extremes", "op": "decode_samples",
     "args": {"data": "80000000" + "7fffffff", "datatype": "ri32_be"},
     "expected": [-1.0, (2**31 - 1) / 2**31], "tol": TOL,
     "source": "by hand: codes -2^31 and 2^31-1 over 2^31"},
    {"id": "encode_samples.ru8_ends", "op": "encode_samples",
     "args": {"x": [-1.0, 0.0, 127 / 128, 2.5 / 128], "datatype": "ru8"}, "expected": "0080ff82",
     "tol": TOL, "source": "by hand: offset binary, codes -128, 0, 127, 2 (2.5 to even) plus 128"},
    {"id": "encode_samples.cu16_be_ends", "op": "encode_samples",
     "args": {"x": {"re": [-1.0], "im": [32767 / 32768]}, "datatype": "cu16_be"},
     "expected": "0000ffff", "tol": TOL,
     "source": "by hand: codes -32768 and 32767 plus 32768 are 0 and 65535, big-endian"},
    {"id": "decode_samples.u16_le_mid", "op": "decode_samples",
     "args": {"data": "0080" + "ff7f" + "0100", "datatype": "ru16_le"},
     "expected": [0.0, -1 / 32768, -32767 / 32768], "tol": TOL,
     "source": "by hand: codes 32768, 32767 and 1, less 32768, over 2^15"},
    {"id": "decode_samples.u32_be_ends", "op": "decode_samples",
     "args": {"data": "00000000" + "ffffffff", "datatype": "ru32_be"},
     "expected": [-1.0, (2**31 - 1) / 2**31], "tol": TOL,
     "source": "by hand: codes 0 and 2^32-1, less 2^31, over 2^31"},
    {"id": "decode_samples.cu8_receiver", "op": "decode_samples",
     "args": {"data": "807f00ff", "datatype": "cu8"},
     "expected": {"re": [0.0, -1.0], "im": [-1 / 128, 127 / 128]}, "tol": TOL,
     "source": "by hand: unsigned 8-bit I/Q as receivers record it: (u - 128)/128"},
    {"id": "decode_samples.f32_special", "op": "decode_samples",
     "args": {"data": "0000807f" + "00000080", "datatype": "rf32_le"}, "expected": ["inf", -0.0],
     "tol": TOL, "source": "by hand: +inf and -0.0 in binary32"},
    {"id": "decode_samples.complex_inf_part", "op": "decode_samples",
     "args": {"data": "0000807f" + "0000003f", "datatype": "cf32_le"},
     "expected": {"re": ["inf"], "im": [0.5]}, "tol": TOL,
     "source": "by hand: I = +inf (0x7f800000), Q = 0.5 (0x3f000000); the parts stay apart"},
    {"id": "decode_samples.empty_complex", "op": "decode_samples",
     "args": {"data": "", "datatype": "cf64_le"}, "expected": {"re": [], "im": []}, "tol": TOL,
     "source": "no bytes, no samples"},
]


def err(case_id, op, args, why):
    cases.append({"id": case_id, "op": op, "args": args, "error": "invalid_argument",
                  "source": why})


for bad in ("cu8_le", "ru64_le", "ru16", "cf32", "ci8_le", "rf16", "CF32_LE", "cf32_le ", "cf32_LE", "f32_le", ""):
    err(f"encode_samples.datatype_{bad.strip() or 'empty'}" + ("_space" if bad.endswith(" ") else ""),
        "encode_samples", {"x": [0.5], "datatype": bad}, f"{bad!r} is not a supported datatype")
err("encode_samples.full_scale_i16", "encode_samples", {"x": [1.0], "datatype": "ri16_le"},
    "1.0 needs code 32768, one past the largest i16")
err("encode_samples.below_i8", "encode_samples", {"x": [-129 / 128], "datatype": "ri8"},
    "code -129 is below the smallest i8")
err("encode_samples.full_scale_u8", "encode_samples", {"x": [1.0], "datatype": "ru8"},
    "1.0 needs code 128 + 128 = 256, one past the largest u8")
err("encode_samples.below_u16", "encode_samples", {"x": [-32769 / 32768], "datatype": "ru16_le"},
    "code -32769 + 32768 = -1 is below the smallest u16")
err("encode_samples.nan_unsigned", "encode_samples",
    {"x": {"re": ["nan"], "im": [0]}, "datatype": "cu8"}, "integers cannot hold NaN")
err("encode_samples.nan_int", "encode_samples", {"x": ["nan"], "datatype": "ri32_le"},
    "integers cannot hold NaN")
err("encode_samples.inf_int", "encode_samples",
    {"x": {"re": [0], "im": ["inf"]}, "datatype": "ci16_be"}, "integers cannot hold inf")
err("encode_samples.real_as_complex", "encode_samples", {"x": [0.5], "datatype": "cf32_le"},
    "a complex datatype needs complex samples")
err("encode_samples.complex_as_real", "encode_samples",
    {"x": {"re": [0.5], "im": [0]}, "datatype": "rf32_le"}, "a real datatype needs real samples")
err("decode_samples.partial_sample", "decode_samples", {"data": "000000", "datatype": "ri16_le"},
    "3 bytes is not a whole number of 2-byte samples")
err("decode_samples.half_complex", "decode_samples", {"data": "00000000", "datatype": "cf32_le"},
    "4 bytes is half of one 8-byte complex sample")
err("decode_samples.bad_datatype", "decode_samples", {"data": "00", "datatype": "ri64_le"},
    "64-bit integers are not supported")

# --- recordings: (name, meta text, data bytes, expected record or None for an error, why)
recs = []


def meta(glob, captures=None, annotations=None):
    doc = {"global": glob, "captures": captures if captures is not None else
           [{"core:sample_start": 0}], "annotations": annotations or []}
    return json.dumps(doc, indent=2) + "\n"


def base(datatype, rate=1000, **extra):
    return {"core:datatype": datatype, "core:version": "1.0.0", "core:sample_rate": rate, **extra}


ci16 = [(16384, -8192), (32767, 0), (-32768, 1), (0, 0)]
recs.append((
    "foreign_ci16",
    meta(base("ci16_le", 48000, **{"core:author": "a test", "core:description": "four samples"}),
         [{"core:sample_start": 0, "core:frequency": 915000000,
           "core:datetime": "2026-11-13T00:00:00Z"}],
         [{"core:sample_start": 0, "core:sample_count": 2, "core:label": "burst"}]),
    b"".join(struct.pack("<hh", i, q) for i, q in ci16),
    {"samples": {"re": [i / 32768 for i, _ in ci16], "im": [q / 32768 for _, q in ci16]},
     "sample_rate": 48000, "center_frequency": 915000000, "time_origin": 0, "units": None,
     "impedance": None,
     "metadata": {"core:author": "a test", "core:description": "four samples",
                  "core:annotations": [{"core:sample_start": 0, "core:sample_count": 2,
                                        "core:label": "burst"}]}},
    "a file laid out as another tool writes one: codes over 2^15, frequency from the capture, "
    "core:author and core:description kept as metadata, the annotation under core:annotations",
))
labelled = [
    {"core:sample_start": 0, "core:label": "start", "x:score": 0.75},
    {"core:sample_start": 1, "core:sample_count": 0, "core:comment": "empty span"},
    {"core:sample_start": 1, "core:sample_count": 9, "core:freq_lower_edge": -1.5e3,
     "core:freq_upper_edge": 1.5e3, "x:tags": ["a", {"b": None}]},
]
recs.append((
    "annotations_ri16",
    meta(base("ri16_le"), None, labelled),
    struct.pack("<2h", 8192, -8192),
    {"samples": [0.25, -0.25], "sample_rate": 1000, "center_frequency": 0, "time_origin": 0,
     "units": None, "impedance": None, "metadata": {"core:annotations": labelled}},
    "annotations kept in file order with every field: a tie at sample 1, a zero count, a span "
    "past the two samples (not checked), nested values",
))
recs.append((
    "annotations_missing",
    '{"global": {"core:datatype": "ri16_le", "core:version": "1.0.0", '
    '"core:sample_rate": 1000}, "captures": []}\n',
    struct.pack("<h", 16384),
    {"samples": [0.5], "sample_rate": 1000, "center_frequency": 0, "time_origin": 0,
     "units": None, "impedance": None, "metadata": {}},
    "no annotations array: no core:annotations key, as for an empty one",
))
recs.append((
    "signalforge_rf32_be",
    meta({**base("rf32_be", 2.5e6),
          "core:extensions": [{"name": "signalforge", "version": "1.0.0", "optional": True}],
          "signalforge:time_origin": 1.5, "signalforge:units": "V", "signalforge:impedance": 50.0,
          "signalforge:metadata": {"run": 7, "note": "hi"}},
         [{"core:sample_start": 0, "core:frequency": 0.0},
          {"core:sample_start": 2, "core:frequency": 0.0}]),
    struct.pack(">3f", 0.5, -2.0, 3.25),
    {"samples": [0.5, -2.0, 3.25], "sample_rate": 2.5e6, "center_frequency": 0, "time_origin": 1.5,
     "units": "V", "impedance": 50, "metadata": {"run": 7, "note": "hi"}},
    "the signalforge extension fields map back to the Signal; two captures at one frequency",
))
recs.append((
    "receiver_cf16_be",
    meta(base("cf16_be", 1e6), [{"core:sample_start": 0, "core:frequency": 433.92e6}]),
    bytes.fromhex("3800b800" + "7bff0001"),
    {"samples": {"re": [0.5, 65504.0], "im": [-0.5, 2.0**-24]}, "sample_rate": 1e6,
     "center_frequency": 433.92e6, "time_origin": 0, "units": None, "impedance": None,
     "metadata": {}},
    "big-endian binary16 IQ by hand: 0x3800 = 0.5, 0xb800 = -0.5, 0x7bff = 65504, 0x0001 = 2^-24",
))
recs.append((
    "int64_extremes",
    meta(base("ri16_le", **{"x:min": -(2**63), "x:max": 2**63 - 1})),
    struct.pack("<h", -16384),
    {"samples": [-0.5], "sample_rate": 1000, "center_frequency": 0, "time_origin": 0,
     "units": None, "impedance": None,
     "metadata": {"x:min": -(2**63), "x:max": 2**63 - 1}},
    "the int64 extremes are kept as integers",
))
recs.append((
    "no_captures_ri8",
    meta(base("ri8"), []),
    bytes([0x80, 0x7F, 0x00]),
    {"samples": [-1.0, 127 / 128, 0.0], "sample_rate": 1000, "center_frequency": 0,
     "time_origin": 0, "units": None, "impedance": None, "metadata": {}},
    "no captures: center frequency 0; i8 codes over 2^7",
))
recs.append((
    "receiver_cu8",
    meta(base("cu8", 2.048e6), [{"core:sample_start": 0, "core:frequency": 100e6}]),
    bytes([0x80, 0x80, 0xC0, 0x40, 0x00, 0xFF]),
    {"samples": {"re": [0.0, 0.5, -1.0], "im": [0.0, -0.5, 127 / 128]}, "sample_rate": 2.048e6,
     "center_frequency": 100e6, "time_origin": 0, "units": None, "impedance": None,
     "metadata": {}},
    "unsigned 8-bit I/Q as a receiver records it: offset binary, (u - 128)/128",
))
recs.append((
    "sha512_ri16",
    meta(base("ri16_le", **{"core:sha512": "0" * 128})),
    struct.pack("<h", 16384),
    {"samples": [0.5], "sample_rate": 1000, "center_frequency": 0, "time_origin": 0,
     "units": None, "impedance": None, "metadata": {"core:sha512": "0" * 128}},
    "core:sha512 is read as metadata; append_sigmf refuses the recording",
))
one = struct.pack("<h", 1)
for name, text, why in (
    ("two_frequencies", meta(base("ri16_le"), [{"core:sample_start": 0, "core:frequency": 1e6},
                                              {"core:sample_start": 1, "core:frequency": 2e6}]),
     "captures at different frequencies are not one Signal"),
    ("two_channels", meta(base("ri16_le", **{"core:num_channels": 2})), "one channel only"),
    ("one_channel_as_float", meta(base("ri16_le", **{"core:num_channels": 1.0})),
     "core:num_channels must be the integer 1, and 1.0 is a float"),
    ("header_bytes", meta(base("ri16_le"), [{"core:sample_start": 0, "core:header_bytes": 2}]),
     "header bytes inside the data are not supported"),
    ("no_sample_rate", meta({"core:datatype": "ri16_le", "core:version": "1.0.0"}),
     "a Signal needs a sample rate"),
    ("zero_sample_rate", meta(base("ri16_le", 0)), "the sample rate must be positive"),
    ("no_datatype", meta({"core:version": "1.0.0", "core:sample_rate": 1000}),
     "core:datatype is required"),
    ("version_2", meta({**base("ri16_le"), "core:version": "2.0.0"}), "major version 1 only"),
    ("wide_int", meta(base("ri64_le")), "64-bit integers are not supported"),
    ("dataset", meta(base("ri16_le", **{"core:dataset": "other.bin"})),
     "a non-conforming dataset is not read"),
    ("duplicate_key", '{"global": {"core:datatype": "ri16_le", "core:version": "1.0.0", '
     '"core:sample_rate": 1000, "core:sample_rate": 2000}, "captures": [], "annotations": []}\n',
     "duplicate JSON keys are ambiguous"),
    ("nan_token", '{"global": {"core:datatype": "ri16_le", "core:version": "1.0.0", '
     '"core:sample_rate": NaN}, "captures": [], "annotations": []}\n', "NaN is not JSON"),
    ("not_an_object", '[1, 2]\n', "the metadata must be a JSON object"),
    ("captures_null", '{"global": {"core:datatype": "ri16_le", "core:version": "1.0.0", '
     '"core:sample_rate": 1000}, "captures": null, "annotations": []}\n',
     "captures, when present, must be an array; null is not one"),
    ("captures_object", meta(base("ri16_le"), {"core:sample_start": 0}),
     "captures must be an array"),
    ("metadata_null", meta(base("ri16_le", **{"signalforge:metadata": None})),
     "signalforge:metadata, when present, must be an object; null is not one"),
    ("integer_beyond_int64", meta(base("ri16_le", **{"x:big": 2**63})),
     "JSON integers must fit in signed 64 bits; 2^63 does not"),
    ("float_overflow", '{"global": {"core:datatype": "ri16_le", "core:version": "1.0.0", '
     '"core:sample_rate": 1000, "x:huge": 1e400}, "captures": [], "annotations": []}\n',
     "1e400 overflows a double; numbers must be finite"),
    ("huge_integer_rate", meta(base("ri16_le", 10**400)),
     "a 401-digit sample rate is outside the signed 64-bit range"),
    ("lone_surrogate", '{"global": {"core:datatype": "ri16_le", "core:version": "1.0.0", '
     '"core:sample_rate": 1000, "x:note": "a\\ud800b"}, "captures": [], '
     '"annotations": []}\n', "an unpaired surrogate escape is not valid Unicode"),
    ("too_deep", '{"global": {"core:datatype": "ri16_le", "core:version": "1.0.0", '
     '"core:sample_rate": 1000, "x:deep": ' + "[" * 63 + "]" * 63 + '}, '
     '"captures": [], "annotations": []}\n',
     "63 arrays inside global inside the document are 65 levels; at most 64"),
    ("infinity_token", '{"global": {"core:datatype": "ri16_le", "core:version": "1.0.0", '
     '"core:sample_rate": Infinity}, "captures": [], "annotations": []}\n',
     "Infinity is not JSON"),
    ("metadata_only", meta(base("ri16_le", **{"core:metadata_only": True})),
     "a metadata-only recording has no samples"),
    ("units_number", meta(base("ri16_le", **{"signalforge:units": 5})),
     "signalforge:units must be a string"),
    ("time_origin_string", meta(base("ri16_le", **{"signalforge:time_origin": "0"})),
     "signalforge:time_origin must be a number"),
    ("impedance_bool", meta(base("ri16_le", **{"signalforge:impedance": True})),
     "signalforge:impedance must be a number, and a bool is not one"),
    ("header_bytes_float",
     meta(base("ri16_le"), [{"core:sample_start": 0, "core:header_bytes": 0.0}]),
     "core:header_bytes must be the integer 0, and 0.0 is a float"),
    ("annotations_null", '{"global": {"core:datatype": "ri16_le", "core:version": "1.0.0", '
     '"core:sample_rate": 1000}, "captures": [], "annotations": null}\n',
     "annotations, when present, must be an array; null is not one"),
    ("annotations_object", meta(base("ri16_le"), None, {"core:sample_start": 0}),
     "annotations must be an array"),
    ("annotation_not_object", meta(base("ri16_le"), None, [5]), "each annotation is an object"),
    ("annotation_no_start", meta(base("ri16_le"), None, [{"core:label": "x"}]),
     "core:sample_start is required"),
    ("annotation_start_float", meta(base("ri16_le"), None, [{"core:sample_start": 2.0}]),
     "core:sample_start must be an integer, and 2.0 is a float"),
    ("annotation_start_negative", meta(base("ri16_le"), None, [{"core:sample_start": -1}]),
     "core:sample_start must be at least 0"),
    ("annotation_count_bool",
     meta(base("ri16_le"), None, [{"core:sample_start": 0, "core:sample_count": True}]),
     "core:sample_count must be an integer, and a bool is not one"),
    ("annotation_count_negative",
     meta(base("ri16_le"), None, [{"core:sample_start": 0, "core:sample_count": -2}]),
     "core:sample_count must be at least 0"),
    ("annotations_unsorted",
     meta(base("ri16_le"), None, [{"core:sample_start": 5}, {"core:sample_start": 4}]),
     "annotations must be sorted by core:sample_start; they are not sorted for the caller"),
    ("annotations_in_global",
     meta(base("ri16_le", **{"core:annotations": [{"core:sample_start": 0}]})),
     "core:annotations is the top-level array, not a global field"),
):
    recs.append((name, text, one, None, why))
recs.append(("partial_sample", meta(base("ri16_le")), b"\x01\x00\x02", None,
             "3 bytes is not a whole number of 2-byte samples"))
recs.append((
    "one_channel_explicit",
    meta(base("ri8", **{"core:num_channels": 1})),
    bytes([0x40]),
    {"samples": [0.5], "sample_rate": 1000, "center_frequency": 0, "time_origin": 0,
     "units": None, "impedance": None, "metadata": {}},
    "core:num_channels given as the integer 1 is one channel; 0x40 is 64/128",
))
marks = [{"core:sample_start": 0, "core:sample_count": 4, "core:label": "all"},
         {"core:sample_start": 2, "core:label": "two"}, {"core:sample_start": 3},
         {"core:sample_start": 5, "core:label": "past the end"}]
recs.append((
    "range_ri16",
    meta(base("ri16_le", 500), None, marks),
    struct.pack("<4h", 4096, -4096, 8192, -8192),
    {"samples": [0.125, -0.125, 0.25, -0.25], "sample_rate": 500, "center_frequency": 0,
     "time_origin": 0, "units": None, "impedance": None, "metadata": {"core:annotations": marks}},
    "four samples (codes 2^12 and 2^13 over 2^15) with annotations at 0, 2, 3 and past the end at "
    "5, for the range reads of ADR 0956",
))


# --- multi-channel recordings (ADR 0096): (name, meta text, data, expected list or None, why).
# Sample k of channel c is sample k*N + c of the data.
def rec(samples, rate=1000, freq=0, t0=0, units=None, ohms=None, metadata=None):
    return {"samples": samples, "sample_rate": rate, "center_frequency": freq, "time_origin": t0,
            "units": units, "impedance": ohms, "metadata": metadata or {}}


def frames(rows, fmt):
    """Interleave one list of samples per channel, frame by frame, packing each with fmt."""
    return b"".join(struct.pack(fmt, *(v if isinstance(v, tuple) else (v,)))
                    for frame in zip(*rows, strict=True) for v in frame)


chans = []
iq = [[(16384, 0), (0, -16384), (8192, 8192)], [(-32768, 1), (32767, -1), (0, 0)]]
burst = [{"core:sample_start": 1, "core:sample_count": 2, "core:label": "burst"}]
shared = {"core:description": "two antennas", "core:annotations": burst}
chans.append((
    "channels_ci16",
    meta(base("ci16_le", 2e6, **{"core:num_channels": 2, "core:description": "two antennas"}),
         [{"core:sample_start": 0, "core:frequency": 2.4e9}], burst),
    frames(iq, "<hh"),
    [rec({"re": [i / 32768 for i, _ in ch], "im": [q / 32768 for _, q in ch]}, 2e6, 2.4e9,
         metadata=shared) for ch in iq],
    "two complex channels interleaved sample by sample (I, Q of channel 0, then channel 1); "
    "each gets the frequency, description and annotation, its indices counting one channel",
))
reals = [[0.5, 2.0], [-0.25, -1.0], [1.5, 0.125]]
chans.append((
    "channels_rf32_three",
    meta({**base("rf32_le", 8000), "core:num_channels": 3,
          "core:extensions": [{"name": "signalforge", "version": "1.0.0", "optional": True}],
          "signalforge:time_origin": 0.5, "signalforge:units": "V", "signalforge:impedance": 50.0,
          "signalforge:metadata": {"run": 3}}),
    frames(reals, "<f"),
    [rec(ch, 8000, 0, 0.5, "V", 50, {"run": 3}) for ch in reals],
    "three real channels; the signalforge fields go to every channel; values exact in binary32",
))
chans.append((
    "channels_empty",
    meta(base("ri16_le", **{"core:num_channels": 2})),
    b"",
    [rec([]), rec([])],
    "no data and two channels: two empty signals, zero being a whole number of frames",
))
for name, n, why in (
    ("channels_zero", 0, "core:num_channels must be at least 1"),
    ("channels_negative", -1, "core:num_channels must be at least 1"),
    ("channels_float", 2.0, "core:num_channels must be an integer, and 2.0 is a float"),
    ("channels_bool", True, "core:num_channels must be an integer, and a bool is not one"),
    ("channels_string", "2", "core:num_channels must be a number"),
    ("channels_too_many", 65536, "at most 65535 channels"),
):
    chans.append((name, meta(base("ri16_le", **{"core:num_channels": n})), b"", None, why))
# --- multi-capture recordings (ADR 0097): one segment per capture, time origin moved by
# start / rate, each annotation rebased into the last segment starting at or before it.
caps = []
caps.append((
    "captures_two_freqs",
    meta(base("ri16_le", **{"core:author": "a test"}),
         [{"core:sample_start": 0, "core:frequency": 1e6, "core:datetime": "2026-11-14T00:00:00Z"},
          {"core:sample_start": 2, "core:frequency": 2e6}],
         [{"core:sample_start": 0, "core:sample_count": 1, "core:label": "a"},
          {"core:sample_start": 2, "core:sample_count": 2, "core:label": "b"},
          {"core:sample_start": 3, "core:label": "c"}]),
    struct.pack("<4h", 8192, -8192, 16384, -16384),
    [rec([0.25, -0.25], 1000, 1e6, 0, metadata={
        "core:author": "a test",
        "core:annotations": [{"core:sample_start": 0, "core:sample_count": 1, "core:label": "a"}]}),
     rec([0.5, -0.5], 1000, 2e6, 2 / 1000, metadata={
         "core:author": "a test",
         "core:annotations": [{"core:sample_start": 0, "core:sample_count": 2, "core:label": "b"},
                              {"core:sample_start": 1, "core:label": "c"}]})],
    "two captures at different frequencies are two signals; the second starts 2/1000 s later; "
    "annotations at 2 and 3 move to the second, at 0 and 1; core:datetime is not read",
))
caps.append((
    "captures_time_origin_cf32",
    meta({**base("cf32_le", 4),
          "core:extensions": [{"name": "signalforge", "version": "1.0.0", "optional": True}],
          "signalforge:time_origin": 0.5, "signalforge:units": "V"},
         [{"core:sample_start": 0, "core:frequency": 100e6},
          {"core:sample_start": 3, "core:frequency": 101e6}],
         [{"core:sample_start": 3, "core:sample_count": 5}]),
    struct.pack("<8f", 0.5, -0.5, 1, 0, 0, 1, -0.25, 0.125),
    [rec({"re": [0.5, 1, 0], "im": [-0.5, 0, 1]}, 4, 100e6, 0.5, "V"),
     rec({"re": [-0.25], "im": [0.125]}, 4, 101e6, 0.5 + 3 / 4, "V",
         metadata={"core:annotations": [{"core:sample_start": 0, "core:sample_count": 5}]})],
    "time origin 0.5 + 3/4 = 1.25 for the capture at sample 3 of a 4 Hz recording; the span of 5 "
    "past its one sample is kept, not checked; the first segment has no annotations key",
))
for name, captures, why in (
    ("captures_first_not_zero", [{"core:sample_start": 1}], "the first capture must start at 0"),
    ("captures_repeated", [{"core:sample_start": 0}, {"core:sample_start": 0}],
     "a repeated start would be an empty segment"),
    ("captures_unsorted", [{"core:sample_start": 0}, {"core:sample_start": 2},
                           {"core:sample_start": 1}], "captures must be in order of start"),
    ("captures_past_end", [{"core:sample_start": 0}, {"core:sample_start": 2}],
     "a capture at 2 is past the one sample"),
    ("captures_no_start", [{"core:frequency": 1e6}], "core:sample_start is required"),
    ("captures_start_float", [{"core:sample_start": 0.0}],
     "core:sample_start must be an integer, and 0.0 is a float"),
    ("captures_start_bool", [{"core:sample_start": False}],
     "core:sample_start must be an integer, and a bool is not one"),
    ("captures_start_negative", [{"core:sample_start": -1}], "core:sample_start is at least 0"),
):
    caps.append((name, meta(base("ri16_le"), captures), one, None, why))
caps.append(("captures_two_channels", meta(base("ri16_le", **{"core:num_channels": 2})),
             struct.pack("<2h", 1, 2), None, "read_sigmf_captures reads one channel only"))


# --- capture range reads (ADR 0961): capture j covers [a_j, a_(j+1)), the last [a_j, frames); the
# range [start, stop) keeps a capture when the two overlap, when the capture is the one in effect
# at start (a_j <= start < a_(j+1), or the last), or when the range runs to the end and the
# capture is the last. Each kept one is cut to [max(a_j, start), min(a_(j+1), stop)), its time
# origin t0 + (its first sample) / rate, with the annotations starting in its cut (anywhere from
# its first sample on, for the last capture when the range runs to the end), moved down to it.
def cut_captures(whole, starts, freqs, start, count):
    samples = whole["samples"]
    frames = len(samples)
    stop = frames if count is None else min(start + count, frames)
    marks = whole["metadata"].get("core:annotations", [])
    md = {k: v for k, v in whole["metadata"].items() if k != "core:annotations"}
    out = []
    for j, a in enumerate(starts):
        last = j == len(starts) - 1
        b = frames if last else starts[j + 1]
        lo, hi = max(a, start), min(b, stop)
        to_end = last and stop == frames
        if not (lo < hi or (a <= start and (start < b or last)) or to_end):
            continue
        mine = [{**x, "core:sample_start": x["core:sample_start"] - lo} for x in marks
                if lo <= x["core:sample_start"] and (x["core:sample_start"] < hi or to_end)]
        out.append({**whole, "samples": samples[lo:hi], "center_frequency": freqs[j],
                    "time_origin": whole["time_origin"] + lo / whole["sample_rate"],
                    "metadata": {**md, **({"core:annotations": mine} if mine else {})}})
    return out


range_marks = [{"core:sample_start": k, "core:label": f"at {k}"} for k in (0, 1, 2, 4, 5, 6, 9)]
range_caps = ([0, 2, 5], [1e6, 2e6, 3e6])
range_whole = rec([k / 16 for k in range(1, 8)], 1000, t0=1.5,
                  metadata={"core:annotations": range_marks})
caps.append((
    "captures_range_ri8",
    meta({**base("ri8"), "core:extensions": [{"name": "signalforge", "version": "1.0.0",
                                               "optional": True}],
          "signalforge:time_origin": 1.5},
         [{"core:sample_start": a, "core:frequency": f}
                            for a, f in zip(*range_caps, strict=True)], range_marks),
    bytes(range(8, 57, 8)),
    cut_captures(range_whole, *range_caps, 0, None),
    "seven samples (i8 codes 8 to 56 over 2^7) in captures at 0, 2 and 5, with annotations at 0, "
    "1, 2, 4, 5, 6 and past the end at 9, for the capture range reads of ADR 0961; time origin "
    "1.5 at 1000 Hz, where 1.5 + 2/1000 and (1.5 + 1/1000) + 1/1000 differ",
))

chans.append(("channels_partial_frame", meta(base("ri16_le", **{"core:num_channels": 2})),
              struct.pack("<3h", 1, 2, 3), None,
              "3 samples is not a whole number of 2-sample frames"))

for name, _, _, expected, why in recs:
    case = {"id": f"read_sigmf.{name}", "op": "read_sigmf", "args": {"file": name}}
    if expected is None:
        case.update({"error": "invalid_argument", "source": why})
    else:
        case.update({"expected": expected, "tol": TOL, "source": why})
    cases.append(case)

good = {name: expected for name, _, _, expected, _ in recs}
for name, _, _, expected, why in chans:
    case = {"id": f"read_sigmf_channels.{name}", "op": "read_sigmf_channels",
            "args": {"file": name}}
    if expected is None:
        case.update({"error": "invalid_argument", "source": why})
    else:
        case.update({"expected": expected, "tol": TOL, "source": why})
    cases.append(case)
for name in ("foreign_ci16", "signalforge_rf32_be", "one_channel_explicit"):
    cases.append({"id": f"read_sigmf_channels.{name}", "op": "read_sigmf_channels",
                  "args": {"file": name}, "expected": [good[name]], "tol": TOL,
                  "source": "a one-channel recording is a list of one, as read_sigmf reads it"})
for name, _, _, expected, why in caps:
    case = {"id": f"read_sigmf_captures.{name}", "op": "read_sigmf_captures",
            "args": {"file": name}}
    if expected is None:
        case.update({"error": "invalid_argument", "source": why})
    else:
        case.update({"expected": expected, "tol": TOL, "source": why})
    cases.append(case)
s = good["signalforge_rf32_be"]
for name, expected, why in (
    ("no_captures_ri8", [good["no_captures_ri8"]], "no captures is one segment at frequency 0"),
    ("two_frequencies",
     [rec([1 / 32768], 1000, 1e6), rec([], 1000, 2e6, 1 / 1000)],
     "a capture at the number of samples is an empty last segment, 1/1000 s on"),
    ("signalforge_rf32_be",
     [{**s, "samples": [0.5, -2.0]}, {**s, "samples": [3.25], "time_origin": 1.5 + 2 / 2.5e6}],
     "two captures at one frequency are still two segments; the second 2/2.5e6 s after 1.5"),
):
    cases.append({"id": f"read_sigmf_captures.{name}", "op": "read_sigmf_captures",
                  "args": {"file": name}, "expected": expected, "tol": TOL, "source": why})
cases.append({"id": "read_sigmf_captures.header_bytes", "op": "read_sigmf_captures",
              "args": {"file": "header_bytes"}, "error": "invalid_argument",
              "source": "header bytes inside the data are still not supported"})
cases.append({"id": "read_sigmf.captures_two_freqs", "op": "read_sigmf",
              "args": {"file": "captures_two_freqs"}, "error": "invalid_argument",
              "source": "read_sigmf gives one signal and one frequency; these captures have two"})
cases.append({"id": "read_sigmf_channels.two_channels", "op": "read_sigmf_channels",
              "args": {"file": "two_channels"}, "error": "invalid_argument",
              "source": "one 2-byte sample is not a whole number of 2-channel frames"})
cases.append({"id": "read_sigmf.channels_ci16", "op": "read_sigmf",
              "args": {"file": "channels_ci16"}, "error": "invalid_argument",
              "source": "read_sigmf reads one channel only; this recording has two"})


# --- range reads (ADR 0956): samples start to start + count of each channel, clipped at the end;
# time origin moved by start / rate; an annotation kept when it starts in the range (or anywhere
# from start on, when the range runs to the end) and moved down by start.
def ranged(whole, start, count):
    def cut(v):
        if isinstance(v, dict):
            return {"re": v["re"][start:stop], "im": v["im"][start:stop]}
        return v[start:stop]

    samples = whole["samples"]
    frames = len(samples["re"] if isinstance(samples, dict) else samples)
    stop = frames if count is None else min(start + count, frames)
    md = {k: v for k, v in whole["metadata"].items() if k != "core:annotations"}
    kept = [{**a, "core:sample_start": a["core:sample_start"] - start}
            for a in whole["metadata"].get("core:annotations", [])
            if start <= a["core:sample_start"] and (stop == frames or a["core:sample_start"] < stop)]
    if kept:
        md["core:annotations"] = kept
    return {**whole, "samples": cut(samples),
            "time_origin": whole["time_origin"] + start / whole["sample_rate"],
            "metadata": md}


def range_args(name, start, count):
    args = {"file": name, "start": start}
    if count is not None:
        args["count"] = count
    return args


for name, start, count, why in (
    ("range_ri16", 2, None, "to the end: annotations at 2, 3 and 5 kept, at 0, 1 and 3"),
    ("range_ri16", 2, 1, "one sample: only the annotation at 2 starts in [2, 3)"),
    ("range_ri16", 1, 2, "[1, 3): the one at 2 kept at 1; the one at 3 starts at the range's end"),
    ("range_ri16", 4, None, "start at the end: no samples, the one past the end kept at 1"),
    ("range_ri16", 0, 9, "count past the end is clipped: every sample and annotation"),
    ("range_ri16", 4, 1, "count 1 clipped to 0 at the end, so the range runs to the end and the "
     "one past the end is kept at 1"),
    ("range_ri16", 0, 0, "count 0: no samples; the one at 0 is not before 0"),
    ("foreign_ci16", 1, 2, "complex samples 1 and 2; the annotation at 0 starts before the range"),
    ("signalforge_rf32_be", 1, None, "time origin 1.5 + 1/2.5e6; units, impedance, metadata kept"),
    ("signalforge_rf32_be", 3, 0, "start equal to the number of samples: an empty signal"),
):
    cases.append({"id": f"read_sigmf.range_{name}_{start}_{count}", "op": "read_sigmf",
                  "args": range_args(name, start, count),
                  "expected": ranged(good[name], start, count), "tol": TOL, "source": why})
chan_good = {name: expected for name, _, _, expected, _ in chans}
for name, start, count, why in (
    ("channels_ci16", 1, None, "frames 1 and 2 of both channels; the burst at 1 moved to 0"),
    ("channels_ci16", 0, 1, "frame 0 only; the burst at 1 starts at the range's end"),
    ("channels_ci16", 2, 5, "count clipped to the one frame left; the burst at 1 is before it"),
    ("channels_rf32_three", 1, 1, "frame 1 of three channels, time origin 0.5 + 1/8000"),
    ("channels_empty", 0, 3, "no frames: two empty signals, count clipped to 0"),
):
    cases.append({"id": f"read_sigmf_channels.range_{name}_{start}_{count}",
                  "op": "read_sigmf_channels", "args": range_args(name, start, count),
                  "expected": [ranged(r, start, count) for r in chan_good[name]], "tol": TOL,
                  "source": why})
for op, name, start, count, why in (
    ("read_sigmf", "range_ri16", 5, None, "start 5 is past the 4 samples"),
    ("read_sigmf", "range_ri16", -1, None, "start must be at least 0"),
    ("read_sigmf", "range_ri16", 0, -1, "count must be at least 0"),
    ("read_sigmf", "partial_sample", 0, 0, "the whole data file is checked, whatever the range"),
    ("read_sigmf", "zero_sample_rate", 1, None, "the sample rate must be positive, ranged or not"),
    ("read_sigmf_channels", "channels_empty", 1, None, "start 1 is past the 0 frames"),
    ("read_sigmf_channels", "channels_partial_frame", 0, 1,
     "3 samples is not whole 2-sample frames, whatever the range"),
):
    cases.append({"id": f"{op}.range_{name}_{start}_{count}", "op": op,
                  "args": range_args(name, start, count), "error": "invalid_argument",
                  "source": why})

wholes = {"captures_range_ri8": range_whole, "signalforge_rf32_be": good["signalforge_rf32_be"],
          "two_frequencies": rec([1 / 32768], 1000)}
for name, cap, start, count, why in (
    ("captures_range_ri8", range_caps, 1, 3, "[1, 4): the second sample of capture 0, two of 1; "
     "capture 1's time origin 1.5 + 2/1000 from the file's start, not 1.5 + 1/1000 + 1/1000"),
    ("captures_range_ri8", range_caps, 3, None, "to the end: one sample of capture 1, all of 2, "
     "the annotation past the end kept in 2"),
    ("captures_range_ri8", range_caps, 0, 2, "[0, 2) ends where capture 1 starts: capture 0 only"),
    ("captures_range_ri8", range_caps, 2, 0, "an empty range at capture 1's start: an empty "
     "segment of capture 1, and the annotation at 2 is not before 2"),
    ("captures_range_ri8", range_caps, 5, 0, "an empty range at capture 2's start, not at the end"),
    ("captures_range_ri8", range_caps, 7, None, "start at the end: an empty segment of the last "
     "capture, with the annotation past the end at 2"),
    ("captures_range_ri8", range_caps, 4, 100, "count clipped at the end: one sample of capture "
     "1 and all of 2"),
    ("captures_range_ri8", range_caps, 6, 1, "[6, 7) runs to the end: the last sample, and the "
     "annotations at 6 and 9"),
    ("captures_range_ri8", range_caps, 0, 7, "a count of every sample: the whole read"),
    ("signalforge_rf32_be", ([0, 2], [0.0, 0.0]), 1, None,
     "time origin 1.5 + 1/2.5e6 and 1.5 + 2/2.5e6, from the file's start, not the range's"),
    ("signalforge_rf32_be", ([0, 2], [0.0, 0.0]), 3, 0,
     "start equal to the number of samples: an empty segment of the last capture"),
    ("two_frequencies", ([0, 1], [1e6, 2e6]), 0, 1,
     "a range to the end keeps the empty last capture, as the whole read does"),
    ("two_frequencies", ([0, 1], [1e6, 2e6]), 0, 0, "count 0: an empty segment of capture 0"),
):
    cases.append({"id": f"read_sigmf_captures.range_{name}_{start}_{count}",
                  "op": "read_sigmf_captures", "args": range_args(name, start, count),
                  "expected": cut_captures(wholes[name], *cap, start, count), "tol": TOL, "source": why})
for name, start, count, why in (
    ("captures_range_ri8", 8, None, "start 8 is past the 7 samples"),
    ("captures_range_ri8", -1, None, "start must be at least 0"),
    ("captures_range_ri8", 0, -1, "count must be at least 0"),
    ("captures_past_end", 0, 0, "the captures are checked whole, whatever the range"),
    ("zero_sample_rate", 0, None, "the sample rate must be positive, ranged or not"),
):
    cases.append({"id": f"read_sigmf_captures.range_{name}_{start}_{count}",
                  "op": "read_sigmf_captures", "args": range_args(name, start, count),
                  "error": "invalid_argument", "source": why})
cases.append({"id": "read_sigmf_captures.zero_sample_rate", "op": "read_sigmf_captures",
              "args": {"file": "zero_sample_rate"}, "error": "invalid_argument",
              "source": "the sample rate must be positive (Python divided by it first: "
                        "ZeroDivisionError)"})

fixture = {name: data for name, _, data, _, _ in recs + chans + caps}


def append_case(tag, name, rows, rate, freq, new, why):
    """Append rows (one per channel) to a fixture; new is the packed bytes, None for an error."""
    args = {"file": name, "channels": [arg(r) for r in rows], "sample_rate": rate,
            "center_frequency": freq}
    c = {"id": f"append_sigmf.{tag}", "op": "append_sigmf", "args": args}
    c.update({"error": "invalid_argument", "source": why} if new is None
             else {"expected": (fixture[name] + new).hex(), "tol": TOL, "source": why})
    cases.append(c)


F32_INF = math.inf  # struct packs inf; 1e39 itself it refuses, and binary32 rounds it to inf
for tag, name, rows, rate, freq, new, why in (
    ("ri8", "no_captures_ri8", [[0.5, -1.0]], 1000, 0, bytes([0x40, 0x80]),
     "i8 codes 64 and -128 after the three samples; no captures means frequency 0"),
    ("nothing", "no_captures_ri8", [[]], 1000, 0, b"", "no samples: the data file is as it was"),
    ("cu8", "receiver_cu8", [[0.5 - 0.5j, -1 + 0j]], 2.048e6, 100e6, bytes([0xC0, 0x40, 0x00, 0x80]),
     "offset binary I/Q: (x + 1) * 128"),
    ("ci16_two_channels", "channels_ci16", [[0.5 + 0j], [-0.25j]], 2e6, 2.4e9,
     struct.pack("<4h", 16384, 0, 0, -8192), "one frame of two complex channels: I, Q of channel 0, then 1"),
    ("rf32_three_channels", "channels_rf32_three", [[0.25, 1.0], [-0.5, 2.0], [1e39, -0.0]], 8000, 0,
     struct.pack("<6f", 0.25, -0.5, F32_INF, 1.0, 2.0, -0.0),
     "two frames of three real channels; 1e39 rounds to binary32 infinity; time origin and units not compared"),
    ("cf16_be", "receiver_cf16_be", [[0.25 + 1j]], 1e6, 433.92e6,
     struct.pack(">2H", half_bits(0.25), half_bits(1.0)), "big-endian binary16 I/Q: 0x3400, 0x3c00"),
    ("rf32_be_two_captures", "signalforge_rf32_be", [[0.125, -3.0]], 2.5e6, 0,
     struct.pack(">2f", 0.125, -3.0), "the samples join the last of two captures at one frequency"),
    ("channel_count", "channels_ci16", [[0.5 + 0j]], 2e6, 2.4e9, None, "the recording has two channels"),
    ("lengths", "channels_ci16", [[0.5 + 0j], [0.5 + 0j, 0j]], 2e6, 2.4e9, None,
     "the channels must have one length"),
    ("sample_rate", "no_captures_ri8", [[0.5]], 999, 0, None, "the sample rate must be the recording's"),
    ("center_frequency", "receiver_cu8", [[0.5 + 0j]], 2.048e6, 100e6 + 1, None,
     "the center frequency must be the recording's, exactly"),
    ("complex_into_real", "no_captures_ri8", [[0.5j]], 1000, 0, None, "ri8 holds real samples"),
    ("real_into_complex", "receiver_cu8", [[0.5]], 2.048e6, 100e6, None, "cu8 holds complex samples"),
    ("out_of_range", "no_captures_ri8", [[0.5, 1.0]], 1000, 0, None,
     "1.0 is past ri8's largest code, 127/128: nothing is written"),
    ("sha512", "sha512_ri16", [[0.5]], 1000, 0, None, "the hash would no longer match the data"),
    ("two_frequencies", "two_frequencies", [[0.5]], 1000, 1e6, None,
     "captures at two frequencies: the recording is not one read_sigmf_channels reads"),
    ("partial_sample", "partial_sample", [[0.5]], 1000, 0, None, "3 data bytes is not whole ri16 samples"),
    ("dataset", "dataset", [[0.5]], 1000, 0, None, "the samples are in another file"),
):
    append_case(tag, name, rows, rate, freq, new, why)

doc = {
    "schema": 1,
    "suite": "files",
    "description": "Raw sample encoding in every supported datatype, and reading SigMF-layout "
    "recordings of one or more channels or captures from vectors/files, and appending to them "
    "(conventions: Signal files).",
    "cases": cases,
}
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
outputs = {ROOT / "cases" / "files.json": (head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n").encode()}
for name, text, data, _, _ in recs + chans + caps:
    outputs[ROOT / "files" / f"{name}.sigmf-meta"] = text.encode()
    outputs[ROOT / "files" / f"{name}.sigmf-data"] = data

if "--check" in sys.argv[1:]:
    stale = [p for p, b in outputs.items() if not p.is_file() or p.read_bytes() != b]
    known = set(outputs)
    stale += [p for p in (ROOT / "files").glob("*.sigmf-*") if p not in known]
    if stale:
        sys.exit("out of date (run python vectors/generators/files.py): "
                 + ", ".join(str(p.relative_to(ROOT)) for p in stale))
    print(f"{len(outputs)} files are up to date")
    sys.exit(0)
(ROOT / "files").mkdir(exist_ok=True)
for p, b in outputs.items():
    p.write_bytes(b)
print(f"wrote {len(outputs)} files ({len(cases)} cases)")
