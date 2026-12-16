"""Writes vectors/cases/gmsk.json from first principles, using only the Python standard library.

It does not import NumPy or SignalForge.

- gmsk_modulate: the phase pi/2 * sum_k a_k * 2q(t - k - 1/2) over every symbol, with no cut-off,
  in 60-digit decimal, where 2q(tau) = H(tau + 1/2) - H(tau - 1/2), H(x) = x Phi(cx) + phi(cx)/c
  and c = 2 pi BT / sqrt(ln 2) (conventions: Bits and symbols, GMSK). Phi comes from erfc's
  Maclaurin series, not math.erfc. The closed form is checked against Simpson's rule on the
  Gaussian-filtered rectangle it integrates, and the phase is reduced mod 2 pi in decimal before
  math.cos and math.sin.
- gfsk_modulate: the same with pi h in place of pi/2 (ADR 0864); at h = 1/2 it is gmsk_modulate.
- gmsk_demodulate: noiseless waveforms from that phase decide the bits they carry, each decision
  at least 0.01 rad from a tie; a short sequence and ties by hand.

Run from the repo root: python vectors/generators/gmsk.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write (numbers
within 1e-14, since C math libraries can differ in the last bit).
"""

import json
import math
import pathlib
import sys
from decimal import Decimal, getcontext

getcontext().prec = 60
cases = []

PI = Decimal("3.14159265358979323846264338327950288419716939937510582097494459230781640628620899")
SQRT_PI = Decimal("1.77245385090551602729816748334114518279754945612238712821380778985291128459103218")
LN2 = Decimal(2).ln()


def erfc(x):
    total, term, n = Decimal(0), x, 0  # term = (-1)^n x^(2n+1)/n!
    while True:
        part = term / (2 * n + 1)
        total += part
        if abs(part) < Decimal(10) ** -55 and n > 2 * x * x:
            break
        n += 1
        term = -term * x * x / n
    return 1 - 2 / SQRT_PI * total


def big_phi(y):  # the standard normal CDF; past 14 sigma its tail is below 1e-44
    if y > 14:
        return Decimal(1)
    if y < -14:
        return Decimal(0)
    return erfc(-y / Decimal(2).sqrt()) / 2


def small_phi(y):
    return (-y * y / 2).exp() / (2 * PI).sqrt()


def two_q(tau, c):
    def h(x):
        return x * big_phi(c * x) + small_phi(c * x) / c

    half = Decimal(1) / 2
    if c * (tau + half) < -14:  # past 14 sigma the pulse is within 1e-44 of 0 or 1
        return Decimal(0)
    if c * (tau - half) > 14:
        return Decimal(1)
    return h(tau + half) - h(tau - half)


def frequency_pulse(t, c):  # the derivative of q: the rectangle of width 1 through the Gaussian
    half = Decimal(1) / 2
    return (big_phi(c * (t + half)) - big_phi(c * (t - half))) / 2


# the closed form integrates the frequency pulse: Simpson's rule from -6 to tau (the pulse is below 1e-30 before -6)
# to 1e-8, Simpson's own error; a wrong closed form would miss by far more
for bt in (Decimal("0.3"), Decimal("0.5")):
    c = 2 * PI * bt / LN2.sqrt()
    for tau in (Decimal("-0.75"), Decimal("0"), Decimal("0.4")):
        a, m = Decimal(-6), 600
        step = (tau - a) / m
        s = frequency_pulse(a, c) + frequency_pulse(tau, c)
        for i in range(1, m):
            s += (4 if i % 2 else 2) * frequency_pulse(a + i * step, c)
        assert abs(s * step / 3 * 2 - two_q(tau, c)) < Decimal("1e-8"), (bt, tau)
# 2q(-tau) = 1 - 2q(tau), and 2q(0) = 1/2
c3 = 2 * PI * Decimal("0.3") / LN2.sqrt()
assert abs(two_q(Decimal("0.3"), c3) + two_q(Decimal("-0.3"), c3) - 1) < Decimal("1e-50")
assert abs(two_q(Decimal(0), c3) - Decimal("0.5")) < Decimal("1e-50")


def modulate(bits, sps, bt, h="0.5"):  # GMSK is GFSK at h = 1/2: pi h is pi/2 exactly
    c = 2 * PI * Decimal(bt) / LN2.sqrt()
    out = []
    for n in range(len(bits) * sps):
        phase = Decimal(0)
        for k, b in enumerate(bits):
            tau = Decimal(2 * n - (2 * k + 1) * sps) / (2 * sps)
            phase += (2 * b - 1) * two_q(tau, c)
        phi = (PI * Decimal(h) * phase) % (2 * PI)
        out.append(complex(math.cos(float(phi)), math.sin(float(phi))))
    return out


def cx(z):
    return {"re": [v.real for v in z], "im": [v.imag for v in z]}


def bits_of(seed, n):
    # a small LCG, only to spread the bits around
    out, x = [], seed
    for _ in range(n):
        x = (1103515245 * x + 12345) % 2**31
        out.append((x >> 16) & 1)
    return out


def add(cid, op, args, expected, source, tol=None):
    c = {"id": cid, "op": op, "args": args, "expected": expected}
    if tol is not None:
        c["tol"] = tol
    c["source"] = source
    cases.append(c)


def err(cid, op, args, source):
    cases.append({"id": cid, "op": op, "args": args, "error": "invalid_argument", "source": source})


SRC = ("the phase pi/2 sum_k a_k 2q(t - k - 1/2) over every symbol, no cut-off, 2q from its closed "
       "form in 60-digit decimal (checked against Simpson's rule), reduced mod 2 pi in decimal")
TOL = {"abs": 1e-12, "rel": 0}

# one symbol: the phase at its centre is a quarter of its whole turn plus the part before
one = modulate([1], 4, "0.3")
# by hand: at the centre of the only symbol 2q(0) = 1/2, so the phase is pi/4
assert abs(one[2] - complex(math.sqrt(0.5), math.sqrt(0.5))) < 1e-15
# BT that large leaves MSK's phase ramp: pi/2 (S_i + a_i n / sps)
r = math.sqrt(0.5)
assert max(abs(a - b) for a, b in zip(modulate([1, 0, 0], 2, "1e6"),
                                         [1, complex(r, r), 1j, complex(r, r), 1, complex(r, -r)])) < 1e-6
add("gmsk_modulate.one_symbol", "gmsk_modulate", {"bits": [1], "samples_per_symbol": 4, "bt": 0.3},
    cx(one), SRC, TOL)
for name, bits, sps, bt in (
    ("bt_0.3", bits_of(7, 12), 4, "0.3"),
    ("bt_0.5", bits_of(11, 10), 8, "0.5"),
    ("bt_0.25", bits_of(5, 9), 3, "0.25"),
    ("bt_1", bits_of(3, 8), 2, "1"),
    ("bt_0.05", bits_of(13, 6), 2, "0.05"),
    ("one_sample", bits_of(9, 16), 1, "0.3"),
    ("ones", [1] * 6, 4, "0.3"),
    ("alternating", [1, 0] * 4, 4, "0.5"),
):
    add(f"gmsk_modulate.{name}", "gmsk_modulate", {"bits": bits, "samples_per_symbol": sps, "bt": float(bt)},
        cx(modulate(bits, sps, bt)), SRC, TOL)
# ADR 0896: at a subnormal bt the pulse's span 14/c overflowed the doubles. The closed form above
# cancels two terms near 1/c there, so these are by hand: 2q is 1/2 to within c|tau| < 1e-321,
# and the phase is pi h sum(a)/2 at every sample
add("gmsk_modulate.bt_subnormal", "gmsk_modulate",
    {"bits": [1, 0, 1, 1, 0], "samples_per_symbol": 2, "bt": 5e-324},
    cx([complex(math.cos(math.pi / 4), math.sin(math.pi / 4))] * 10),
    "by hand: c = 2 pi 2^-1074/sqrt(ln 2), 2q = 1/2 to within 1e-321, phase pi/2 (1 - 1 + 1 + 1 - 1)/2 "
    "= pi/4 throughout (ADR 0896)", TOL)
add("gmsk_modulate.empty", "gmsk_modulate", {"bits": [], "samples_per_symbol": 4, "bt": 0.3},
    {"re": [], "im": []}, "no bits give no samples")

for name, args, why in (
    ("bt_zero", {"bits": [1], "samples_per_symbol": 4, "bt": 0.0}, "bt must be positive"),
    ("bt_negative", {"bits": [1], "samples_per_symbol": 4, "bt": -0.3}, "bt must be positive"),
    ("bt_inf", {"bits": [1], "samples_per_symbol": 4, "bt": "inf"}, "bt must be finite"),
    ("bt_huge", {"bits": [1], "samples_per_symbol": 4, "bt": 1e308}, "c = 2 pi bt / sqrt(ln 2) must be finite"),
    ("bt_nan", {"bits": [1], "samples_per_symbol": 4, "bt": "nan"}, "bt must be finite"),
    ("bt_huge_no_bits", {"bits": [], "samples_per_symbol": 4, "bt": 1e308},
     "c must be finite, checked with bt before the bits, so no bits do not excuse it (ADR 0904)"),
    ("bt_huge_bad_bit", {"bits": [2], "samples_per_symbol": 4, "bt": 1e308},
     "c must be finite, checked with bt before the bits (ADR 0904)"),
    ("sps_zero", {"bits": [1], "samples_per_symbol": 0, "bt": 0.3}, "samples_per_symbol >= 1"),
    ("bit_two", {"bits": [1, 2], "samples_per_symbol": 4, "bt": 0.3}, "bits are 0 or 1"),
):
    err(f"gmsk_modulate.{name}", "gmsk_modulate", args, why)

# ---- gmsk_demodulate
SRC_D = ("noiseless waveforms from the closed-form phase above decide the bits they carry (the "
         "expected value is the input, not a detector's output); each decision's angle is at least "
         "0.01 rad from a tie, checked here")


def demod_margin(x, sps):
    worst = math.inf
    for k in range(len(x) // sps):
        a, b = x[(k + 1) * sps - 1], x[k * sps]
        worst = min(worst, abs(math.atan2(a.imag * b.real - a.real * b.imag,
                                          a.real * b.real + a.imag * b.imag)))
    return worst


for name, bits, sps, bt in (
    ("bt_0.3", bits_of(21, 24), 4, "0.3"),
    ("bt_0.5", bits_of(23, 16), 2, "0.5"),
    ("bt_0.25", bits_of(25, 12), 8, "0.25"),
):
    x = modulate(bits, sps, bt)
    assert demod_margin(x, sps) > 0.01
    add(f"gmsk_demodulate.{name}", "gmsk_demodulate", {"samples": cx(x), "samples_per_symbol": sps},
        bits, SRC_D)
# ADR 0880: the products of samples near 2^600 overflow and near 2^-600 underflow; scaling by a
# power of 2 is exact, so the bits are the same
x = modulate(bits_of(21, 24), 4, "0.3")
for name, k in (("huge", 600), ("tiny", -600)):
    add(f"gmsk_demodulate.{name}", "gmsk_demodulate",
        {"samples": cx([v * 2.0**k for v in x]), "samples_per_symbol": 4}, bits_of(21, 24),
        f"the bt_0.3 waveform times 2^{k}, exactly: the same bits")
r = math.sqrt(0.5)
add("gmsk_demodulate.by_hand", "gmsk_demodulate",
    {"samples": cx([1, 1j, 1j, 1, -1, complex(r, -r), 1, 1]), "samples_per_symbol": 2},
    [1, 0, 1, 0], "by hand: z = x[2k+1] conj(x[2k]) is j, -j, (-1 + j)/sqrt 2 and 1, Im 0 a tie that decides 0")
add("gmsk_demodulate.zeros", "gmsk_demodulate",
    {"samples": {"re": [0.0] * 6, "im": [0.0] * 6}, "samples_per_symbol": 3}, [0, 0],
    "by hand: every z is 0, a tie, which decides 0")
add("gmsk_demodulate.empty", "gmsk_demodulate", {"samples": {"re": [], "im": []}, "samples_per_symbol": 2},
    [], "no samples give no bits")
for name, args, why in (
    ("sps_one", {"samples": {"re": [1.0, 1.0], "im": [0.0, 0.0]}, "samples_per_symbol": 1}, "samples_per_symbol >= 2"),
    ("ragged", {"samples": {"re": [1.0, 1.0, 1.0], "im": [0.0, 0.0, 0.0]}, "samples_per_symbol": 2},
     "the sample count must be a multiple of samples_per_symbol"),
    ("inf", {"samples": {"re": [1.0, "inf"], "im": [0.0, 0.0]}, "samples_per_symbol": 2}, "samples must be finite"),
    ("nan", {"samples": {"re": [1.0, 1.0], "im": ["nan", 0.0]}, "samples_per_symbol": 2}, "samples must be finite"),
):
    err(f"gmsk_demodulate.{name}", "gmsk_demodulate", args, why)

SRC_F = ("the phase pi h sum_k a_k 2q(t - k - 1/2) over every symbol, no cut-off, 2q as for "
         "gmsk_modulate in 60-digit decimal, reduced mod 2 pi in decimal")
for name, bits, sps, bt, h in (
    ("bluetooth", bits_of(17, 12), 4, "0.5", "0.32"),
    ("h_0.5_is_gmsk", bits_of(7, 12), 4, "0.3", "0.5"),
    ("h_1", bits_of(19, 8), 3, "0.3", "1"),
    ("h_0.7", bits_of(27, 9), 8, "0.25", "0.7"),
    ("h_2.5", bits_of(29, 10), 2, "0.5", "2.5"),
    ("one_sample", bits_of(31, 14), 1, "0.5", "0.35"),
):
    add(f"gfsk_modulate.{name}", "gfsk_modulate",
        {"bits": bits, "samples_per_symbol": sps, "bt": float(bt), "modulation_index": float(h)},
        cx(modulate(bits, sps, bt, h)), SRC_F, TOL)
# at h = 1/2 the phase is GMSK's: the same case as gmsk_modulate.bt_0.3
assert cases[-5]["expected"] == next(c for c in cases if c["id"] == "gmsk_modulate.bt_0.3")["expected"]
# ADR 0896: at a subnormal bt the pulse's span 14/c overflowed the doubles
add("gfsk_modulate.bt_subnormal", "gfsk_modulate",
    {"bits": [1, 1, 0, 1], "samples_per_symbol": 2, "bt": 5e-324, "modulation_index": 0.32},
    cx([complex(math.cos(math.pi * 0.32), math.sin(math.pi * 0.32))] * 8),
    "by hand: 2q = 1/2 to within c|tau| < 1e-321, so the phase is pi 0.32 (1 + 1 - 1 + 1)/2 "
    "= 0.32 pi throughout (ADR 0896)", TOL)
add("gfsk_modulate.empty", "gfsk_modulate",
    {"bits": [], "samples_per_symbol": 4, "bt": 0.5, "modulation_index": 0.32},
    {"re": [], "im": []}, "no bits give no samples")
for name, args, why in (
    ("h_zero", {"modulation_index": 0.0}, "modulation_index must be positive"),
    ("h_negative", {"modulation_index": -0.32}, "modulation_index must be positive"),
    ("h_inf", {"modulation_index": "inf"}, "modulation_index must be finite"),
    ("h_nan", {"modulation_index": "nan"}, "modulation_index must be finite"),
    ("bt_zero", {"bt": 0.0}, "bt must be positive"),
    ("bt_huge", {"bt": 1e308}, "c = 2 pi bt / sqrt(ln 2) must be finite"),
    ("sps_zero", {"samples_per_symbol": 0}, "samples_per_symbol >= 1"),
    ("bit_two", {"bits": [1, 2]}, "bits are 0 or 1"),
    ("h_overflow", {"bits": [1] * 8, "modulation_index": 1e307},
     "(pi h) N = pi 1e307 * 8 overflows: modulation_index is too large (ADR 0865)"),
):
    err(f"gfsk_modulate.{name}", "gfsk_modulate",
        {"bits": [1, 0], "samples_per_symbol": 4, "bt": 0.5, "modulation_index": 0.32} | args, why)
# the differential detector reads GFSK at h below 1
for name, bits, sps, bt, h in (
    ("gfsk_bluetooth", bits_of(33, 20), 4, "0.5", "0.32"),
    ("gfsk_h_0.7", bits_of(35, 16), 2, "0.3", "0.7"),
):
    x = modulate(bits, sps, bt, h)
    assert demod_margin(x, sps) > 0.01
    add(f"gmsk_demodulate.{name}", "gmsk_demodulate", {"samples": cx(x), "samples_per_symbol": sps},
        bits, SRC_D)

doc = {
    "schema": 1,
    "suite": "gmsk",
    "description": "GMSK and GFSK: the modulators and the differential detector (conventions: "
    "Bits and symbols, GMSK; ADRs 0861, 0862, 0864).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "gmsk.json"


def same(a, b):
    if isinstance(a, dict) and isinstance(b, dict):
        return a.keys() == b.keys() and all(same(a[k], b[k]) for k in a)
    if isinstance(a, list) and isinstance(b, list):
        return len(a) == len(b) and all(same(x, y) for x, y in zip(a, b))
    if isinstance(a, int | float) and isinstance(b, int | float) and not isinstance(a, bool):
        return abs(a - b) <= 1e-14 * max(1.0, abs(b))
    return a == b


if "--check" in sys.argv[1:]:
    if not same(json.loads(out.read_text(encoding="utf-8")), json.loads(json.dumps(doc))):
        sys.exit(f"{out} is out of date: run python vectors/generators/gmsk.py")
    print(f"{out} is up to date")
    sys.exit(0)
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
out.write_text(head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n", encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
