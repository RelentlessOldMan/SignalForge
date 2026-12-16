"""Writes vectors/cases/fm_pll_demodulate.json, stdlib only (ADR 0926).

The PLL FM demodulator (conventions: Analog modulation): a second-order phase-locked loop on the
received samples whose frequency word is the message. Each sample, scaled by the power of 2 that
puts its larger part in [1/2, 1), is turned back by the loop phase phi; the error is the angle
e = atan2(im + 0, re) of the result (0 for a zero sample), then

    v <- v + ki e,   w = kp e + v,   x[n] = (w/(2 pi))/r,   phi <- phi + w - 2 pi round(...)

with r = deviation/sample_rate, phi and v starting at 0. It does not import NumPy or SignalForge.

- One sample, a zero sample and the overflows are by hand.
- With kp = 1 and ki = 0 the loop phase after each sample is that sample's angle, so the output
  is the discriminator, angle(y[n] conj(y[n-1])) with y[-1] = 1; that case's expected values are
  the discriminator written that way, checked here against the recurrence.
- With ki = 0, a tone of w radians per sample leaves the phase error
  d[n] = w (1 - (1 - kp)^n)/kp while it stays inside (-pi, pi], so the output is
  w (1 - (1 - kp)^n) over 2 pi r; that case is checked here against the recurrence.
- The rest run the recurrence.

Run from the repo root: python vectors/generators/fm_pll_demodulate.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write (numbers
within 1e-13, since C math libraries can differ in the last bit and the loop carries that).
"""

import cmath
import json
import math
import pathlib
import sys

OP = "fm_pll_demodulate"
SRC = "the conventions recurrence run step by step (this generator)"
cases = []


def unit(z):
    e = math.frexp(max(abs(z.real), abs(z.imag)))[1]
    return math.ldexp(z.real, -e), math.ldexp(z.imag, -e)


def pll(y, deviation, sample_rate, kp, ki):
    r = deviation / sample_rate
    phi, v, out = 0.0, 0.0, []
    for z in y:
        z = complex(z)
        e = 0.0
        if z != 0:
            i, q = unit(z)
            c, s = math.cos(phi), math.sin(phi)
            e = math.atan2((q * c - i * s) + 0.0, i * c + q * s)
        v += ki * e
        w = kp * e + v
        out.append(w / (2.0 * math.pi) / r)
        phi += w
        phi -= math.tau * round(phi / math.tau)
    return out


def C(xs):
    xs = [complex(x) for x in xs]
    return {"re": [x.real for x in xs], "im": [x.imag for x in xs]}


def add(name, y, deviation, sample_rate, kp, ki, expected=None, source=SRC, tol=None):
    got = pll(y, deviation, sample_rate, kp, ki)
    if expected is not None:
        assert len(expected) == len(got)
        for a, b in zip(expected, got, strict=True):
            assert abs(a - b) <= 1e-12 * max(1.0, abs(a)), (name, a, b)
    args = {"samples": C(y), "deviation": deviation, "sample_rate": sample_rate, "kp": kp, "ki": ki}
    cases.append({"id": f"{OP}.{name}", "op": OP, "args": args,
                  "expected": got if expected is None else expected,
                  "tol": tol or {"abs": 1e-12, "rel": 1e-12}, "source": source})  # fmt: skip


def fm(message, r):
    out, total = [], 0.0
    for x in message:
        total += x
        out.append(cmath.exp(2j * math.pi * total * r))
    return out


MSG = [math.sin(0.07 * n) + 0.4 * math.cos(0.19 * n + 1) for n in range(120)]

add("one_sample_by_hand", [2 * cmath.exp(0.3j)], 1.0, 4.0, 0.5, 0.1,
    expected=[0.18 / (2 * math.pi) / 0.25],
    source="by hand: e = 0.3, v = 0.03, w = 0.5*0.3 + 0.03 = 0.18, over 2 pi and r = 1/4",
    tol={"abs": 1e-15, "rel": 1e-15})  # fmt: skip
add("zero_sample_by_hand", [1, 0, 1j], 1.0, 4.0, 1.0, 0.0, expected=[0.0, 0.0, 1.0],
    source="by hand: 1 is on the loop phase 0, a zero sample gives e = 0, then 1j is pi/2 "
    "ahead, and (pi/2)/(2 pi)/(1/4) = 1", tol={"abs": 1e-15, "rel": 1e-15})  # fmt: skip
add("zero_sample_third_quadrant_by_hand", [cmath.exp(-2j), 0], 1.0, 2 * math.pi, 1.0, 0.0,
    expected=[-2.0, 0.0],
    source="by hand: the loop phase is -2 after the first sample; a zero sample gives e = 0, "
    "though turning 0 back by -2 gives -0 + -0 for the real part and atan2(+0, -0) = pi",
    tol={"abs": 1e-15, "rel": 1e-15})  # fmt: skip
y = fm(MSG, 0.11) + [cmath.exp(2.9j * k) for k in range(12)]
disc = [cmath.phase(z * (y[n - 1] if n else 1).conjugate()) / (2 * math.pi) / 0.11
        for n, z in enumerate(y)]  # fmt: skip
add("discriminator_when_kp_one", y, 1.1, 10.0, 1.0, 0.0, expected=disc,
    source="by hand: with kp = 1 and ki = 0 the loop phase is the last sample's angle, so the "
    "output is the discriminator angle(y[n] conj(y[n-1]))/(2 pi)/r; the tail is a tone of "
    "2.9 radians per sample, so the phase wraps")  # fmt: skip
w0, kp = 0.4, 0.3
add("first_order_tone", [cmath.exp(1j * w0 * n) for n in range(40)], 1.0, 2 * math.pi, kp, 0.0,
    expected=[w0 * (1 - (1 - kp) ** n) for n in range(40)],
    source="by hand: with ki = 0 the phase error obeys d[n+1] = w + (1 - kp) d[n], d[0] = 0, so "
    "the output is w (1 - (1 - kp)^n)/(2 pi)/r, and r = 1/(2 pi)")  # fmt: skip
add("second_order_message", fm(MSG, 0.05), 500.0, 10000.0, 0.6, 0.15)
add("second_order_offset", [z * cmath.exp(0.3j * n + 1.0j) for n, z in enumerate(fm(MSG, 0.03))],
    3.0, 100.0, 0.25, 0.02, source=SRC + "; a carrier offset and phase the integrator takes up")  # fmt: skip
add("scaled_samples", [1e300 * cmath.exp(0.2j), 3e-310 * cmath.exp(-0.5j), -1e-5, 7.0],
    1.0, 3.0, 0.8, 0.3,
    source=SRC + "; huge and subnormal samples, scaled by a power of 2 before the angle")  # fmt: skip
add("empty_by_hand", [], 1.0, 2.0, 0.5, 0.1, expected=[], source="by hand: no samples in, none out")
for name, args, why in (
    ("zero_deviation", {"deviation": 0.0}, "deviation must be positive"),
    ("infinite_sample_rate", {"sample_rate": "inf"}, "sample_rate must be finite"),
    ("negative_kp", {"kp": -0.1}, "kp must not be negative"),
    ("nan_ki", {"ki": "nan"}, "ki must be finite"),
    ("negative_ki", {"ki": -0.1}, "ki must not be negative"),
    ("infinite_sample", {"samples": {"re": [1.0, "inf"], "im": [0.0, 0.0]}},
     "samples must be finite"),
    ("integrator_past_the_doubles", {"samples": C([cmath.exp(2j)]), "kp": 1.0, "ki": 1e308},
     "by hand: v = 2e308 overflows, so the message is past the doubles"),
    ("message_past_the_doubles", {"samples": C([1j]), "deviation": 1e-300, "sample_rate": 1e10},
     "by hand: r = 1e-310, w = 0.6 pi/2 on the first sample, and w/(2 pi)/r is 1.5e309"),
):  # fmt: skip
    base = {"samples": C([1, 1j]), "deviation": 1.0, "sample_rate": 4.0, "kp": 0.5, "ki": 0.1}
    cases.append({"id": f"{OP}.{name}", "op": OP, "args": base | args,
                  "error": "invalid_argument", "source": why})  # fmt: skip

doc = {
    "schema": 1,
    "suite": "fm_pll_demodulate",
    "description": "PLL FM demodulator (conventions: Analog modulation; ADR 0926).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "fm_pll_demodulate.json"


def same(a, b):
    if isinstance(a, dict) and isinstance(b, dict):
        return a.keys() == b.keys() and all(same(a[k], b[k]) for k in a)
    if isinstance(a, list) and isinstance(b, list):
        return len(a) == len(b) and all(same(x, y) for x, y in zip(a, b, strict=False))
    if isinstance(a, int | float) and isinstance(b, int | float) and not isinstance(a, bool):
        return abs(a - b) <= 1e-13 * max(1.0, abs(b))
    return a == b


if "--check" in sys.argv[1:]:
    if not same(json.loads(out.read_text(encoding="utf-8")), json.loads(json.dumps(doc))):
        sys.exit(f"{out} is out of date: run python vectors/generators/fm_pll_demodulate.py")
    print(f"{out} is up to date")
    sys.exit(0)
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
out.write_text(head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n", encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
