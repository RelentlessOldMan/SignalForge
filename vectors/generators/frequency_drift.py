"""Writes vectors/cases/frequency_drift.json, stdlib only (ADR 0930).

A frequency that drifts linearly (conventions: Channel, Frequency drift): with
nu = fmod(offset_hz, sample_rate)/sample_rate, h = fmod(rate_hz_per_s/sample_rate/sample_rate/2, 1),
c = nu*n + h*n^2 and u = c - round(c),

    y[n] = x[n] e^(j(2 pi u + phase)),

so the frequency is offset_hz at the first sample and rises by rate_hz_per_s each second. It does
not import NumPy or SignalForge.

- With nu and h multiples of 1/8 the angles are multiples of pi/4: those cases are by hand.
- The rest evaluate the formula, nu n + h n^2 in exact fractions of the doubles nu and h.

Run from the repo root: python vectors/generators/frequency_drift.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write (numbers
within 1e-13, since C math libraries can differ in the last bit).
"""

import cmath
import json
import math
import pathlib
import sys
from fractions import Fraction

cases = []
SRC = "the conventions formula, evaluated sample by sample (this generator)"
TOL = {"abs": 1e-12, "rel": 1e-12}
H = math.sqrt(0.5)
EIGHTHS = [complex(1, 0), complex(H, H), complex(0, 1), complex(-H, H),
           complex(-1, 0), complex(-H, -H), complex(0, -1), complex(H, -H)]  # fmt: skip


def drift(x, f, rate, fs, phase):
    nu = math.fmod(f, fs) / fs
    h = math.fmod(rate / fs / fs / 2.0, 1.0)
    out = []
    for n, z in enumerate(x):
        # in exact fractions of the doubles nu and h, so the phase does not lose n^2 rounding
        # errors (ADR 0945)
        c = Fraction(nu) * n + Fraction(h) * (n * n)
        out.append(z * cmath.exp(1j * (2.0 * math.pi * float(c - round(c)) + phase)))
    return out


def cx(v):
    return {"re": [z.real for z in v], "im": [z.imag for z in v]}


def add(name, x, f, rate, fs, phase=0.0, expected=None, source=SRC, tol=TOL):
    got = drift(x, f, rate, fs, phase)
    if expected is not None:
        for e, g in zip(expected, got, strict=True):
            assert abs(e - g) <= 1e-14, (name, e, g)
    cases.append({"id": f"frequency_drift.{name}", "op": "frequency_drift",
                  "args": {"samples": cx(x), "offset_hz": f, "rate_hz_per_s": rate,
                           "sample_rate": fs, "phase": phase},
                  "expected": cx(got if expected is None else expected),
                  "tol": tol, "source": source})  # fmt: skip


def bad(name, why, **kw):
    args = {"samples": cx([1 + 0j, 1j]), "offset_hz": 1.0, "rate_hz_per_s": 1.0,
            "sample_rate": 8.0, **kw}  # fmt: skip
    cases.append({"id": f"frequency_drift.{name}", "op": "frequency_drift", "args": args,
                  "error": "invalid_argument", "source": why})  # fmt: skip


ONES = [1 + 0j] * 8
TOL_HAND = {"abs": 1e-15, "rel": 0}
add("no_drift_is_an_offset_by_hand", ONES, 1000.0, 0.0, 8000.0,
    expected=EIGHTHS, tol=TOL_HAND,
    source="by hand: rate 0 is frequency_offset; fs/8 turns n eighths of a cycle")  # fmt: skip
add("eighth_drift_by_hand", ONES, 0.0, 4.0, 4.0,
    expected=[EIGHTHS[n * n % 8] for n in range(8)], tol=TOL_HAND,
    source="by hand: rate fs^2/4 gives h = 1/8, so n^2 eighths of a cycle: "
    "0, 1, 4, 1, 0, 1, 4, 1")  # fmt: skip
add("falling_drift_by_hand", ONES, 0.0, -4.0, 4.0,
    expected=[EIGHTHS[-n * n % 8] for n in range(8)], tol=TOL_HAND,
    source="by hand: a negative rate conjugates the eighth drift")  # fmt: skip
add("offset_and_drift_by_hand", ONES, 2.0, 4.0, 4.0,
    expected=[EIGHTHS[(4 * n + n * n) % 8] for n in range(8)], tol=TOL_HAND,
    source="by hand: nu = 1/2 and h = 1/8 give 4n + n^2 eighths of a cycle")  # fmt: skip
add("drift_past_a_cycle_by_hand", ONES, 0.0, 3.25, 1.0,
    expected=[EIGHTHS[5 * n * n % 8] for n in range(8)], tol=TOL_HAND,
    source="by hand: rate 3.25 at fs 1 gives h = fmod(1.625, 1) = 5/8, "
    "so 5 n^2 eighths")  # fmt: skip
add("large_drift_keeps_its_fraction_by_hand", ONES, 0.0, 2.0**46 + 0.25, 1.0,
    expected=[EIGHTHS[n * n % 8] for n in range(8)], tol=TOL_HAND,
    source="by hand: h = 2^45 + 1/8 has fraction 1/8, so n^2 eighths; h n^2 unreduced would "
    "round the eighth away by n = 7")  # fmt: skip
add("phase_and_samples_by_hand", [2 + 0j, 1j, -1 + 0j, 0.5 - 0.5j], 0.0, 4.0, 4.0,
    phase=math.pi / 2,
    expected=[2j, (1j) * EIGHTHS[1] * 1j, 1j, (0.5 - 0.5j) * EIGHTHS[1] * 1j], tol=TOL_HAND,
    source="by hand: the eighth drift turns 0, 1, 4, 1 eighths, a quarter turn added, times "
    "the samples")  # fmt: skip
add("huge_offset_by_hand", ONES[:3], 2.0**1000, 0.0, 0.375,
    expected=[1 + 0j, cmath.exp(-2j * math.pi / 3), cmath.exp(2j * math.pi / 3)], tol=TOL_HAND,
    source="by hand: 2^1000 mod 3/8 = 1/4, so nu = 2/3 and the angles are 0, -2 pi/3, "
    "2 pi/3 after rounding to the nearest cycle")  # fmt: skip
add("empty_by_hand", [], 100.0, 10.0, 8000.0, expected=[],
    source="by hand: no samples in, none out")  # fmt: skip

X = [complex(math.cos(0.3 * n), 0.5 * math.sin(0.7 * n)) for n in range(40)]
add("leo_doppler", X, 23000.0, -550.0, 48000.0, phase=0.4)
add("fast_ramp", X, -3000.0, 2.0e7, 48000.0)
add("rate_past_the_rate_squared", X, 100.0, 5.0e9, 48000.0)
add("small_rate", X, 0.0, 1.0e-3, 1.0)

add("long_run_keeps_the_phase", [1 + 0j] * 3000, 0.123, 0.6, 1.0, tol={"abs": 1e-13, "rel": 0},
    source="the conventions formula in exact fractions of nu = 0.123 and h = 0.3 (this "
    "generator); h n^2 rounded to a double first is off by 1e-9 rad here (ADR 0945)")  # fmt: skip
bad("nan_offset", "offset_hz must be finite", offset_hz="nan")
bad("infinite_rate", "rate_hz_per_s must be finite", rate_hz_per_s="inf")
bad("rate_overflows", "rate_hz_per_s/sample_rate^2 must be finite",
    rate_hz_per_s=1.0e300, sample_rate=1.0e-10)  # fmt: skip
bad("zero_rate", "sample_rate must be positive", sample_rate=0.0)
bad("negative_rate", "sample_rate must be positive", sample_rate=-8.0)
bad("infinite_sample_rate", "sample_rate must be finite", sample_rate="inf")
bad("nan_phase", "phase must be finite", phase="nan")

doc = {
    "schema": 1,
    "suite": "frequency_drift",
    "description": "A linear frequency drift (conventions: Channel, Frequency drift; ADR 0930).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "frequency_drift.json"


def same(p, q):
    if isinstance(p, dict) and isinstance(q, dict):
        return p.keys() == q.keys() and all(same(p[k], q[k]) for k in p)
    if isinstance(p, list) and isinstance(q, list):
        return len(p) == len(q) and all(same(x, y) for x, y in zip(p, q, strict=False))
    if isinstance(p, int | float) and isinstance(q, int | float) and not isinstance(p, bool):
        return abs(p - q) <= 1e-13 * max(1.0, abs(q))
    return p == q


if "--check" in sys.argv[1:]:
    if not same(json.loads(out.read_text(encoding="utf-8")), json.loads(json.dumps(doc))):
        sys.exit(f"{out} is out of date: run python vectors/generators/frequency_drift.py")
    print(f"{out} is up to date")
    sys.exit(0)
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
out.write_text(head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n", encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
