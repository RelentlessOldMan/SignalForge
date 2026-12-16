"""Writes vectors/cases/fm_emphasis.json, stdlib only (ADR 0927).

FM pre-emphasis and de-emphasis (conventions: Analog modulation): with T = 1/(time_constant *
sample_rate), a = e^-T and c = 1 - a = -expm1(-T),

    de-emphasis   y[n] = c x[n] + a y[n-1],      y[-1] = 0
    pre-emphasis  y[n] = (x[n] - a x[n-1])/c,    x[-1] = 0

the one-pole low-pass of unit DC gain and its exact inverse. It does not import NumPy or
SignalForge.

- Steps and impulses are by hand: de-emphasis gives 1 - a^(n+1) and c a^n, pre-emphasis 1/c then
  1, and 1/c, -a/c, then 0.
- De-emphasis of a pre-emphasized message is the message; that case's input is the generator's
  pre-emphasis and its expected value the message itself.
- The rest run the recurrences.

Run from the repo root: python vectors/generators/fm_emphasis.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write (numbers
within 1e-13, since C math libraries can differ in the last bit).
"""

import json
import math
import pathlib
import sys

cases = []
SRC = "the conventions recurrence run step by step (this generator)"


def coefficients(tau, fs):
    t = 1.0 / (tau * fs)
    return math.exp(-t), -math.expm1(-t)


def de(x, tau, fs):
    a, c = coefficients(tau, fs)
    out, prev = [], 0.0
    for v in x:
        prev = c * v + a * prev
        out.append(prev)
    return out


def pre(x, tau, fs):
    a, c = coefficients(tau, fs)
    return [(v - a * (x[n - 1] if n else 0.0)) / c for n, v in enumerate(x)]


def add(op, name, x, tau, fs, expected=None, source=SRC, tol=None):
    got = (de if op == "fm_deemphasis" else pre)(x, tau, fs)
    if expected is not None:
        assert len(got) == len(expected)
        for p, q in zip(expected, got, strict=True):
            assert abs(p - q) <= 1e-12 * max(1.0, abs(p)), (name, p, q)
    cases.append({"id": f"{op}.{name}", "op": op,
                  "args": {"message": x, "time_constant": tau, "sample_rate": fs},
                  "expected": got if expected is None else expected,
                  "tol": tol or {"abs": 1e-12, "rel": 1e-12}, "source": source})  # fmt: skip


# tau * fs = 2, so T = 1/2
a, c = math.exp(-0.5), -math.expm1(-0.5)
HAND = {"abs": 1e-15, "rel": 1e-15}
add("fm_deemphasis", "step_by_hand", [1.0] * 8, 1e-3, 2000.0,
    expected=[1 - a ** (n + 1) for n in range(8)],
    source="by hand: a step gives 1 - a^(n+1), a = e^-0.5", tol=HAND)  # fmt: skip
add("fm_deemphasis", "impulse_by_hand", [1.0] + [0.0] * 7, 1e-3, 2000.0,
    expected=[c * a**n for n in range(8)],
    source="by hand: an impulse gives c a^n, a = e^-0.5, c = 1 - a", tol=HAND)  # fmt: skip
add("fm_preemphasis", "step_by_hand", [1.0] * 6, 1e-3, 2000.0, expected=[1 / c] + [1.0] * 5,
    source="by hand: a step gives 1/c, then (1 - a)/c = 1", tol=HAND)  # fmt: skip
add("fm_preemphasis", "impulse_by_hand", [1.0, 0.0, 0.0, 0.0], 1e-3, 2000.0,
    expected=[1 / c, -a / c, 0.0, 0.0],
    source="by hand: an impulse gives 1/c, -a/c, then 0", tol=HAND)  # fmt: skip

MSG = [math.sin(2 * math.pi * 3000 * n / 48000) + 0.3 * math.cos(2 * math.pi * 11000 * n / 48000)
       for n in range(64)]  # fmt: skip
add("fm_preemphasis", "broadcast_75us", MSG, 75e-6, 48000.0)
add("fm_deemphasis", "broadcast_75us", MSG, 75e-6, 48000.0)
add("fm_deemphasis", "broadcast_50us", MSG, 50e-6, 48000.0)
add("fm_deemphasis", "of_preemphasis", pre(MSG, 50e-6, 48000.0), 50e-6, 48000.0, expected=MSG,
    source="by hand: de-emphasis undoes pre-emphasis, so the result is the message, "
    "sin(2 pi 3000 n/48000) + 0.3 cos(2 pi 11000 n/48000)")  # fmt: skip
add("fm_deemphasis", "long_time_constant", MSG[:16], 1e6, 1e6,
    source=SRC + "; T = 1e-12, where c needs expm1")  # fmt: skip
add("fm_deemphasis", "short_time_constant", MSG[:8], 1e-300, 1e-20,
    expected=MSG[:8],
    source="by hand: tau fs = 1e-320, so T is past the doubles, a = 0, c = 1, and the message "
    "passes unchanged", tol={"abs": 0, "rel": 0})  # fmt: skip
for op in ("fm_deemphasis", "fm_preemphasis"):
    add(op, "empty_by_hand", [], 75e-6, 48000.0, expected=[],
        source="by hand: no samples in, none out")  # fmt: skip
    for name, args, why in (
        ("zero_time_constant", {"time_constant": 0.0}, "time_constant must be positive"),
        ("infinite_sample_rate", {"sample_rate": "inf"}, "sample_rate must be finite"),
        ("nan_message", {"message": [1.0, "nan"]}, "message must be finite"),
        ("product_past_the_doubles", {"time_constant": 1e200, "sample_rate": 1e200},
         "time_constant*sample_rate must be finite"),
        ("product_underflows", {"time_constant": 1e-200, "sample_rate": 1e-200},
         "time_constant*sample_rate must be positive: 1e-400 rounds to 0"),
    ):  # fmt: skip
        base = {"message": [1.0, 2.0], "time_constant": 75e-6, "sample_rate": 48000.0}
        cases.append({"id": f"{op}.{name}", "op": op, "args": base | args,
                      "error": "invalid_argument", "source": why})  # fmt: skip
cases.append({"id": "fm_preemphasis.result_past_the_doubles", "op": "fm_preemphasis",
              "args": {"message": [1e300], "time_constant": 1.0, "sample_rate": 1e10},
              "error": "invalid_argument",
              "source": "by hand: c = 1e-10 to rounding, and 1e300/c is past the doubles"})  # fmt: skip

doc = {
    "schema": 1,
    "suite": "fm_emphasis",
    "description": "FM pre-emphasis and de-emphasis (conventions: Analog modulation; ADR 0927).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "fm_emphasis.json"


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
        sys.exit(f"{out} is out of date: run python vectors/generators/fm_emphasis.py")
    print(f"{out} is up to date")
    sys.exit(0)
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
out.write_text(head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n", encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
