"""Writes vectors/cases/mueller_muller_timing.json, stdlib only (ADR 0924).

Mueller and Muller timing recovery (conventions: Synchronization, Tracking loops): the Gardner
loop's structure, with the decision-directed detector

    e_k = Re{conj(d_k) z_(k-1) - conj(d_(k-1)) z_k},   d = sgn(re) + j sgn(im), +1 at 0,

and e_0 = 0. It does not import NumPy or SignalForge. It runs the recurrence step by step,
reading between samples with the Kaiser-windowed sinc and an I0 power series of its own (as
timing_loop.py does).

- On the grid the kernel is exact, so open-loop cases on a ramp are by hand.
- The rest run the recurrence.

Run from the repo root: python vectors/generators/mueller_muller_timing.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write (numbers
within 1e-13, since C math libraries can differ in the last bit and the loop carries that).
"""

import json
import math
import pathlib
import sys

BETA = 8.0


def i0(x):
    q, term, total, k = x * x / 4, 1.0, 1.0, 1
    while term > total * 1e-18:
        term *= q / (k * k)
        total += term
        k += 1
    return total


def interpolate(y, t, half_width):
    b = math.floor(t)
    f = t - b
    acc = 0j
    for j in range(-half_width + 1, half_width + 1):
        m = b + j
        tt = f - j
        if not 0 <= m < len(y) or abs(tt) >= half_width:
            continue
        if tt == 0:
            s = 1.0
        elif f == 0:
            s = 0.0
        else:
            s = math.sin(math.pi * tt) / (math.pi * tt)
        w = i0(BETA * math.sqrt(max(1 - (tt / half_width) ** 2, 0.0))) / i0(BETA)
        acc += s * w * y[m]
    return acc


def sgn(x):
    return 1.0 if x >= 0 else -1.0


def mm(y, sps, kp, ki, start, half_width):
    symbols, positions, errors = [], [], []
    tau, v = start, 0.0
    while tau <= len(y) - 1:
        z = interpolate(y, tau, half_width)
        e = 0.0
        if symbols:
            p = symbols[-1]
            e = (sgn(z.real) * p.real + sgn(z.imag) * p.imag
                 - sgn(p.real) * z.real - sgn(p.imag) * z.imag)  # fmt: skip
        symbols.append(z)
        positions.append(tau)
        errors.append(e)
        v += ki * e
        tau += min(max(sps - kp * e - v, sps / 2), 3 * sps / 2)
    return symbols, positions, errors


def C(xs):
    return {"re": [complex(z).real for z in xs], "im": [complex(z).imag for z in xs]}


def shaped(n, sps, offset, qpsk):
    """A band-limited burst: symbols from a fixed pattern, each a sinc pulse centred at
    offset + k*sps (a sinc crosses zero at the neighbours with a nonzero slope)."""
    pattern = [(1, 1), (-1, 1), (-1, -1), (1, -1), (1, 1), (1, -1), (-1, 1), (-1, -1)]
    out = []
    for i in range(n):
        acc = 0j
        for k in range(n // sps + 2):
            a, b = pattern[(3 * k + k // 3) % 8]
            x = (i - offset - k * sps) / sps
            p = 1.0 if x == 0 else math.sin(math.pi * x) / (math.pi * x)
            acc += (complex(a, b) / math.sqrt(2) if qpsk else a) * p
        out.append(acc)
    return out


cases = []
OP = "mueller_muller_timing"
SRC = ("the conventions recurrence run step by step, the kernel and I0 by its power series "
       "(this generator)")  # fmt: skip


def add(name, y, sps, kp, ki, start=None, half_width=None, source=SRC, tol=None):
    args = {"samples": C(y), "samples_per_symbol": sps, "kp": kp, "ki": ki}
    if start is not None:
        args["start"] = start
    if half_width is not None:
        args["half_width"] = half_width
    s, p, e = mm(y, sps, kp, ki, 0.0 if start is None else start,
                 8 if half_width is None else half_width)  # fmt: skip
    cases.append({"id": f"{OP}.{name}", "op": OP, "args": args,
                  "expected": {"symbols": C(s), "positions": p, "errors": e},
                  "tol": tol or {"abs": 1e-12, "rel": 0}, "source": source})  # fmt: skip
    return s, p, e


ramp = [complex(n - 6, 3 - n / 2) for n in range(14)]
s, p, e = add(
    "open_loop_on_grid_by_hand", ramp, 4, 0.0, 0.0, start=1.0,
    source="by hand: on the grid the kernel is exact, so the symbols are y[1], y[5], y[9], "
    "y[13] = -5+2.5j, -1+0.5j, 3-1.5j, 7-3.5j; the decisions are -1+j, -1+j, 1-j, 1-j, so "
    "e = Re{conj(d_k) z_k-1 - conj(d_k-1) z_k} = 0, 7.5 - 1.5, -1.5 + 4.5, 4.5 - 10.5",
    tol={"abs": 1e-13, "rel": 0},
)  # fmt: skip
assert p == [1.0, 5.0, 9.0, 13.0]
assert e == [0.0, 6.0, 3.0, -6.0], e
s, p, e = add(
    "zero_parts_by_hand", [1j, 0, 2], 2, 0.0, 0.0,
    source="by hand: z0 = j and z1 = 2 each have a part of exactly 0, which decides +1, so "
    "d0 = 1+j, d1 = 1+j and e1 = (1)(0) + (1)(1) - (1)(2) - (1)(0) = -1",
)  # fmt: skip
assert p == [0.0, 2.0] and e == [0.0, -1.0], e
bpsk = shaped(96, 4, 2.6, False)
qpsk = shaped(96, 4, 2.6, True)
add("open_loop_fractional", qpsk, 4, 0.0, 0.0, start=2.0, half_width=4)
add("closed_loop_bpsk", bpsk, 4, 0.2, 0.01, start=1.0)
add("closed_loop_qpsk", qpsk, 4, 0.2, 0.01, start=1.0)
add("closed_loop_sps2", shaped(60, 2, 0.4, True), 2, 0.3, 0.02, start=0.0, half_width=3)
add("default_start_and_width", qpsk, 4, 0.1, 0.0)
add("step_held_both_ways", qpsk, 4, 40.0, 0.0, start=1.0,
    source=SRC + "; the gain is large enough that the step is held at both limits")  # fmt: skip
held = mm(qpsk, 4, 40.0, 0.0, 1.0, 8)[1]
steps = [b - a for a, b in zip(held, held[1:], strict=False)]
assert 2.0 in steps and 6.0 in steps, steps
add("start_past_end_by_hand", [1, 2, 3], 2, 0.1, 0.0, start=2.5,
    source="by hand: the first position is past the last sample, so nothing is taken")  # fmt: skip
add("empty_by_hand", [], 4, 0.1, 0.01, source="by hand: no samples in, none out")
for name, args, why in (
    ("sps_one", {"samples_per_symbol": 1}, "samples_per_symbol must be at least 2"),
    ("negative_kp", {"kp": -0.1}, "kp must not be negative"),
    ("nan_ki", {"ki": "nan"}, "ki must be finite"),
    ("negative_start", {"start": -1.0}, "start must not be negative"),
    ("zero_half_width", {"half_width": 0}, "half_width must be at least 1"),
    ("infinite_sample", {"samples": {"re": [1.0, "inf"], "im": [0.0, 0.0]}},
     "samples must be finite"),
):  # fmt: skip
    base = {"samples": C([1, 2, 3, 4]), "samples_per_symbol": 2, "kp": 0.1, "ki": 0.01}
    cases.append({"id": f"{OP}.{name}", "op": OP, "args": base | args,
                  "error": "invalid_argument", "source": why})  # fmt: skip

doc = {
    "schema": 1,
    "suite": "mueller_muller_timing",
    "description": "Mueller and Muller timing recovery (conventions: Synchronization, Tracking "
    "loops; ADR 0924).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "mueller_muller_timing.json"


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
        sys.exit(f"{out} is out of date: run python vectors/generators/mueller_muller_timing.py")
    print(f"{out} is up to date")
    sys.exit(0)
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
out.write_text(head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n", encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
