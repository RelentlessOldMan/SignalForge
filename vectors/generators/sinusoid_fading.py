"""Writes vectors/cases/sinusoid_fading.json, stdlib only (ADR 0931).

Sum-of-sinusoids flat fading (conventions: Channel, Doppler fading): with nu = doppler_hz /
sample_rate, M angles a_m and phases p_m, f_m = nu cos(a_m), c = f_m n and u = c - round(c),

    g[n] = M^(-1/2) sum_m e^(j(2 pi u + p_m)),   y[n] = x[n] g[n].

It does not import NumPy or SignalForge.

- With nu = 1/8 and angles 0 and pi the sinusoids turn whole eighths of a cycle each sample:
  those cases are by hand.
- The rest evaluate the formula.

Run from the repo root: python vectors/generators/sinusoid_fading.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write (numbers
within 1e-13, since C math libraries can differ in the last bit).
"""

import cmath
import json
import math
import pathlib
import sys

cases = []
SRC = "the conventions formula, evaluated sample by sample (this generator)"
TOL = {"abs": 1e-12, "rel": 1e-12}
TOL_HAND = {"abs": 1e-15, "rel": 0}
H = math.sqrt(0.5)


def fading(x, fd, fs, angles, phases):
    nu = fd / fs
    f = [nu * math.cos(a) for a in angles]
    s = 1.0 / math.sqrt(len(angles))
    out = []
    for n, z in enumerate(x):
        g = 0j
        for fm, pm in zip(f, phases, strict=True):
            c = fm * n
            g += cmath.exp(1j * (2.0 * math.pi * (c - round(c)) + pm))
        out.append(z * (s * g))
    return out


def cx(v):
    return {"re": [z.real for z in v], "im": [z.imag for z in v]}


def add(name, x, fd, fs, angles, phases, expected=None, source=SRC, tol=TOL):
    got = fading(x, fd, fs, angles, phases)
    if expected is not None:
        for e, g in zip(expected, got, strict=True):
            assert abs(e - g) <= 1e-14, (name, e, g)
    cases.append({"id": f"sinusoid_fading.{name}", "op": "sinusoid_fading",
                  "args": {"samples": cx(x), "doppler_hz": fd, "sample_rate": fs,
                           "angles": angles, "phases": phases},
                  "expected": cx(got if expected is None else expected),
                  "tol": tol, "source": source})  # fmt: skip


def bad(name, why, **kw):
    args = {"samples": cx([1 + 0j, 1j]), "doppler_hz": 10.0, "sample_rate": 100.0,
            "angles": [0.0, 1.0], "phases": [0.0, 2.0], **kw}  # fmt: skip
    cases.append({"id": f"sinusoid_fading.{name}", "op": "sinusoid_fading", "args": args,
                  "error": "invalid_argument", "source": why})  # fmt: skip


ONES = [1 + 0j] * 8
EIGHTHS = [complex(1, 0), complex(H, H), complex(0, 1), complex(-H, H),
           complex(-1, 0), complex(-H, -H), complex(0, -1), complex(H, -H)]  # fmt: skip
add("one_sinusoid_head_on_by_hand", ONES, 125.0, 1000.0, [0.0], [0.0],
    expected=EIGHTHS, tol=TOL_HAND,
    source="by hand: one sinusoid at angle 0 is a tone at the Doppler frequency, fs/8, "
    "turning n eighths of a cycle")  # fmt: skip
add("one_sinusoid_behind_by_hand", ONES, 125.0, 1000.0, [math.pi], [0.0],
    expected=[EIGHTHS[-n % 8] for n in range(8)], tol=TOL_HAND,
    source="by hand: angle pi gives cos = -1, the tone at minus the Doppler frequency")  # fmt: skip
add("two_opposed_by_hand", ONES, 125.0, 1000.0, [0.0, math.pi], [0.0, 0.0],
    expected=[complex(math.sqrt(2) * EIGHTHS[n].real, 0) for n in range(8)], tol=TOL_HAND,
    source="by hand: angles 0 and pi with zero phases give (e^(j theta) + e^(-j theta))/sqrt 2 "
    "= sqrt 2 cos(n pi/4), a standing wave")  # fmt: skip
add("no_doppler_by_hand", [2 + 0j, -1j, 0.5 + 0.5j], 0.0, 1000.0,
    [0.3, 1.1, 2.0, 4.0], [0.0, math.pi / 2, math.pi, -math.pi / 2],
    expected=[0j, 0j, 0j], tol=TOL_HAND,
    source="by hand: with no Doppler the gain is (1 + j - 1 - j)/2 = 0 at every "
    "sample")  # fmt: skip
add("phases_and_samples_by_hand", [2 + 0j, 1j, -1 + 0j, 0.5 - 0.5j], 125.0, 1000.0,
    [0.0], [math.pi / 2],
    expected=[2j, 1j * EIGHTHS[1] * 1j, -1 * EIGHTHS[2] * 1j, (0.5 - 0.5j) * EIGHTHS[3] * 1j],
    tol=TOL_HAND,
    source="by hand: the head-on tone turned a quarter, times the samples")  # fmt: skip
add("empty_by_hand", [], 10.0, 100.0, [0.0], [0.0], expected=[],
    source="by hand: no samples in, none out")  # fmt: skip

X = [complex(math.cos(0.3 * n), 0.5 * math.sin(0.7 * n)) for n in range(40)]
M8 = [(2 * math.pi * m + 0.37) / 8 for m in range(1, 9)]
P8 = [math.fmod(2.3 * m * m, 2 * math.pi) - math.pi for m in range(8)]
add("eight_sinusoids", X, 100.0, 1000.0, M8, P8)
M16 = [(2 * math.pi * m - 1.2) / 16 for m in range(1, 17)]
P16 = [math.fmod(1.7 * m + 0.1 * m * m, 2 * math.pi) - math.pi for m in range(16)]
add("sixteen_sinusoids_slow", X, 5.0, 48000.0, M16, P16)
add("sixteen_sinusoids_fast", X, 900.0, 2000.0, M16, P16)
add("doppler_past_the_rate", X[:10], 3000.0, 1000.0, M8, P8)

bad("lengths_differ", "angles and phases must be the same length", phases=[0.0])
bad("no_sinusoids", "angles needs at least 1", angles=[], phases=[])
bad("negative_doppler", "doppler_hz must not be negative", doppler_hz=-1.0)
bad("nan_doppler", "doppler_hz must be finite", doppler_hz="nan")
bad("doppler_overflows", "doppler_hz/sample_rate must be finite", doppler_hz=1e300,
    sample_rate=1e-10)  # fmt: skip
bad("zero_sample_rate", "sample_rate must be positive", sample_rate=0.0)
bad("infinite_sample_rate", "sample_rate must be finite", sample_rate="inf")
bad("nan_angle", "angles must be finite", angles=[0.0, "nan"])
bad("infinite_phase", "phases must be finite", phases=[0.0, "inf"])

doc = {
    "schema": 1,
    "suite": "sinusoid_fading",
    "description": "Sum-of-sinusoids flat fading (conventions: Channel, Doppler fading; "
    "ADR 0931).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "sinusoid_fading.json"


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
        sys.exit(f"{out} is out of date: run python vectors/generators/sinusoid_fading.py")
    print(f"{out} is up to date")
    sys.exit(0)
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
out.write_text(head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n", encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
