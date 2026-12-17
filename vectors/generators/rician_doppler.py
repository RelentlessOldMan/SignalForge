"""Writes vectors/cases/rician_doppler.json, stdlib only (ADR 0932).

Rician Doppler fading (conventions: Channel, Doppler fading): a line-of-sight sinusoid at angle
a_0 plus the Clarke scatter,

    g[n] = sqrt(K/(K+1)) e^(j 2 pi u[n]) + sqrt(1/(K+1)) g_s[n],

u = c - round(c), c = nu cos(a_0) n, nu = doppler_hz/sample_rate. The scatter is random and the
streams differ between languages, so the vectors hold only K = infinity, where the gain is the
line-of-sight sinusoid alone and nothing is drawn, and the invalid arguments. It does not import
NumPy or SignalForge.

Run from the repo root: python vectors/generators/rician_doppler.py [--check]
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
EIGHTHS = [complex(1, 0), complex(H, H), complex(0, 1), complex(-H, H),
           complex(-1, 0), complex(-H, -H), complex(0, -1), complex(H, -H)]  # fmt: skip


def line_of_sight(x, fd, fs, angle):
    f = fd / fs * math.cos(angle)
    out = []
    for n, z in enumerate(x):
        c = f * n
        out.append(z * cmath.exp(2j * math.pi * (c - round(c))))
    return out


def cx(v):
    return {"re": [z.real for z in v], "im": [z.imag for z in v]}


def add(name, x, fd, fs, angle, expected=None, source=SRC, tol=TOL, **kw):
    got = line_of_sight(x, fd, fs, angle)
    if expected is not None:
        for e, g in zip(expected, got, strict=True):
            assert abs(e - g) <= 1e-14, (name, e, g)
    cases.append({"id": f"rician_doppler_fading.{name}", "op": "rician_doppler_fading",
                  "args": {"samples": cx(x), "doppler_hz": fd, "sample_rate": fs,
                           "k_factor": "inf", "seed": 7, "los_angle": angle, **kw},
                  "expected": cx(got if expected is None else expected),
                  "tol": tol, "source": source})  # fmt: skip


def bad(name, why, **kw):
    args = {"samples": cx([1 + 0j, 1j]), "doppler_hz": 10.0, "sample_rate": 100.0,
            "k_factor": 2.0, "seed": 1, **kw}  # fmt: skip
    cases.append({"id": f"rician_doppler_fading.{name}", "op": "rician_doppler_fading",
                  "args": args, "error": "invalid_argument", "source": why})  # fmt: skip


ONES = [1 + 0j] * 8
add("head_on_by_hand", ONES, 125.0, 1000.0, 0.0, expected=EIGHTHS, tol=TOL_HAND,
    source="by hand: K infinite leaves the line of sight at angle 0, a tone at fs/8 turning "
    "n eighths of a cycle")  # fmt: skip
add("behind_by_hand", ONES, 125.0, 1000.0, math.pi,
    expected=[EIGHTHS[-n % 8] for n in range(8)], tol=TOL_HAND,
    source="by hand: angle pi gives the tone at minus the Doppler frequency")  # fmt: skip
add("sixty_degrees_by_hand", ONES, 250.0, 1000.0, math.pi / 3,
    expected=EIGHTHS, tol={"abs": 1e-14, "rel": 0},
    source="by hand: cos(pi/3) = 1/2 to rounding, so 250 Hz at 1 kHz gives fs/8")  # fmt: skip
add("samples_by_hand", [2 + 0j, 1j, -1 + 0j, 0.5 - 0.5j], 125.0, 1000.0, 0.0,
    expected=[2 + 0j, 1j * EIGHTHS[1], -1 * EIGHTHS[2], (0.5 - 0.5j) * EIGHTHS[3]],
    tol=TOL_HAND, source="by hand: the head-on tone times the samples")  # fmt: skip
add("no_doppler_by_hand", [2 + 0j, -1j], 0.0, 1000.0, 1.0, expected=[2 + 0j, -1j],
    tol=TOL_HAND, source="by hand: no Doppler leaves the samples")  # fmt: skip
add("empty_by_hand", [], 10.0, 100.0, 0.0, expected=[],
    source="by hand: no samples in, none out")  # fmt: skip

X = [complex(math.cos(0.3 * n), 0.5 * math.sin(0.7 * n)) for n in range(40)]
add("oblique", X, 90.0, 1000.0, 0.8, num_sinusoids=4)
add("slow", X, 5.0, 48000.0, -2.1)

bad("negative_k", "k_factor must not be negative", k_factor=-1.0)
bad("nan_k", "k_factor must not be NaN", k_factor="nan")
bad("nan_angle", "los_angle must be finite", los_angle="nan")
bad("infinite_angle", "los_angle must be finite", los_angle="inf")
bad("no_sinusoids", "num_sinusoids must be at least 1", num_sinusoids=0)
bad("too_many_sinusoids", "num_sinusoids must be at most 2^20 (ADR 0947)", num_sinusoids=2**20 + 1)
bad("negative_doppler", "doppler_hz must not be negative", doppler_hz=-1.0)
bad("zero_sample_rate", "sample_rate must be positive", sample_rate=0.0)
bad("negative_seed", "seed must not be negative", seed=-1)

doc = {
    "schema": 1,
    "suite": "rician_doppler",
    "description": "Rician Doppler fading at K = infinity, the line of sight alone (conventions: "
    "Channel, Doppler fading; ADR 0932).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "rician_doppler.json"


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
        sys.exit(f"{out} is out of date: run python vectors/generators/rician_doppler.py")
    print(f"{out} is up to date")
    sys.exit(0)
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
out.write_text(head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n", encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
