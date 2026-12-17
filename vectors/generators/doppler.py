"""Writes vectors/cases/doppler.json, stdlib only (ADRs 0931, 0933, 0947).

Doppler fading and Doppler multipath (conventions: Channel, Doppler fading): the gains are drawn
and the streams differ between languages, so the vectors hold only what draws nothing: no samples
in gives none out, and the invalid arguments, among them the num_sinusoids cap of ADR 0947. It
does not import NumPy or SignalForge.

Run from the repo root: python vectors/generators/doppler.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write (numbers
within 1e-13).
"""

import json
import pathlib
import sys

cases = []


def cx(v):
    return {"re": [z.real for z in v], "im": [z.imag for z in v]}


FADING = {"samples": cx([1 + 0j, 1j]), "doppler_hz": 10.0, "sample_rate": 100.0, "seed": 1}
MULTIPATH = FADING | {"delays": [0, 2], "powers": [0.5, 0.5]}


def bad(op, base, name, why, **kw):
    cases.append({"id": f"{op}.{name}", "op": op, "args": base | kw,
                  "error": "invalid_argument", "source": why})  # fmt: skip


for op, base in (("doppler_fading", FADING), ("doppler_multipath", MULTIPATH)):
    cases.append({"id": f"{op}.empty", "op": op, "args": base | {"samples": cx([])},
                  "expected": cx([]), "tol": {"abs": 0, "rel": 0},
                  "source": "no samples in, none out"})  # fmt: skip
    bad(op, base, "no_sinusoids", "num_sinusoids must be at least 1", num_sinusoids=0)
    bad(op, base, "too_many_sinusoids", "num_sinusoids must be at most 2^20 (ADR 0947)",
        num_sinusoids=2**20 + 1)  # fmt: skip
    bad(op, base, "negative_doppler", "doppler_hz must not be negative", doppler_hz=-1.0)
    bad(op, base, "zero_sample_rate", "sample_rate must be positive", sample_rate=0.0)
    bad(op, base, "negative_seed", "seed must not be negative", seed=-1)
bad("doppler_multipath", MULTIPATH, "no_paths", "delays must hold at least one path",
    delays=[], powers=[])  # fmt: skip
bad("doppler_multipath", MULTIPATH, "negative_delay", "delays must not be negative",
    delays=[-1, 2])  # fmt: skip
bad("doppler_multipath", MULTIPATH, "powers_per_delay", "powers must be one per delay",
    powers=[1.0])  # fmt: skip
bad("doppler_multipath", MULTIPATH, "negative_power", "powers must not be negative",
    powers=[0.5, -0.5])  # fmt: skip

doc = {
    "schema": 1,
    "suite": "doppler",
    "description": "Doppler fading and Doppler multipath: empty input and invalid arguments "
    "(conventions: Channel, Doppler fading).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "doppler.json"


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
        sys.exit(f"{out} is out of date: run python vectors/generators/doppler.py")
    print(f"{out} is up to date")
    sys.exit(0)
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
out.write_text(head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n", encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
