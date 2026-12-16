"""Writes vectors/cases/ambiguity.json from first principles, using only the Python standard library.
It does not import NumPy or SignalForge.

- ambiguity_function: the narrowband discrete ambiguity function (conventions: Ambiguity
  function; ADR 0916), one row per Doppler frequency f (cycles per sample), lags -(N-1) .. N-1:
  A[f, k] = sum_n x[n+k] exp(j 2 pi f (n+k)) conj(x[n]), the cross_correlation of the
  Doppler-shifted signal with the signal.

For a constant pulse of N ones the expected values are the closed-form geometric sum
exp(j 2 pi f a) (1 - exp(j 2 pi f L)) / (1 - exp(j 2 pi f)), a = max(k, 0), L = N - |k| (L at
f = 0). For other signals they are the direct sum, accumulated with math.fsum on the real and
imaginary parts. A Barker 13 code at zero Doppler is checked to give its 13 and sidelobes of 0 or 1.

Run from the repo root: python vectors/generators/ambiguity.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import cmath
import json
import math
import pathlib
import sys

cases = []


def direct(x, freqs):
    n = len(x)
    rows = []
    for f in freqs:
        row = []
        for k in range(-(n - 1), n):
            terms = [
                x[m + k] * cmath.exp(2j * math.pi * f * (m + k)) * x[m].conjugate()
                for m in range(max(0, -k), min(n, n - k))
            ]
            row.append(
                complex(
                    math.fsum(t.real for t in terms), math.fsum(t.imag for t in terms)
                )
            )
        rows.append(row)
    return rows


def rectangle(n, freqs):
    rows = []
    for f in freqs:
        row = []
        for k in range(-(n - 1), n):
            a, length = max(k, 0), n - abs(k)
            w = cmath.exp(2j * math.pi * f)
            if f == 0:
                row.append(complex(length))
            else:
                row.append(cmath.exp(2j * math.pi * f * a) * (1 - w**length) / (1 - w))
        rows.append(row)
    return rows


def enc(rows):
    return [cenc(row) for row in rows]


def cenc(x):
    return {"re": [z.real for z in x], "im": [z.imag for z in x]}


def case(cid, args, expected, source, tol=1e-12):
    cases.append(
        {
            "id": f"ambiguity_function.{cid}",
            "op": "ambiguity_function",
            "args": args,
            "expected": expected,
            "tol": {"abs": tol, "rel": tol},
            "source": source,
        }
    )


ones = [1.0] * 8
freqs = [0.0, 0.05, 0.125, -0.2, 0.5, 1.25]
exp = rectangle(8, freqs)
got = direct([complex(v) for v in ones], freqs)
assert all(abs(p - q) < 1e-12 for r, s in zip(exp, got) for p, q in zip(r, s))
case(
    "rectangle",
    {"samples": ones, "frequencies": freqs},
    enc(exp),
    "closed-form geometric sum for a constant pulse",
)

barker13 = [1, 1, 1, 1, 1, -1, -1, 1, 1, -1, 1, -1, 1]
rows = direct([complex(v) for v in barker13], [0.0, 1 / 13, 0.3])
zero = [round(z.real) for z in rows[0]]
assert zero[12] == 13 and all(abs(v) <= 1 for i, v in enumerate(zero) if i != 12)
case(
    "barker13",
    {"samples": [float(v) for v in barker13], "frequencies": [0.0, 1 / 13, 0.3]},
    enc(rows),
    "direct sum; zero Doppler gives 13 and sidelobes of 0 or 1",
)

# a short complex signal from fixed values
x = [complex(math.cos(0.7 * m * m), math.sin(1.3 * m) - 0.25) for m in range(7)]
f = [0.0, 0.11, -0.37]
case("complex", {"samples": cenc(x), "frequencies": f}, enc(direct(x, f)), "direct sum")

case(
    "single",
    {"samples": cenc([2 - 1j]), "frequencies": [0.3]},
    enc([[complex(5)]]),
    "one sample: |x|^2 at lag 0 whatever the Doppler",
)

for cid, args, source in (
    ("samples_empty", {"samples": [], "frequencies": [0.0]}, "no samples"),
    ("samples_nan", {"samples": [1.0, "nan"], "frequencies": [0.0]}, "a NaN sample"),
    ("frequencies_empty", {"samples": [1.0], "frequencies": []}, "no frequencies"),
    (
        "frequencies_inf",
        {"samples": [1.0], "frequencies": ["inf"]},
        "an infinite frequency",
    ),
    ("samples_before_frequencies", {"samples": [], "frequencies": []}, "both bad"),
):
    cases.append(
        {
            "id": f"ambiguity_function.{cid}",
            "op": "ambiguity_function",
            "args": args,
            "error": "invalid_argument",
            "source": source,
        }
    )

doc = {
    "schema": 1,
    "suite": "ambiguity",
    "description": "Ambiguity function (conventions: Ambiguity function; ADR 0916).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "ambiguity.json"
if "--check" in sys.argv[1:]:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(json.dumps(doc)):
        sys.exit(f"{out} is out of date: run python vectors/generators/ambiguity.py")
    print(f"{out} is up to date")
    sys.exit(0)
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
out.write_text(
    head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n", encoding="utf-8", newline="\n"
)
print(f"wrote {out} ({len(cases)} cases)")
