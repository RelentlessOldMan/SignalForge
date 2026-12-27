"""Writes vectors/cases/psk16_theory.json, stdlib only.

Exact symbol and bit error rates of Gray 16-PSK in AWGN with coherent hard decisions
(conventions: EVM and BER; ADR 0783). Es = 4 Eb. The received phase has the density
f(phi) = e^-g/(2 pi) + sqrt(g) cos(phi) e^(-g sin^2 phi) erfc(-sqrt(g) cos(phi))/(2 sqrt(pi)),
g = Es/N0; each sector's probability is its integral, by Simpson's rule with a Richardson step,
erfc from Python's math module. This is independent of the libraries, which use Pawula's form
of the tail. The symbol error rate is 1 minus the own sector's probability. The bit error rate
weighs every sector by the Hamming distance between the Gray labels, counted here by brute
force over all 16 points, not from the telescoped form in the convention.

Run from the repo root: python vectors/generators/psk16_theory.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import json
import math
import pathlib
import sys

cases = []


def simpson(f, a, b, n):
    h = (b - a) / n
    return h / 3 * (f(a) + f(b) + sum((4 if i % 2 else 2) * f(a + i * h) for i in range(1, n)))


def richardson(f, a, b, n):
    s1, s2 = simpson(f, a, b, n), simpson(f, a, b, 2 * n)
    return s2 + (s2 - s1) / 15


def sector_masses(g):
    """Probability of each sector offset d = -7..8 (sector d centred on d pi/8) for point 0."""
    if g == 0:
        return {d: 1 / 16 for d in range(-7, 9)}
    root = math.sqrt(g)

    def density(phi):
        c, s = math.cos(phi), math.sin(phi)
        return (math.exp(-g) / (2 * math.pi)
                + root * c * math.exp(-g * s * s) * math.erfc(-root * c) / (2 * math.sqrt(math.pi)))

    w = math.pi / 16
    # the density is even in phi: sector d and -d have the same mass; integrate 0..pi in halves
    half = {}
    for d in range(0, 9):
        lo, hi = max(0.0, (2 * d - 1) * w), min(math.pi, (2 * d + 1) * w)
        half[d] = richardson(density, lo, hi, 4000)
    m = {0: 2 * half[0], 8: 2 * half[8]}
    for d in range(1, 8):
        m[d] = m[-d] = half[d]
    return m


def gray(p):
    return p ^ (p >> 1)


def weights():
    # mean number of differing bits between the label at p and the label at p + d, over p
    return {d: sum(bin(gray(p) ^ gray((p + d) % 16)).count("1") for p in range(16)) / 16
            for d in range(-7, 9)}


W = weights()
assert [W[d] for d in range(0, 9)] == [0, 1, 2, 2, 2, 2.5, 3, 2.5, 2]


def rates(eb_n0):
    m = sector_masses(4 * eb_n0)
    total = sum(m.values())
    assert abs(total - 1) < 1e-12, total
    ser = sum(v for d, v in m.items() if d != 0)
    ber = sum(W[d] * v for d, v in m.items()) / 4
    return ber, ser


def add(op, db, value, source, tol):
    name = {math.inf: "inf", -math.inf: "minus_inf"}.get(db, f"{db:g}db")
    cases.append({"id": f"{op}.{name}", "op": op,
                  "args": {"eb_n0_db": {math.inf: "inf", -math.inf: "-inf"}.get(db, db)},
                  "expected": value, "tol": tol, "source": source})


SRC = ("the received phase's density integrated over each sector (Simpson, Richardson step), the "
       "BER weighing every sector by the Gray labels' Hamming distance counted over all 16 points; "
       "independent of the libraries' Pawula form; rel 1e-11 covers both integrations")
add("psk16_ber_theory", -math.inf, 0.5, "by hand: Eb/N0 = 0 makes every decision a fair guess: "
    "half the bits", {"abs": 1e-15, "rel": 0})
add("psk16_ser_theory", -math.inf, 15 / 16, "by hand: Eb/N0 = 0 makes every decision a fair "
    "guess: 15 of 16 points wrong", {"abs": 1e-15, "rel": 0})
assert all(abs(a - b) < 1e-15 for a, b in zip(rates(0.0), (0.5, 15 / 16)))
for db in (-300.0, -100.0, -60.0, -40.0, -30.0, -20.0, -10.0, -3.0, 0.0, 4.0, 8.0, 12.0, 16.0, 20.0,
           24.0):
    ber, ser = rates(10 ** (db / 10))
    add("psk16_ber_theory", db, ber, SRC, {"abs": 0, "rel": 1e-11})
    add("psk16_ser_theory", db, ser, SRC, {"abs": 0, "rel": 1e-11})
# high Eb/N0: the nearest-neighbour terms, erfc(sqrt(Es/N0) sin(pi/16)) for Ps, half that for Pb
for db in (16.0, 20.0, 24.0):
    ber, ser = rates(10 ** (db / 10))
    near = math.erfc(math.sqrt(4 * 10 ** (db / 10)) * math.sin(math.pi / 16))
    assert abs(ser / near - 1) < 0.02 and abs(ber / (near / 4) - 1) < 0.02, (db, ber, ser, near)
# far past the doubles, where Pawula's integrand overflowed to exp(-inf) (ADR 0997)
for db in (3005.0, 3040.0, 3076.0):
    for op in ("psk16_ber_theory", "psk16_ser_theory"):
        add(op, db, 0.0, "by hand: past the doubles: Ps <= erfc(sqrt(Es/N0) sin(pi/16)) <= exp(-Es/N0 sin^2(pi/16)), below 5e-324 by far past about 30 dB, and Pb <= Ps (ADR 0997)", {"abs": 0, "rel": 0})
for op in ("psk16_ber_theory", "psk16_ser_theory"):
    cases.append({"id": f"{op}.inf", "op": op, "args": {"eb_n0_db": "inf"}, "expected": 0.0,
                  "tol": {"abs": 0, "rel": 0}, "source": "by hand: no noise, no errors"})
    cases.append({"id": f"{op}.nan", "op": op, "args": {"eb_n0_db": "nan"},
                  "error": "invalid_argument", "source": "Eb/N0 must not be NaN"})

doc = {
    "schema": 1,
    "suite": "psk16_theory",
    "description": "Exact symbol and bit error rates of Gray 16-PSK in AWGN (conventions: EVM and "
                   "BER; ADR 0783).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "psk16_theory.json"
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
text = head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n"
if "--check" in sys.argv[1:]:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(text):
        sys.exit(f"{out} is out of date: run python vectors/generators/psk16_theory.py")
    print(f"{out} is up to date")
    sys.exit(0)
out.write_text(text, encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
