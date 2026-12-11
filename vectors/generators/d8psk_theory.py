"""Writes vectors/cases/d8psk_theory.json from first principles, using only the Python standard library.

It does not import NumPy or SignalForge.

D8PSK with the differential detector in AWGN (conventions: Differential PSK error rates; ADR
0778). With Gray steps, Ps = 2 F(pi/8) and Pb = (2/3)(F(pi/8) + F(3 pi/8)), where F(psi) is the
probability that the phase of y[n] conj(y[n-1]) lies beyond psi on one side. The libraries take
F from Pawula's single integral; here it comes instead from the Fourier series of the phase
difference. Each received phase has the density
p(phi) = e^-g/(2 pi) + sqrt(g) cos(phi) e^(-g sin^2 phi) erfc(-sqrt(g) cos(phi)) / (2 sqrt(pi)),
g = Es/N0; the difference of two independent phases has Fourier coefficients |c_k|^2, with
c_k = integral of p(phi) cos(k phi), so
F(psi) = (pi - psi)/(2 pi) - (1/pi) sum_k |c_k|^2 sin(k psi)/k.
Each c_k is a periodic integral, taken by the trapezoid rule on 4096 points (exact to rounding).
The same series at psi = pi/4 and 3 pi/4 must reproduce the DQPSK vectors in dpsk.json, which
come from Marcum's Q: it is checked before anything is written.

Range: up to 15 dB, no higher. F is (pi - psi)/(2 pi) less a sum of nearly the same size, so
rounding costs about 1e-16/F relative: 3e-12 against the libraries at 15 dB, inside the 1e-11
tolerance, but at 20 dB (Ps near 1e-11) the series disagrees with itself on 8192 points by 1e-6.
A higher Eb/N0 needs another reference.

Run from the repo root: python vectors/generators/d8psk_theory.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import json
import math
import pathlib
import sys

N = 4096
HERE = pathlib.Path(__file__).resolve().parents[1]
cases = []


def pdf(phi, g):
    return (math.exp(-g) / (2 * math.pi) + math.sqrt(g) * math.cos(phi)
            * math.exp(-g * math.sin(phi) ** 2) * math.erfc(-math.sqrt(g) * math.cos(phi))
            / (2 * math.sqrt(math.pi)))


def tails(psis, g):
    """F(psi) for each psi, from the Fourier series of the phase difference."""
    if g == 0:
        return [(math.pi - psi) / (2 * math.pi) for psi in psis]
    phis = [2 * math.pi * j / N - math.pi for j in range(N)]
    p = [pdf(phi, g) for phi in phis]
    out = [(math.pi - psi) / (2 * math.pi) for psi in psis]
    for k in range(1, N // 4):
        c = sum(pj * math.cos(k * phi) for pj, phi in zip(p, phis)) * 2 * math.pi / N
        for i, psi in enumerate(psis):
            out[i] -= c * c * math.sin(k * psi) / k / math.pi
        if c * c < 1e-20:
            break
    else:
        raise AssertionError("series did not converge")
    return out


def lin(db):
    return 0.0 if db == -math.inf else 10 ** (db / 10)


# the series against Marcum's Q: DQPSK Pb = F(pi/4) + F(3 pi/4), Es/N0 = 2 Eb/N0
dpsk = json.loads((HERE / "cases" / "dpsk.json").read_text(encoding="utf-8"))
checked = 0
for case in dpsk["cases"]:
    db = case["args"].get("eb_n0_db")
    if case["op"] == "dqpsk_ber_theory" and "expected" in case and isinstance(db, float) \
            and -10 <= db <= 10:
        f1, f3 = tails([math.pi / 4, 3 * math.pi / 4], 2 * lin(db))
        assert abs((f1 + f3) / case["expected"] - 1) < 1e-11, (db, f1 + f3, case["expected"])
        checked += 1
assert checked >= 5, checked


def add(op, db, value, source, tol):
    cases.append({"id": f"{op}.{'minus_inf' if db == -math.inf else f'{db:g}db'}", "op": op,
                  "args": {"eb_n0_db": "-inf" if db == -math.inf else db}, "expected": value,
                  "tol": tol, "source": source})


SRC = ("the Fourier series of the difference of two received phases (|c_k|^2, each c_k by the "
       "trapezoid rule), independent of the libraries' Pawula integral; the same series "
       "reproduces the DQPSK vectors from Marcum's Q to 1e-11")
TOL = {"abs": 1e-15, "rel": 1e-11}
for db in (-5.0, 0.0, 4.0, 8.0, 12.0, 15.0):
    f1, f3 = tails([math.pi / 8, 3 * math.pi / 8], 3 * lin(db))
    add("d8psk_ser_theory", db, 2 * f1, SRC + ": Ps = 2 F(pi/8)", TOL)
    add("d8psk_ber_theory", db, 2 / 3 * (f1 + f3), SRC + ": Pb = (2/3)(F(pi/8) + F(3 pi/8))", TOL)
f1, f3 = tails([math.pi / 8, 3 * math.pi / 8], 0.0)
assert (2 * f1, 2 / 3 * (f1 + f3)) == (7 / 8, 0.5)
for op, v, why in (("d8psk_ser_theory", 7 / 8, "7 of 8 steps wrong"),
                   ("d8psk_ber_theory", 0.5, "half the bits")):
    add(op, -math.inf, v, f"by hand: Eb/N0 = 0 makes every decision a fair guess: {why}",
        {"abs": 1e-15, "rel": 0})
    cases.append({"id": f"{op}.inf", "op": op, "args": {"eb_n0_db": "inf"}, "expected": 0.0,
                  "tol": {"abs": 0, "rel": 0}, "source": "by hand: no noise, no errors"})
    cases.append({"id": f"{op}.nan", "op": op, "args": {"eb_n0_db": "nan"},
                  "error": "invalid_argument", "source": "Eb/N0 must not be NaN"})

doc = {
    "schema": 1,
    "suite": "d8psk_theory",
    "description": "D8PSK symbol and bit error rates with the differential detector in AWGN "
                   "(conventions: Differential PSK error rates; ADR 0778).",
    "cases": cases,
}
out = HERE / "cases" / "d8psk_theory.json"
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
text = head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n"
if "--check" in sys.argv[1:]:
    old = json.loads(out.read_text(encoding="utf-8"))
    new = json.loads(text)
    same = len(old["cases"]) == len(new["cases"]) and all(
        {k: v for k, v in a.items() if k != "expected"} == {k: v for k, v in b.items()
                                                             if k != "expected"}
        and (("expected" in a) == ("expected" in b))
        and (a.get("expected") == b.get("expected")
             or abs(a["expected"] - b["expected"]) <= 1e-14 * abs(b["expected"]))
        for a, b in zip(old["cases"], new["cases"]))
    if not same or {k: v for k, v in old.items() if k != "cases"} != \
            {k: v for k, v in new.items() if k != "cases"}:
        sys.exit(f"{out} is out of date: run python vectors/generators/d8psk_theory.py")
    print(f"{out} is up to date")
    sys.exit(0)
out.write_text(text, encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
