"""Writes vectors/cases/msk.json from first principles, using only the Python standard library.

It does not import NumPy or SignalForge.

- msk_modulate: the FSK phase definition with h = 1/2 (conventions: Bits and symbols, MSK),
  evaluated with math; one case is also written out by hand.
- msk_demodulate: noiseless waveforms decide the bits they carry (the expected value is the
  input, not a detector's output), and hand-built changes to them decide what is worked out by
  hand: negating Q around one odd boundary flips the two bits either side of it, negating the
  whole waveform flips only the first bit (the detector takes the phase at time 0 as 0), and a
  zero waveform ties every boundary to +1.
- msk_ber_theory: 2p(1 - p) with p = erfc(sqrt(Eb/N0))/2, erfc from its Maclaurin series in
  80-digit decimal (not math.erfc), and 0 dB also by hand.

Run from the repo root: python vectors/generators/msk.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write (numbers
within 1e-14, since C math libraries can differ in the last bit).
"""

import json
import math
import pathlib
import sys
from decimal import Decimal, getcontext

cases = []


def modulate(bits, sps):
    out, start = [], 0
    for b in bits:
        a = 2 * b - 1
        for n in range(sps):
            phi = math.pi * 0.5 * (start + a * n / sps)
            out.append(complex(math.cos(phi), math.sin(phi)))
        start += a
    return out


def cx(z):
    return {"re": [v.real for v in z], "im": [v.imag for v in z]}


def bits_of(seed, n):
    # a small LCG, only to spread the bits around
    out, x = [], seed
    for _ in range(n):
        x = (1103515245 * x + 12345) % 2**31
        out.append((x >> 16) & 1)
    return out


def add(cid, op, args, expected, source, tol=None):
    c = {"id": cid, "op": op, "args": args, "expected": expected}
    if tol is not None:
        c["tol"] = tol
    c["source"] = source
    cases.append(c)


def err(cid, op, args, source):
    cases.append({"id": cid, "op": op, "args": args, "error": "invalid_argument", "source": source})


# ---- msk_modulate
r = math.sqrt(0.5)
hand = [1, complex(r, r), 1j, complex(r, r), 1, complex(r, -r)]
assert max(abs(a - b) for a, b in zip(hand, modulate([1, 0, 0], 2))) < 1e-15
add("msk_modulate.by_hand", "msk_modulate", {"bits": [1, 0, 0], "samples_per_symbol": 2},
    cx(hand), "by hand: bit 1 turns the phase up pi/4 a sample from 0, bit 0 down from pi/2, "
    "and bit 0 again down from 0: 1, e^{j pi/4}, j, e^{j pi/4}, 1, e^{-j pi/4}",
    {"abs": 1e-15, "rel": 0})
MOD_SRC = ("the FSK phase definition with order 2 and h = 1/2 (conventions: Bits and symbols, "
           "MSK), evaluated with math")
for sps, n in ((8, 20), (3, 15), (1, 12)):
    b = bits_of(sps * 5 + 1, n)
    add(f"msk_modulate.sps{sps}", "msk_modulate", {"bits": b, "samples_per_symbol": sps},
        cx(modulate(b, sps)), MOD_SRC, {"abs": 1e-12, "rel": 0})
add("msk_modulate.empty", "msk_modulate", {"bits": [], "samples_per_symbol": 4},
    {"re": [], "im": []}, "by hand: no bits, no samples")
add("msk_modulate.empty_largest_samples_per_symbol", "msk_modulate",
    {"bits": [], "samples_per_symbol": 2147483647},
    {"re": [], "im": []}, "by hand: no bits, no samples, nothing as long as one symbol is made "
    "(ADR 0976)")
err("msk_modulate.sps_0", "msk_modulate", {"bits": [0], "samples_per_symbol": 0},
    "samples_per_symbol must be at least 1")
err("msk_modulate.bit_2", "msk_modulate", {"bits": [0, 2], "samples_per_symbol": 4},
    "bits must be 0 or 1")

# ---- msk_demodulate
for sps, n in ((2, 16), (4, 24), (8, 31), (5, 9)):
    b = bits_of(sps * 13 + 3, n)
    add(f"msk_demodulate.noiseless_sps{sps}", "msk_demodulate",
        {"samples": cx(modulate(b, sps)), "samples_per_symbol": sps}, b,
        "the bits that were modulated: each boundary's matched filter sees +-sps on its axis")
B = [1, 1, 0, 1, 0, 0]
x = modulate(B, 4)
for i in range(3 * 4 - 3, 3 * 4 + 4):
    x[i] = complex(x[i].real, -x[i].imag)
add("msk_demodulate.q_flipped", "msk_demodulate", {"samples": cx(x), "samples_per_symbol": 4},
    [1, 1, 1, 0, 0, 0],
    "by hand: Q negated over the window of boundary 3 (odd, so Q) flips that one decision, and "
    "with it bits 2 and 3, each the product of the decisions either side; the even boundaries "
    "read I, which is untouched")
x = [-0.3 * v for v in modulate(B, 4)]
add("msk_demodulate.negated", "msk_demodulate", {"samples": cx(x), "samples_per_symbol": 4},
    [0, 1, 0, 1, 0, 0],
    "by hand: a phase of pi flips every decision but the one taken as +1 at time 0, so only the "
    "first bit flips; the scale changes nothing")
add("msk_demodulate.zeros", "msk_demodulate",
    {"samples": cx([0j] * 12), "samples_per_symbol": 3}, [1, 0, 1, 0],
    "by hand: every matched filter gives 0, which decides +1, so the bits alternate 1, 0 from the "
    "sign (-1)^k of odd boundaries")
add("msk_demodulate.real_input", "msk_demodulate",
    {"samples": [1.0, 1.0, 1.0, 1.0], "samples_per_symbol": 2}, [1, 0],
    "by hand: Q is 0 at boundary 1 (a tie, +1) and I is positive at boundary 2, so bit 0 is "
    "(+1)(+1) = 1 and bit 1 is -(+1)(+1), a 0")
A = 1.7e308
add("msk_demodulate.sums_past_the_doubles", "msk_demodulate",
    {"samples": cx([complex(A if 5 <= i <= 7 else -A if i >= 8 else 0.0, A)
                    for i in range(12)]), "samples_per_symbol": 4}, [1, 1, 0],
    "by hand, sps 4, a = 1.7e308: boundary 1 (Q, all a) is +1; boundary 2 reads I over samples "
    "5 ... 11, a(c3 + c2 + c1) - a(1 + c1 + c2 + c3) = -a with c_j = cos(pi j / 8), so -1; boundary 3 "
    "(Q, all a) is +1; bits (+1)(+1), -(-1)(+1), (+1)(-1): 1, 1, 0, the same at any a, though "
    "the sums pass the doubles in sample order (ADR 0971)")
add("msk_demodulate.empty", "msk_demodulate", {"samples": {"re": [], "im": []}, "samples_per_symbol": 4},
    [], "by hand: no samples, no bits")
add("msk_demodulate.empty_largest_samples_per_symbol", "msk_demodulate",
    {"samples": {"re": [], "im": []}, "samples_per_symbol": 2147483647},
    [], "by hand: no samples, no bits; the matched filter of 2^32 - 3 taps is not made "
    "(ADR 0976)")
err("msk_demodulate.sps_1", "msk_demodulate", {"samples": [1.0, 1.0], "samples_per_symbol": 1},
    "samples_per_symbol must be at least 2")
err("msk_demodulate.sps_0", "msk_demodulate", {"samples": [1.0, 1.0], "samples_per_symbol": 0},
    "samples_per_symbol must be at least 2")
err("msk_demodulate.ragged", "msk_demodulate", {"samples": [1.0, 1.0, 1.0], "samples_per_symbol": 2},
    "samples must be a multiple of samples_per_symbol")
err("msk_demodulate.nan", "msk_demodulate",
    {"samples": {"re": [1.0, "nan"], "im": [0.0, 0.0]}, "samples_per_symbol": 2}, "samples must be finite")
err("msk_demodulate.inf_q", "msk_demodulate",
    {"samples": {"re": [1.0, 1.0], "im": [0.0, "inf"]}, "samples_per_symbol": 2}, "samples must be finite")

# ---- msk_ber_theory
getcontext().prec = 80
SQRT_PI = Decimal("1.7724538509055160272981674833411451827975494561223871282138077898529112845910321813749506567385446654")


def erfc(x):
    total, term, n = Decimal(0), x, 0  # term = (-1)^n x^(2n+1)/n!
    while True:
        part = term / (2 * n + 1)
        total += part
        if abs(part) < Decimal(10) ** -70:
            break
        n += 1
        term = -term * x * x / n
    return 1 - 2 / SQRT_PI * total


def ber(db):
    p = erfc((Decimal(10) ** (Decimal(db) / 10)).sqrt()) / 2
    return float(2 * p * (1 - p))


assert abs(erfc(Decimal(1)) - Decimal("0.15729920705028513066")) < Decimal("1e-19")  # erfc(1), tables
assert abs(ber(0) - 0.1449277) < 1e-7  # by hand: p = erfc(1)/2 = 0.0786496, 2p(1 - p) = 0.1449277
for db in (-20, -10, -3, 0, 3, 6, 8, 10, 12):
    assert abs(ber(db) - (lambda p: 2 * p * (1 - p))(math.erfc(math.sqrt(10 ** (db / 10))) / 2)) < 1e-15
    add(f"msk_ber_theory.{db}db", "msk_ber_theory", {"eb_n0_db": db}, ber(db),
        "2p(1 - p), p = erfc(sqrt(Eb/N0))/2, erfc from its Maclaurin series in 80-digit decimal"
        + ("; by hand 0.1449277" if db == 0 else ""), {"abs": 0, "rel": 1e-13})
add("msk_ber_theory.minus_inf", "msk_ber_theory", {"eb_n0_db": "-inf"}, 0.5,
    "by hand: Eb/N0 = 0 makes p = 1/2, and 2(1/2)(1/2) = 1/2")
add("msk_ber_theory.plus_inf", "msk_ber_theory", {"eb_n0_db": "inf"}, 0.0, "by hand: no noise, no errors")
err("msk_ber_theory.nan", "msk_ber_theory", {"eb_n0_db": "nan"}, "Eb/N0 must not be NaN")

doc = {
    "schema": 1,
    "suite": "msk",
    "description": "MSK: the modulator, its coherent detector and its bit error rate (conventions: "
    "Bits and symbols, MSK; MSK BER theory; ADR 0780).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "msk.json"


def same(a, b):
    if isinstance(a, dict) and isinstance(b, dict):
        return a.keys() == b.keys() and all(same(a[k], b[k]) for k in a)
    if isinstance(a, list) and isinstance(b, list):
        return len(a) == len(b) and all(same(x, y) for x, y in zip(a, b))
    if isinstance(a, int | float) and isinstance(b, int | float) and not isinstance(a, bool):
        return abs(a - b) <= 1e-14 * max(1.0, abs(b))
    return a == b


if "--check" in sys.argv[1:]:
    if not same(json.loads(out.read_text(encoding="utf-8")), json.loads(json.dumps(doc))):
        sys.exit(f"{out} is out of date: run python vectors/generators/msk.py")
    print(f"{out} is up to date")
    sys.exit(0)
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
out.write_text(head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n", encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
