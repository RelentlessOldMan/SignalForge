"""Writes vectors/cases/oqpsk.json from first principles, using only the Python standard library.

It does not import NumPy or SignalForge.

- oqpsk_modulate: the definition in the conventions (Bits and symbols, OQPSK), the QPSK levels
  +-1/sqrt 2 held for sps samples, Q half a symbol late; one case is also written out by hand.
- oqpsk_demodulate: noiseless waveforms decide the bits they carry (the expected value is the
  input, not a detector's output), and hand-built samples decide the sums worked out by hand.

Run from the repo root: python vectors/generators/oqpsk.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import json
import math
import pathlib
import sys

cases = []
R = 1 / math.sqrt(2)


def modulate(bits, sps):
    n, half = len(bits) // 2, sps // 2
    if n == 0:
        return []
    re = [0.0] * (n * sps + half)
    im = [0.0] * (n * sps + half)
    for i in range(n):
        for k in range(sps):
            re[i * sps + k] = (1 - 2 * bits[2 * i]) * R
            im[half + i * sps + k] = (1 - 2 * bits[2 * i + 1]) * R
    return [complex(a, b) for a, b in zip(re, im)]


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


# ---- oqpsk_modulate
hand = [complex(R, 0), complex(R, -R), complex(-R, -R), complex(-R, R), complex(0, R)]
assert hand == modulate([0, 1, 1, 0], 2)
add("oqpsk_modulate.by_hand", "oqpsk_modulate", {"bits": [0, 1, 1, 0], "samples_per_symbol": 2},
    cx(hand), "by hand: symbols (1 - j)/sqrt 2 and (-1 + j)/sqrt 2; I holds each for 2 samples "
    "from 0, Q from 1, so Q is 0 for the first sample and I for the last: r, r - jr, -r - jr, "
    "-r + jr, jr with r = 1/sqrt 2")
for sps, n in ((4, 16), (8, 10), (6, 22)):
    b = bits_of(sps * 3 + 7, n)
    add(f"oqpsk_modulate.sps{sps}", "oqpsk_modulate", {"bits": b, "samples_per_symbol": sps},
        cx(modulate(b, sps)), "the definition in the conventions (Bits and symbols, OQPSK)")
add("oqpsk_modulate.empty", "oqpsk_modulate", {"bits": [], "samples_per_symbol": 4},
    {"re": [], "im": []}, "by hand: no bits, no samples (not even the half symbol)")
err("oqpsk_modulate.sps_3", "oqpsk_modulate", {"bits": [0, 1], "samples_per_symbol": 3},
    "samples_per_symbol must be even")
err("oqpsk_modulate.sps_0", "oqpsk_modulate", {"bits": [0, 1], "samples_per_symbol": 0},
    "samples_per_symbol must be at least 2")
err("oqpsk_modulate.odd_bits", "oqpsk_modulate", {"bits": [0, 1, 1], "samples_per_symbol": 4},
    "QPSK needs bit pairs")
err("oqpsk_modulate.bit_2", "oqpsk_modulate", {"bits": [0, 2], "samples_per_symbol": 4},
    "bits must be 0 or 1")

# ---- oqpsk_demodulate
for sps, n in ((2, 20), (4, 24), (10, 30)):
    b = bits_of(sps * 17 + 1, n)
    add(f"oqpsk_demodulate.noiseless_sps{sps}", "oqpsk_demodulate",
        {"samples": cx(modulate(b, sps)), "samples_per_symbol": sps}, b,
        "the bits that were modulated: each sum is +-sps/sqrt 2")
H = [complex(3.0, 9.0), complex(-2.0, -1.0), complex(-0.5, 2.0), complex(1.0, -1.5),
     complex(-4.0, 0.25)]
add("oqpsk_demodulate.by_hand", "oqpsk_demodulate", {"samples": cx(H), "samples_per_symbol": 2},
    [0, 0, 0, 1],
    "by hand, sps 2: I over samples 0, 1 is 3 - 2 = 1 (bit 0) and over 2, 3 is -0.5 + 1 = 0.5 "
    "(bit 0); Q over samples 1, 2 is -1 + 2 = 1 (bit 0) and over 3, 4 is -1.5 + 0.25 = -1.25 "
    "(bit 1); the first Q (9) and the last I (-4) are not read")
A = 1.7e308
add("oqpsk_demodulate.sums_past_the_doubles", "oqpsk_demodulate",
    {"samples": cx([complex(r, q) for r, q in zip([A, A, -A, -A, -A, -A, 0, 0, 0],
                                                   [0, 0, 0, A, A, -A, -A, -A, -A])]),
     "samples_per_symbol": 6}, [1, 1],
    "by hand, sps 6, a = 1.7e308: I over samples 0 ... 5 is 2a - 4a < 0 (bit 1) and Q over "
    "3 ... 8 is 2a - 4a < 0 (bit 1), though summed in order each passes +inf first (ADR 0971)")
add("oqpsk_demodulate.zeros", "oqpsk_demodulate", {"samples": cx([0j] * 10), "samples_per_symbol": 4},
    [0, 0, 0, 0], "by hand: two symbols, every sum 0, and 0 decides bit 0 as QPSK does")
add("oqpsk_demodulate.real_input", "oqpsk_demodulate",
    {"samples": [-1.0, -1.0, 2.0, 2.0, 2.0], "samples_per_symbol": 2}, [1, 0, 0, 0],
    "by hand: I sums -2 (bit 1) and 4 (bit 0), Q is 0 (bit 0)")
add("oqpsk_demodulate.empty", "oqpsk_demodulate", {"samples": {"re": [], "im": []}, "samples_per_symbol": 4},
    [], "by hand: no samples, no bits")
err("oqpsk_demodulate.sps_odd", "oqpsk_demodulate", {"samples": [1.0, 1.0, 1.0, 1.0], "samples_per_symbol": 3},
    "samples_per_symbol must be even")
err("oqpsk_demodulate.half_only", "oqpsk_demodulate", {"samples": [1.0, 1.0], "samples_per_symbol": 4},
    "half a symbol and no symbol: the modulator never writes it")
err("oqpsk_demodulate.ragged", "oqpsk_demodulate", {"samples": [1.0] * 8, "samples_per_symbol": 4},
    "8 samples are not n*4 + 2")
err("oqpsk_demodulate.nan", "oqpsk_demodulate",
    {"samples": {"re": [1.0, 1.0, "nan"], "im": [0.0, 0.0, 0.0]}, "samples_per_symbol": 2},
    "samples must be finite")
err("oqpsk_demodulate.inf_q", "oqpsk_demodulate",
    {"samples": {"re": [1.0, 1.0, 1.0], "im": [0.0, "-inf", 0.0]}, "samples_per_symbol": 2},
    "samples must be finite")

doc = {
    "schema": 1,
    "suite": "oqpsk",
    "description": "Offset QPSK with rectangular pulses and its integrate-and-dump detector "
    "(conventions: Bits and symbols, OQPSK; ADR 0781).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "oqpsk.json"
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
text = head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n"
if "--check" in sys.argv[1:]:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(text):
        sys.exit(f"{out} is out of date: run python vectors/generators/oqpsk.py")
    print(f"{out} is up to date")
    sys.exit(0)
out.write_text(text, encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
