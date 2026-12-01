"""Writes vectors/cases/frequency_ratio.json, stdlib only.

Responses evaluated at, and signals produced at, frequencies far past the sample rate (ADR 0666,
ADR 0667, ADR 0668,
ADR 0669): each is periodic in fs, so its value at f is its value at the alias nu = frac(f/fs) of the exact ratio. f/fs = 2^40 + 1/4
has alias 1/4; 2^60, 1e308 and -1.7e308 are whole numbers (alias 0, though 2 pi (f/fs) n
overflows at 1e308); f/fs = +-2^2000/3 at fs = 3 * 2^-1000 overflows, alias +-1/3 exactly
(4^1000 = 1 mod 3). Expected values are the defining sums evaluated directly at the alias.

Run from the repo root: python vectors/generators/frequency_ratio.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import cmath
import fractions
import json
import math
import pathlib
import sys

TOL = {"abs": 1e-9, "rel": 1e-9}
cases = []

BIG = [2.0**40 + 0.25, 2.0**60, 1e308, -1.7e308]
BIG_ALIAS = [0.25, 0.0, 0.0, 0.0]
TINY_RATE = 3 * 2.0**-1000
q = fractions.Fraction(2.0**1000) / fractions.Fraction(TINY_RATE)
assert q - math.floor(q) == fractions.Fraction(1, 3)
OVER = [2.0**1000, -(2.0**1000)]
OVER_ALIAS = [1 / 3, -1 / 3]


def z(nu, n):
    return cmath.exp(-2j * math.pi * nu * n)


def poly(c, nu):
    return sum(v * z(nu, n) for n, v in enumerate(c))


def delay(c, nu):
    return (sum(n * v * z(nu, n) for n, v in enumerate(c)) / poly(c, nu)).real


def enc(values):
    if all(isinstance(v, float) for v in values):
        return values
    return {"re": [v.real for v in values], "im": [v.imag for v in values]}


def add(cid, op, args, want, why):
    cases.append({"id": f"frequency_ratio.{cid}", "op": op, "args": args, "expected": enc(want),
                  "tol": TOL, "source": why})


X = [1.0, -0.5, 0.75, 0.2, -1.1, 0.4]
H = [1.0, 0.5, 0.25, -0.1]
SOS = [[1.0, 0.3, 0.2, 1.0, -0.5, 0.1], [0.5, -0.2, 0.1, 1.0, 0.2, 0.05]]
WHY_BIG = "f/fs = 2^40 + 1/4, 2^60, 1e308, -1.7e308: the value at alias 1/4, 0, 0, 0"
WHY_OVER = "f/fs = +-2^2000/3 overflows: the value at alias +-1/3 of the exact ratio"

for tag, fs, freqs, alias, why in [("big", 1.0, BIG, BIG_ALIAS, WHY_BIG),
                                   ("overflow", TINY_RATE, OVER, OVER_ALIAS, WHY_OVER)]:
    add(f"goertzel_{tag}", "goertzel", {"samples": X, "sample_rate": fs, "frequencies": freqs},
        [poly(X, nu) for nu in alias], "goertzel: sum x[n] e^(-2 pi i nu n); " + why)
    add(f"fir_response_{tag}", "fir_response", {"taps": H, "frequencies": freqs, "sample_rate": fs},
        [poly(H, nu) for nu in alias], "fir_response: sum h[n] e^(-2 pi i nu n); " + why)
    add(f"fir_group_delay_{tag}", "fir_group_delay",
        {"taps": H, "frequencies": freqs, "sample_rate": fs},
        [delay(H, nu) for nu in alias], "fir_group_delay: Re(sum n h z^n / sum h z^n); " + why)
    add(f"sos_response_{tag}", "sos_response", {"sos": SOS, "frequencies": freqs, "sample_rate": fs},
        [math.prod(poly(s[:3], nu) / poly(s[3:], nu) for s in SOS) for nu in alias],
        "sos_response: product of B(z)/A(z), z = e^(-2 pi i nu); " + why)
    add(f"sos_group_delay_{tag}", "sos_group_delay",
        {"sos": SOS, "frequencies": freqs, "sample_rate": fs},
        [sum(delay(s[:3], nu) - delay(s[3:], nu) for s in SOS) for nu in alias],
        "sos_group_delay: sum of numerator minus denominator delays; " + why)
    pos = [(f, nu) for f, nu in zip(freqs, alias) if f >= 0]
    p = [v * v for v in X]
    add(f"modulation_transfer_{tag}", "modulation_transfer",
        {"impulse_response": X, "sample_rate": fs, "frequencies": [f for f, _ in pos]},
        [abs(poly(p, nu)) / sum(p) for _, nu in pos],
        "modulation_transfer: |sum h^2 e^(-2 pi i nu n)| / sum h^2; " + why)

# signal producers (ADR 0667)
XR = [math.cos(2 * math.pi * k / 16) + 0.3 * math.sin(2 * math.pi * 3 * k / 16) for k in range(16)]
for tag, fs, freqs, alias, why in [("big", 1.0, BIG, BIG_ALIAS, WHY_BIG),
                                   ("overflow", TINY_RATE, OVER, OVER_ALIAS, WHY_OVER)]:
    for f, nu in zip(freqs, alias):
        k = BIG.index(f) if tag == "big" else OVER.index(f)
        sub = f"{tag}{k}"
        add(f"tone_{sub}", "tone",
            {"sample_rate": fs, "num_samples": 6, "frequency": f, "amplitude": 1.5, "phase": 0.3},
            [1.5 * cmath.exp(1j * (2 * math.pi * nu * n + 0.3)) for n in range(6)],
            "tone: A e^(j(2 pi nu n + phase)); " + why)
        add(f"real_tone_{sub}", "tone",
            {"sample_rate": fs, "num_samples": 6, "frequency": f, "amplitude": 1.5, "phase": 0.3,
             "complex": False},
            [1.5 * math.cos(2 * math.pi * nu * n + 0.3) for n in range(6)],
            "real tone: A cos(2 pi nu n + phase); " + why)
        add(f"frequency_offset_{sub}", "frequency_offset",
            {"samples": {"re": X, "im": [0.25] * len(X)}, "offset_hz": f, "sample_rate": fs,
             "phase": -0.7},
            [complex(v, 0.25) * cmath.exp(1j * (2 * math.pi * nu * n - 0.7))
             for n, v in enumerate(X)],
            "frequency_offset: x[n] e^(j(2 pi nu n + phase)); " + why)
        add(f"fm_tone_{sub}", "fm_tone",
            {"sample_rate": fs, "num_samples": 6, "carrier": f, "modulator": f / 2 if nu == 0 else f,
             "index": 0.8},
            [math.cos(2 * math.pi * nu * n + 0.8 * math.sin(2 * math.pi * nu * n)) for n in range(6)],
            "fm_tone: cos(2 pi nu_c n + I sin(2 pi nu_m n)), the modulator a whole-number ratio too "
            "where the carrier's is; " + why)
        if nu == 0:
            add(f"frequency_shift_{sub}", "frequency_shift",
                {"samples": XR, "shift": f, "sample_rate": fs}, XR,
                "frequency_shift by a whole number of turns per sample: Re(z) = x; " + why)

# naive oscillators (ADR 0668): u = frac(nu n + phase), phase in cycles, exact in fractions
ALIAS_Q = {0.25: fractions.Fraction(1, 4), 0.0: fractions.Fraction(0),
           1 / 3: fractions.Fraction(1, 3), -1 / 3: fractions.Fraction(-1, 3)}
for tag, fs, freqs, alias, why in [("big", 1.0, BIG, BIG_ALIAS, WHY_BIG),
                                   ("overflow", TINY_RATE, OVER, OVER_ALIAS, WHY_OVER)]:
    for k, (f, nu) in enumerate(zip(freqs, alias)):
        us = []
        for n in range(6):
            t = ALIAS_Q[nu] * n + fractions.Fraction(1, 4)
            us.append(float(t - math.floor(t)))
        args = {"sample_rate": fs, "num_samples": 6, "frequency": f, "amplitude": 1.5,
                "phase": 0.25}
        add(f"sawtooth_{tag}{k}", "sawtooth", args, [1.5 * (2 * u - 1) for u in us],
            "sawtooth: A (2u - 1), u = frac(nu n + 1/4) exactly; " + why)
        add(f"square_{tag}{k}", "square", args, [1.5 if u < 0.5 else -1.5 for u in us],
            "square: A for u < 1/2, else -A, u = frac(nu n + 1/4) exactly; " + why)
        add(f"triangle_{tag}{k}", "triangle", args, [1.5 * (4 * abs(u - 0.5) - 1) for u in us],
            "triangle: A (4|u - 1/2| - 1), u = frac(nu n + 1/4) exactly; " + why)

# slicer (ADR 0669): p = frac(nu n), y = x where p < duty
for tag, fs, freqs, alias, why in [("big", 1.0, BIG, BIG_ALIAS, WHY_BIG),
                                   ("overflow", TINY_RATE, OVER, OVER_ALIAS, WHY_OVER)]:
    for k, (f, nu) in enumerate(zip(freqs, alias)):
        if f < 0:
            continue  # rate must be at least 0
        want = []
        for n, v in enumerate(XR[:8]):
            t = ALIAS_Q[nu] * n
            want.append(v if t - math.floor(t) < fractions.Fraction(1, 2) else 0.0)
        add(f"slicer_{tag}{k}", "slicer",
            {"samples": XR[:8], "rate": f, "duty": 0.5, "sample_rate": fs}, want,
            "slicer: x where frac(nu n) < 1/2, else 0, exactly; " + why)

doc = {
    "schema": 1,
    "suite": "frequency_ratio",
    "description": "Responses and signals at frequencies far past the sample rate (ADR 0666 to 0669).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "frequency_ratio.json"
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
text = head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n"
if "--check" in sys.argv[1:]:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(text):
        sys.exit(f"{out} is out of date: run python vectors/generators/frequency_ratio.py")
    print(f"{out} is up to date")
    sys.exit(0)
out.write_text(text, encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
