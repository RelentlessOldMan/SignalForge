"""Writes vectors/cases/phaser.json, stdlib only.

Phaser (conventions: Phaser; ADR 0274): a chain of first-order allpasses (ADR 0033) whose break
frequency sweeps under a cosine LFO, mixed with the dry signal, transcribed with the stdlib
math.cos and math.tan.

Run from the repo root: python vectors/generators/phaser.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import json
import math
import pathlib
import sys

TOL = {"abs": 1e-12, "rel": 1e-12}
cases = []


def coeffs(length, low, high, rate, fs):
    w = 2.0 * math.pi * rate
    c = []
    for n in range(length):
        fc = low + (high - low) * ((1 - math.cos(w * (n / fs))) / 2)
        t = math.tan(math.pi * fc / fs)
        c.append((t - 1) / (t + 1))
    return c


def chain(v, c, stages):
    for _ in range(stages):
        x1 = y1 = 0.0
        out = []
        for cn, xn in zip(c, v):
            yn = cn * xn + x1 - cn * y1
            x1, y1 = xn, yn
            out.append(yn)
        v = out
    return v


def mixed(x, wet, mix):
    return [a * (1 - mix) + b * mix for a, b in zip(x, wet)]


def add(cid, x, stages, low, high, rate, fs, mix, why):
    y = mixed(x, chain(x, coeffs(len(x), low, high, rate, fs), stages), mix)
    cases.append({"id": f"phaser.{cid}", "op": "phaser",
                  "args": {"samples": x, "stages": stages, "low": low, "high": high,
                           "rate": rate, "sample_rate": fs, "mix": mix},
                  "expected": y, "tol": TOL, "source": why})
    return y


X = [1.0, -0.5, 0.25, 2.0, -1.0, 0.75, 0.5, -0.25]
y = add("quarter_rate", X, 2, 2.0, 2.0, 1.0, 8.0, 1.0,
        "low = high = fs/4: c is about 0, so two stages are about x[n-2]")
assert all(abs(a - b) < 1e-15 for a, b in zip(y, [0.0, 0.0] + X[:-2]))
add("fixed", X, 1, 0.5, 0.5, 3.0, 8.0, 1.0, "one fixed allpass at fs/16, wet only")
add("swept", [0.3, -0.7, 1.1, 0.4, -0.9, 0.2, 0.8, -0.6, 0.5, 1.3, -0.1, 0.05],
    4, 0.2, 3.5, 0.9, 10.0, 0.5, "4 stages swept 0.2 to 3.5 Hz at 0.9 Hz, fs 10 Hz, mix 1/2")
add("dry", X, 3, 1.0, 3.0, 1.0, 8.0, 0.0, "mix 0: the dry signal")
add("swept_dyadic", X, 2, 1.0, 3.0, 1.5, 8.0, 0.5,
    "2 stages swept 1 to 3 Hz at 1.5 Hz, fs 8, mix 1/2: every argument dyadic")
# With low = high the cutoff is exact and the allpass depends only on fc/fs: fc = 49 * 2^1017,
# fs = 7 * 2^1021 is the fc = 49, fs = 112 design (pi fc alone overflows).
cases.append({"id": "phaser.huge_rate", "op": "phaser",
              "args": {"samples": X, "stages": 2, "low": 49 * 2.0 ** 1017,
                       "high": 49 * 2.0 ** 1017, "rate": 1.0, "sample_rate": 7 * 2.0 ** 1021,
                       "mix": 0.5},
              "expected": mixed(X, chain(X, coeffs(len(X), 49.0, 49.0, 1.0, 112.0), 2), 0.5),
              "tol": TOL, "source": "low = high, the fc/fs = 7/16 design scaled by 2^1017"})

cre, cim = [1.0, 0.0, -2.0, 0.5, 0.25], [0.0, 1.0, 0.5, -1.0, 2.0]
c = coeffs(5, 0.5, 1.5, 1.0, 5.0)
yr, yi = mixed(cre, chain(cre, c, 2), 0.5), mixed(cim, chain(cim, c, 2), 0.5)
cases.append({"id": "phaser.complex", "op": "phaser",
              "args": {"samples": {"re": cre, "im": cim}, "stages": 2, "low": 0.5,
                       "high": 1.5, "rate": 1.0, "sample_rate": 5.0, "mix": 0.5},
              "expected": {"re": yr, "im": yi},
              "tol": TOL, "source": "complex, part by part, 2 stages"})


def err(cid, why, **args):
    base = {"samples": [1.0, 2.0], "stages": 2, "low": 1.0, "high": 3.0, "rate": 1.0,
            "sample_rate": 8.0, "mix": 0.5}
    base.update(args)
    cases.append({"id": f"phaser.{cid}", "op": "phaser", "args": base,
                  "error": "invalid_argument", "source": why})


err("rate_overflows", "the oscillator phase (2 pi rate/fs) n is not finite at n = 3: "
    "2 pi (1e308/8) 3 overflows", rate=1e308, samples=[1.0] * 4)
err("phase_overflows", "(2 pi rate)((N - 1)/fs) overflows: the oscillator phase is not finite at the last sample: 2 pi 1e307 times 31/8", samples=[1.0] * 32, rate=1e307)
err("stages_zero", "stages must be at least 1", stages=0)
err("low_zero", "low must be positive", low=0.0)
err("high_below_low", "high must be at least low", low=3.0, high=2.0)
err("high_nyquist", "high must be below fs/2", high=4.0)
err("mix_negative", "mix must be at least 0", mix=-0.5)
err("empty", "samples must not be empty", samples=[])

# Scale invariance: rate and fs times a power of 2 move neither rate/fs nor the output. At a
# subnormal rate n/fs overflowed; near 2^1023, 2 pi rate did (the phase itself is finite).
def scaled(src, cid, k, why):
    c = next(c for c in cases if c["id"] == f"phaser.{src}")
    a = c["args"]
    args = dict(a, rate=math.ldexp(a["rate"], k), sample_rate=math.ldexp(a["sample_rate"], k),
                low=math.ldexp(a["low"], k), high=math.ldexp(a["high"], k))
    assert all(math.ldexp(v, -k) == a[n] for n, v in args.items() if n not in ("samples",)
               and isinstance(v, float) and v != a[n]), "scaling must be exact"
    cases.append({**c, "id": f"phaser.{cid}", "args": args,
                  "source": f"phaser.{src} with rate, low, high and fs times {why}: only the ratios to fs matter"})


def top(c):
    return 1024 - math.frexp(c["args"]["sample_rate"])[1]


scaled("swept_dyadic", "subnormal_rate", -1060, "2^-1060")
big = next((c for c in cases if "expected" in c
           and math.isinf(2 * math.pi * math.ldexp(c["args"]["rate"], top(c)))), None)
if big is not None:  # none of the cases has rate/fs large enough
    scaled(big["id"].split(".", 1)[1], "huge_lfo_rate", top(big),
           "a power of 2, fs just under 2^1024")


doc = {
    "schema": 1,
    "suite": "phaser",
    "description": "Phaser (conventions: Phaser; ADR 0274).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "phaser.json"
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
text = head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n"
if "--check" in sys.argv[1:]:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(text):
        sys.exit(f"{out} is out of date: run python vectors/generators/phaser.py")
    print(f"{out} is up to date")
    sys.exit(0)
out.write_text(text, encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
