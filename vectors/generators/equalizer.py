"""Writes vectors/cases/equalizer.json from the definition, using only the Python standard library.

It does not import NumPy or SignalForge. It runs the normalized LMS equalizer in the conventions
(Synchronization, LMS equalizer) step by step, with the hard decisions written out from the
demapper rules (conventions: Bits and symbols). The by-hand cases are checked here against the
closed forms they rely on.

Run from the repo root: python vectors/generators/equalizer.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write (numbers
within 1e-13, since C math libraries can differ in the last bit and the recursion carries that).
"""

import cmath
import json
import math
import pathlib
import sys
from fractions import Fraction

R2 = 1 / math.sqrt(2)


def scaled(u):
    """The regressor times 2^-k, k the exponent of its largest part, and its power after scaling:
    the normalized step uses these so that P stays in the doubles (ADR 0942)."""
    top = max((max(abs(z.real), abs(z.imag)) for z in u), default=0.0)
    k = math.frexp(top)[1] - 1 if top > 0 else 0
    us = [complex(math.ldexp(z.real, -k), math.ldexp(z.imag, -k)) for z in u]
    p = 0.0
    for z in us:
        p += z.real * z.real + z.imag * z.imag
    return k, us, p


def unscale(v, k):
    """v times 2^-k part by part, a part past the doubles infinite (ADR 0942)."""
    def part(x):
        try:
            return math.ldexp(x, -k)
        except OverflowError:
            return math.copysign(math.inf, x)
    return complex(part(v.real), part(v.imag))


def step(g, e, k):
    """(g e) 2^-k part by part, a part taken at [1, 2) times 2^-j and 2^(j - k) put back once, so
    g times it neither overflows nor rounds in the subnormals (ADRs 0948, 0952)."""
    def part(v):
        if v == 0 or not math.isfinite(v):
            return unscale(complex(g * v), k).real
        m, j = math.frexp(v)
        return unscale(complex(g * (2 * m)), k - (j - 1)).real
    return complex(part(e.real), part(e.imag))
R10, T10 = 1 / math.sqrt(10), 2 / math.sqrt(10)
R42, T2, T4, T6 = 1 / math.sqrt(42), 2 / math.sqrt(42), 4 / math.sqrt(42), 6 / math.sqrt(42)


def qpsk(y):
    return complex((-1.0 if y.real < 0 else 1.0) * R2, (-1.0 if y.imag < 0 else 1.0) * R2)


def psk8(y):
    p = int(math.floor(math.atan2(y.imag, y.real) / (math.pi / 4) + 0.5)) % 8
    return cmath.exp(1j * (math.pi / 4) * p)


def psk16(y):
    p = int(math.floor(math.atan2(y.imag, y.real) / (math.pi / 8) + 0.5)) % 16
    return cmath.exp(1j * (math.pi / 8) * p)


def qam16(y):
    def level(v):
        m = 1.0 if abs(v) < T10 else 3.0
        return (-m if v < 0 else m) * R10
    return complex(level(y.real), level(y.imag))


def qam64(y):
    def level(v):
        a = abs(v)
        m = 4 + (1 - 2 * (a < T4)) * (3 - 2 * (T2 < a < T6))
        return (-m if v < 0 else m) * R42
    return complex(level(y.real), level(y.imag))


INV170 = 1.0 / math.sqrt(170.0)
T256 = [k / math.sqrt(170.0) for k in range(15)]


def qam256(y):
    """The point qam256_demap_hard decides, from its bit rules (bit 1 strictly inside), mapped
    back by qam256_map's PAM-16 rule (1 - 2b)(8 + (1 - 2c)(4 + (1 - 2d)(3 - 2e)))."""
    def level(v):
        a, t = abs(v), T256
        b = 1 if v < 0 else 0
        c = 1 if a < t[8] else 0
        d = 1 if t[4] < a < t[12] else 0
        e = 1 if t[2] < a < t[6] or t[10] < a < t[14] else 0
        return (1 - 2 * b) * (8 + (1 - 2 * c) * (4 + (1 - 2 * d) * (3 - 2 * e))) * INV170
    return complex(level(y.real), level(y.imag))


DECIDE = {"qpsk": qpsk, "psk8": psk8, "psk16": psk16, "qam16": qam16, "qam64": qam64,
          "qam256": qam256}


def lms(x, t, taps, mu, sps=1, center=None, decision=None, initial_taps=None):
    c = (taps - 1) // 2 if center is None else center
    w = [0j] * taps
    w[c] = 1 + 0j
    if initial_taps is not None:
        w = [complex(z) for z in initial_taps]
    ys, es = [], []
    for n in range(-(-len(x) // sps)):
        base = n * sps + c
        u = [x[base - i] if 0 <= base - i < len(x) else 0j for i in range(taps)]
        y = 0j
        for wi, ui in zip(w, u):
            y += wi * ui
        ys.append(y)
        d = t[n] if n < len(t) else DECIDE[decision](y) if decision else None
        if d is None:
            es.append(0j)
            continue
        e = d - y
        es.append(e)
        k, us, p = scaled(u)
        if p > 0:
            ge = step(mu / p, e, k)
            w = [wi + ge * ui.conjugate() for wi, ui in zip(w, us)]
    return ys, es, w


def C(xs):
    return {"re": [complex(z).real for z in xs], "im": [complex(z).imag for z in xs]}


def channel(a, h, sps=1):
    """The symbols at sps samples each (zeros between), through the taps h."""
    up = []
    for s in a:
        up += [s] + [0j] * (sps - 1)
    return [sum(h[j] * up[n - j] for j in range(len(h)) if 0 <= n - j < len(up))
            for n in range(len(up))]


def points(order, n, seed):
    """A fixed pseudo-random sequence of the modulation's points, from a linear congruence."""
    pts = {"qpsk": [qpsk(complex(re, im)) for re in (1, -1) for im in (1, -1)],
           "psk8": [cmath.exp(1j * math.pi / 4 * p) for p in range(8)],
           "psk16": [cmath.exp(1j * math.pi / 8 * p) for p in range(16)],
           "qam16": [complex(i * R10, q * R10) for i in (-3, -1, 1, 3) for q in (-3, -1, 1, 3)],
           "qam64": [complex(i * R42, q * R42) for i in range(-7, 8, 2) for q in range(-7, 8, 2)],
           "qam256": [complex(i * INV170, q * INV170) for i in range(-15, 16, 2)
                      for q in range(-15, 16, 2)]}
    out, s = [], seed
    for _ in range(n):
        s = (1103515245 * s + 12345) % 2**31
        out.append(pts[order][(s >> 16) % len(pts[order])])
    return out


cases = []
SRC = "the conventions recurrence run step by step (this generator)"
OP = "lms_equalizer"


def add(name, x, t, taps, mu, source=SRC, tol=None, **kw):
    args = {"samples": C(x), "training": C(t), "num_taps": taps, "step": mu}
    args |= {("samples_per_symbol" if k == "sps" else k): C(v) if k == "initial_taps" else v
             for k, v in kw.items()}
    ys, es, w = lms(x, t, taps, mu, **kw)
    cases.append({"id": f"{OP}.{name}", "op": OP, "args": args,
                  "expected": {"symbols": C(ys), "errors": C(es), "taps": C(w)},
                  "tol": tol or {"abs": 1e-12, "rel": 0}, "source": source})
    return ys, es, w


X = [complex(0.3 * k - 1, 0.7 - 0.2 * k * k % 1.3) for k in range(9)]
ys, es, w = add("step_zero_passes_through_by_hand", X, X[:2], 5, 0.0, sps=2,
                source="by hand: with step 0 the taps stay a unit impulse at the center, so "
                "output n is x[2n] and the error is t_n - x[2n]", tol={"abs": 0, "rel": 0})
assert ys == X[::2] and es[:2] == [X[0] - X[0], X[1] - X[2]] and es[2:] == [0j] * 3
assert w == [0j, 0j, 1 + 0j, 0j, 0j]

G = complex(0.6, -0.8) * 1.7
A = points("qpsk", 6, 3)
ys, es, w = add("one_tap_inverts_a_gain_by_hand", [G * a for a in A], A[:1], 1, 1.0,
                source="by hand: one tap at step 1 becomes t_0/x_0 = 1/g after the first symbol, "
                "so every later output is the symbol itself", tol={"abs": 1e-15, "rel": 0})
assert all(abs(y - a) < 1e-15 for y, a in zip(ys[1:], A[1:])) and abs(w[0] - 1 / G) < 1e-15

ys, es, _ = add("zero_input_by_hand", [0j] * 4, [], 3, 1.0, decision="qpsk",
                source="by hand: zero samples give output 0, which decides (1+j)/sqrt2; the "
                "regressor power is 0, so the taps never move", tol={"abs": 0, "rel": 0})
assert ys == [0j] * 4 and es == [complex(R2, R2)] * 4

H2 = [1 + 0j, complex(0.35, -0.2), complex(-0.1, 0.05)]
A = points("qpsk", 80, 7)
add("qpsk_symbol_spaced", channel(A, H2), A[:30], 7, 0.3, decision="qpsk")
add("qpsk_training_only_holds", channel(A[:40], H2), A[:20], 5, 0.5)
HF = [0.1 + 0j, 0.9 + 0j, complex(0.3, 0.2), complex(-0.1, 0.15), complex(0.05, 0)]
A = points("qam16", 60, 11)
add("qam16_fractional", channel(A, HF, 2), A[:40], 9, 0.2, sps=2, decision="qam16")
A = points("psk8", 50, 13)
add("psk8_center_given", channel(A, H2), A[:30], 6, 0.4, center=1, decision="psk8")
A = points("psk16", 60, 23)
add("psk16_center_given", channel(A, H2), A[:30], 6, 0.4, center=1, decision="psk16")
A = points("qam64", 70, 17)
add("qam64_fractional", channel(A, HF, 2), A[:50], 8, 0.1, sps=2, decision="qam64")
A = points("qam256", 160, 29)
ys, es, _ = add("qam256_center_given", channel(A, H2), A[:120], 8, 0.5, center=1,
                decision="qam256")
assert all(abs(y + e - a) < 1e-9 for y, e, a in zip(ys, es, A))  # every decision right

# 256-QAM ties: 0, then each part on one of the edges 8, 4, 2 and 14 (in units of 1/sqrt170)
TIES = [0j, T256[8] + 3j * INV170, T256[4] + 5j * INV170, -T256[2] + 7j * INV170,
        3 * INV170 - 1j * T256[14]]
ys, es, _ = add("qam256_ties_by_hand", TIES, [], 1, 0.0, decision="qam256",
                source="by hand: one tap at step 0 passes each sample through; from the bit rules 0 decides (1+j)/sqrt170, 8 goes out to 9, 4 in to 3, -2 in to -1 and -14 out to -15, so the errors are (1+j), 1, -1, 1 and -j over sqrt170",
                tol={"abs": 1e-15, "rel": 0})
assert all(abs(e - h * INV170) < 1e-15 for e, h in zip(es, [(1+1j), 1, -1, 1, (-0-1j)]))
add("sps_not_dividing", channel(points("qpsk", 7, 19), H2, 3)[:-1], points("qpsk", 3, 19), 4,
    0.7, sps=3, decision="qpsk")
W0 = [complex(0.2, -0.1), complex(0.9, 0.3), complex(-0.15, 0.05)]
X = [complex(0.3 * k - 1, 0.7 - 0.2 * k * k % 1.3) for k in range(6)]
ys, es, w = add("initial_taps_step_zero_by_hand", X, X[:2], 3, 0.0, initial_taps=W0,
                source="by hand: with step 0 the taps stay the given start, so output n is "
                "w0[0] x[n+1] + w0[1] x[n] + w0[2] x[n-1] (0 outside the input)")
assert all(abs(ys[n] - sum(W0[i] * (X[n + 1 - i] if 0 <= n + 1 - i < 6 else 0)
                           for i in range(3))) < 1e-15 for n in range(6))
assert w == W0
A = points("qpsk", 60, 29)
add("initial_taps_adapts", channel(A, H2), A[:20], 3, 0.3, decision="qpsk", initial_taps=W0)

for name, args, why in (
    ("initial_taps_wrong_length", {"initial_taps": C([1, 0])}, "initial_taps must hold num_taps"),
    ("initial_taps_not_finite", {"initial_taps": {"re": [0, "inf", 0], "im": [0, 0, 0]}},
     "initial_taps must be finite"),
    ("step_above_two", {"step": 2.5}, "step must be between 0 and 2"),
    ("negative_step", {"step": -0.1}, "step must be between 0 and 2"),
    ("center_past_the_taps", {"center": 3}, "center must be below num_taps"),
    ("no_taps", {"num_taps": 0}, "num_taps must be at least 1"),
    ("no_samples", {"samples": C([]), "training": C([])}, "samples needs at least 1"),
    ("training_too_long", {"training": C([1] * 5)}, "training is at most the output count (4)"),
    ("unknown_decision", {"decision": "bpsk"}, "decision must be a known modulation"),
    ("zero_sps", {"samples_per_symbol": 0}, "samples_per_symbol must be at least 1"),
    ("nan_sample", {"samples": {"re": [1.0, "nan", 0, 0], "im": [0, 0, 0, 0]}},
     "samples must be finite"),
):
    base = {"samples": C([1, 1j, -1, -1j]), "training": C([1]), "num_taps": 3, "step": 0.5}
    cases.append({"id": f"{OP}.{name}", "op": OP, "args": base | args,
                  "error": "invalid_argument", "source": why})

# By hand, ADR 0942: one tap from 0, step 1, on x = 2^k a with a in (1, -1, j, -j): the first
# update gives w = a_0 conj(x_0)/|x_0|^2 = 2^-k exactly, then y_n = a_n and e_n = 0 exactly.
# |x|^2 = 2^(2k) is past the doubles at k = +-540; unscaled, the taps stayed 0 or went NaN.
A = [[1, -1, 1j, -1j][(3 * n * n + n) % 4] + 0j for n in range(6)]
for k, name in ((-540, "tiny"), (540, "huge")):
    X = [z * 2.0**k for z in A]
    expected = {"symbols": C([0j] + A[1:]), "errors": C([A[0]] + [0j] * 5), "taps": C([2.0**-k])}
    cases.append({"id": f"{OP}.{name}_samples_by_hand", "op": OP,
                  "args": {"samples": C(X), "training": C(A), "num_taps": 1, "step": 1.0,
                           "initial_taps": C([0j])},
                  "expected": expected, "tol": {"abs": 0, "rel": 0},
                  "source": "by hand: step 1 makes the a posteriori error 0, so w = 2^-k"})
    assert (C(lms(X, A, 1, 1.0, initial_taps=[0j])[2]), expected["taps"]) == (expected["taps"],) * 2

# By hand, ADR 0948: one tap from 1 at step 2, x = 2^996, d = 1.7e308: e = d - 2^996 and the
# update is 2 e / 2^996, so w = 2 d / 2^996 - 1, in exact fractions, though (mu/P') e alone is
# past the doubles (P' = 1); the old order gave an infinite tap. The feedback (DFE) meets no past
# decision and stays 0.
D, XH = 1.7e308, 2.0**996
cases.append({"id": f"{OP}.error_past_half_the_doubles_by_hand", "op": OP,
              "args": {"samples": C([XH]), "training": C([D]), "num_taps": 1, "step": 2.0},
              "expected": {"symbols": C([XH]), "errors": C([D - XH]),
                           "taps": C([float(2 * Fraction(D) / 2**996 - 1)])},
              "tol": {"abs": 0, "rel": 1e-15},
              "source": "by hand in exact fractions: w = 2 d / 2^996 - 1 (ADR 0948)"})  # fmt: skip

# By hand: one tap from 1 at step 0.3, x = 5e-320 and d = 1.7e-319, both subnormal: e = d - x,
# exactly, and w = 1 + mu (d - x)/x in exact fractions; (mu/P') e alone is subnormal, and the old
# order lost bits there before the 2^-k scale (ADR 0952).
XS, DS = 5e-320, 1.7e-319
cases.append({"id": f"{OP}.error_under_the_normal_doubles_by_hand", "op": OP,
              "args": {"samples": C([XS]), "training": C([DS]), "num_taps": 1, "step": 0.3},
              "expected": {"symbols": C([XS]), "errors": C([DS - XS]),
                           "taps": C([float(1 + Fraction(0.3) * (Fraction(DS) - Fraction(XS)) / Fraction(XS))])},
              "tol": {"abs": 0, "rel": 1e-15},
              "source": "by hand in exact fractions: w = 1 + mu (d - x)/x (ADR 0952)"})  # fmt: skip

doc = {
    "schema": 1,
    "suite": "equalizer",
    "description": "Normalized LMS equalizer, fractionally spaced, trained then decision-directed "
    "(conventions: Synchronization, LMS equalizer).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "equalizer.json"


def same(a, b):
    if isinstance(a, dict) and isinstance(b, dict):
        return a.keys() == b.keys() and all(same(a[k], b[k]) for k in a)
    if isinstance(a, list) and isinstance(b, list):
        return len(a) == len(b) and all(same(x, y) for x, y in zip(a, b))
    if isinstance(a, int | float) and isinstance(b, int | float) and not isinstance(a, bool):
        return abs(a - b) <= 1e-13 * max(1.0, abs(b))
    return a == b


if "--check" in sys.argv[1:]:
    if not same(json.loads(out.read_text(encoding="utf-8")), json.loads(json.dumps(doc))):
        sys.exit(f"{out} is out of date: run python vectors/generators/equalizer.py")
    print(f"{out} is up to date")
    sys.exit(0)
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
out.write_text(head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n", encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
