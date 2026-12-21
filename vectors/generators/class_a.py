"""Writes vectors/cases/class_a.json, stdlib only (ADR 0934).

Middleton Class A noise (conventions: Channel, Impulsive noise): a Poisson mixture of circular
complex Gaussians. Term m has weight w_m = e^-A A^m/m!, by the recurrence w_0 = e^-A,
w_m = w_(m-1) A/m, and variance s_m = P ((m/A + G)/(1 + G)), the ratio first (ADR 0941); the
terms run from m = 0 to M, the first m > A with w_m < 1e-20. The density of a complex value z is

    p(z) = sum_m w_m/(pi s_m) e^(-|z|^2/s_m),  |z|^2 = re(z)^2 + im(z)^2.

The cases evaluate that sum, a term whose factor w_m/(pi s_m) overflows (a subnormal s_m) in
decimal arithmetic, and |z|^2 past the doubles or under the normal doubles, and a subnormal s_m at
P != 1 as P times the ratio, in 40-digit decimals (ADRs 0951, 0953). Independently of it, the generator integrates pi p over u = |z|^2 by
Simpson's rule in t = ln u and checks the total is 1 and the second moment P, each to 1e-9; checks
that P = 2^1012 scales the density of P = 1 by exactly 2^-1012 at z scaled by 2^506; and works
the subnormal-variance cases by hand. It does not import NumPy or SignalForge.

Run from the repo root: python vectors/generators/class_a.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write (numbers
within 1e-13, since C math libraries can differ in the last bit).
"""

import decimal
import json
import math
import pathlib
import sys

cases = []
SRC = "the conventions sum, term by term (this generator); its integral and second moment "
SRC += "checked by Simpson's rule"
TOL = {"abs": 0, "rel": 1e-12}


def terms(power, a, g):
    w, m, out = math.exp(-a), 0, []
    while True:
        out.append((w, power * ((m / a + g) / (1 + g))))
        if m > a and w < 1e-20:
            return out
        m += 1
        w = w * a / m


def term(w, s, r2):
    exact = isinstance(r2, decimal.Decimal) or isinstance(s, decimal.Decimal)
    try:
        c = math.inf if exact else w / (math.pi * s)
    except OverflowError:
        c = math.inf
    # a subnormal s_m: pi s_m in doubles keeps only its few bits even where w_m/(pi s_m) is
    # finite (a small w_m), so the term is taken in decimals (ADR 0962)
    if math.isfinite(c) and s >= sys.float_info.min and math.exp(-r2 / s) >= sys.float_info.min:
        return c * math.exp(-r2 / s)
    with decimal.localcontext() as ctx:
        ctx.prec = 40
        d = decimal.Decimal
        return float(d(w) / (d(math.pi) * d(s)) * (-(d(r2) / d(s))).exp())


def pdf(r2, power, a, g):
    # a subnormal s_m at P < 1/2 is P times the ratio (m/A + G)/(1 + G), the ratio a double, in
    # 40-digit decimals; at P >= 1/2 it is the convention's double (ADR 0953)
    out = []
    for m, (w, s) in enumerate(terms(power, a, g)):
        if s < sys.float_info.min and power < 0.5:
            with decimal.localcontext() as ctx:
                ctx.prec = 40
                s = decimal.Decimal(power) * decimal.Decimal((m / a + g) / (1 + g))
        out.append(term(w, s, r2))
    return sum(out)


def check_moments(power, a, g):
    # the area element is pi du for u = |z|^2, and du = u dt; [0, lo] holds under 1e-13 of
    # the mass and [hi, inf) under e^-60
    ts = terms(power, a, g)
    lo = math.log(1e-13 * min(s for _, s in ts))
    hi = math.log(60 * max(s for _, s in ts))
    n = 6000
    h = (hi - lo) / n
    tot = mom = 0.0
    for k in range(n + 1):
        u = math.exp(lo + k * h)
        c = 1 if k in (0, n) else (4 if k % 2 else 2)
        f = math.pi * u * sum(w / (math.pi * s) * math.exp(-u / s) for w, s in ts)
        tot += c * f
        mom += c * f * u
    tot *= h / 3
    mom *= h / 3
    assert abs(tot - 1) < 1e-9, (power, a, g, tot)
    assert abs(mom / power - 1) < 1e-9, (power, a, g, mom)


def cx(v):
    return {"re": [z.real for z in v], "im": [z.imag for z in v]}


def square(z):
    # |z|^2 as a double, or in 40-digit decimals where it is past the doubles (ADR 0951) or under
    # the normal doubles (ADR 0953)
    v = z.real * z.real + z.imag * z.imag
    if math.isfinite(v) and (v >= sys.float_info.min or z == 0):
        return v
    with decimal.localcontext() as ctx:
        ctx.prec = 40
        return decimal.Decimal(z.real) ** 2 + decimal.Decimal(z.imag) ** 2


def add(name, values, power, a, g, source=SRC, tol=TOL):
    got = [pdf(square(z), power, a, g) for z in values]
    cases.append({"id": f"class_a_pdf.{name}", "op": "class_a_pdf",
                  "args": {"values": cx(values), "noise_power": power, "impulsive_index": a,
                           "gaussian_ratio": g},
                  "expected": got, "tol": tol, "source": source})  # fmt: skip


def bad(name, why, **kw):
    args = {"values": cx([1 + 0j, 1j]), "noise_power": 1.0, "impulsive_index": 0.1,
            "gaussian_ratio": 0.01, **kw}  # fmt: skip
    cases.append({"id": f"class_a_pdf.{name}", "op": "class_a_pdf", "args": args,
                  "error": "invalid_argument", "source": why})  # fmt: skip


R = [0j, 0.05 + 0j, 0.1j, 0.3 - 0.3j, 1 + 0j, -2 + 1j, 4j, 10 + 0j]
SETTINGS = [
    ("impulsive", 1.0, 0.1, 0.01),
    ("very_impulsive", 1.0, 0.01, 0.001),
    ("mild", 2.0, 1.0, 0.5),
    ("near_gaussian", 0.5, 10.0, 1.0),
    ("many_terms", 1.0, 100.0, 0.1),
]
for name, power, a, g in SETTINGS:
    check_moments(power, a, g)
    add(name, R, power, a, g)

add("empty", [], 1.0, 0.1, 0.01, source="no values in, none out")

# P G is past the doubles, P ((0/A + G)/(1 + G)) is not: z scaled by 2^506 and P by 2^1012
# scale every term by exactly 2^-1012, and every term here stays a normal double
NEAR = [0j, 0.3 + 0j, 0.5j, 0.8 - 0.6j, 1.2 + 0j]
for z in NEAR:
    r2 = z.real * z.real + z.imag * z.imag
    assert pdf(r2 * 2.0**1012, 2.0**1012, 1.0, 1e5) == pdf(r2, 1.0, 1.0, 1e5) * 2.0**-1012
add("power_near_max", [z * 2.0**506 for z in NEAR], 2.0**1012, 1.0, 1e5,
    source=SRC + "; P G overflows, the ratio first does not; equal to the density at P = 1 "
    "times 2^-1012, checked exactly")  # fmt: skip

# G = 1e-320 makes s_0 = G subnormal and w_0/(pi s_0) infinite; at r^2 >= 1 its term is
# e^-(1e320), 0, and s_m = m for m >= 1, so the density is the sum of the Rayleigh terms
SUB = [1 + 0j, 1j, -0.6 + 0.8j, 3 + 0j]
for z in SUB:
    r2 = z.real * z.real + z.imag * z.imag
    want = sum(math.exp(-1) / math.factorial(m) / (math.pi * m) * math.exp(-r2 / m)
               for m in range(1, 30))  # fmt: skip
    assert abs(pdf(r2, 1.0, 1.0, 1e-320) - want) <= 1e-15 * want, (z, want)
add("subnormal_variance", SUB, 1.0, 1.0, 1e-320,
    source="the conventions sum (this generator): s_0 = 1e-320 is subnormal and its term 0; "
    "checked by hand against the sum of e^-1/m! e^(-r^2/m)/(pi m) over m >= 1")  # fmt: skip
# s_0 = 1e-310 at r^2/s_0 = 20.25: w_0/(pi s_0) is past the doubles, its term about 1.9e300
z = complex(4.5e-155, 0)
peak = pdf(z.real * z.real, 1.0, 1.0, 1e-310)
assert 1e300 < peak < 1e301, peak
add("subnormal_variance_peak", [z], 1.0, 1.0, 1e-310,
    source="the conventions sum, the m = 0 term and the subnormal |z|^2 in 40-digit decimal "
    "arithmetic since w_0/(pi s_0) overflows (this generator; |z|^2 exact since ADR 0953); the "
    "rest are under 1e-300 of it")  # fmt: skip

bad("zero_power", "noise_power must be positive", noise_power=0.0)
bad("nan_power", "noise_power must be finite", noise_power="nan")
bad("infinite_power", "noise_power must be finite", noise_power="inf")
bad("zero_index", "impulsive_index must be positive", impulsive_index=0.0)
bad("index_over_100", "impulsive_index must be at most 100", impulsive_index=100.5)
bad("nan_index", "impulsive_index must not be NaN", impulsive_index="nan")
bad("zero_ratio", "gaussian_ratio must be positive", gaussian_ratio=0.0)
bad("infinite_ratio", "gaussian_ratio must be finite", gaussian_ratio="inf")
bad("nan_value", "values must be finite", values={"re": [1.0, "nan"], "im": [0.0, 0.0]})
bad("variance_overflow", "s_6 = 1e308 (6000.001/1.001) is past the doubles (ADR 0941)",
    noise_power=1e308, impulsive_index=1e-3, gaussian_ratio=1e-3)  # fmt: skip
bad("variance_underflow", "s_0 = 1e-300 1e-300 underflows to 0 (ADR 0941)",
    noise_power=1e-300, impulsive_index=1.0, gaussian_ratio=1e-300)  # fmt: skip
bad("density_overflow", "at z = 0 the m = 0 term e^-1/(pi 1e-320) is past the doubles "
    "(ADR 0941)", values=cx([1 + 0j, 0j]), impulsive_index=1.0, gaussian_ratio=1e-320)  # fmt: skip

# s_0 = 1e-300 at r^2/s_0 = 740: w_0/(pi s_0) is finite but e^(-r^2/s_0) is subnormal (ADR 0950)
add("exp_under_the_normal_doubles", [complex(math.sqrt(740e-300), 0)], 1.0, 1e-30, 1e-300,
    source="the conventions sum, a term whose exponential is under the normal doubles in "
    "40-digit decimal arithmetic")  # fmt: skip

# P = 1e308, A = 1, G = 1e10: |z|^2 is past the doubles, |z|^2/s_m is not; the density is
# subnormal (ADR 0951)
add("square_past_the_doubles", [1.4e154 + 0j, 1.4e154j, 1e154 - 1e154j], 1e308, 1.0, 1e10,
    source="the conventions sum with |z|^2 and its terms in 40-digit decimal arithmetic")  # fmt: skip

# P = 1e-300 and 1e-307: s_0 = P (G/(1 + G)) is under the normal doubles, and so is |z|^2 near
# its peak; s_m and |z|^2 rounded there cost up to 2.7e-4 (ADR 0953)
add("variance_under_the_normal_doubles", [0j, 1.3e-160 + 0j, 1.3e-160j, 1e-155 + 0j], 1e-300,
    30.0, 1e-20, source="the conventions sum with s_m = P times the ratio and |z|^2 in 40-digit "
    "decimal arithmetic")  # fmt: skip
add("variance_under_the_normal_doubles_deeper", [0j, 1e-170 + 0j, 2e-161 + 0j, 1e-158j], 1e-307,
    50.0, 1e-14, source="the conventions sum with s_m = P times the ratio and |z|^2 in 40-digit "
    "decimal arithmetic")  # fmt: skip
# P = 1: the subnormal ratio G/(1 + G) is s_0 itself, but |z|^2 under the normal doubles rounded
# there cost up to 1.6e-4 (ADR 0953)
add("square_under_the_normal_doubles", [5.5e-160 + 0j, 5.8e-160j], 1.0, 1.0, 1e-320,
    source="the conventions sum with |z|^2 in 40-digit decimal arithmetic")  # fmt: skip
# P = 3: s_m stays the convention's double P times the ratio; P = 0.25: the term in logs at
# P 2^-2h; P = 1e-300 at z = 1.2e-148: the last term, at P 2^-2h, is under the normal doubles
# though its exponential is not (ADR 0953)
add("subnormal_ratio_over_a_half", [1e-159 + 0j], 3.0, 1.0, 9.995e-321,
    source="the conventions sum with |z|^2 in 40-digit decimal arithmetic")  # fmt: skip
# P = 1 and 0.75, A = 50, G = 1e-320: s_0 is subnormal but w_0 = e^-50 is small enough that
# w_0/(pi s_0) is finite; pi s_0 rounded in the subnormals cost up to 6.5e-5 (ADR 0962)
add("subnormal_variance_small_weight", [0j, 1e-160 + 0j], 1.0, 50.0, 1e-320,
    source="the conventions sum, the subnormal-variance term in 40-digit decimal arithmetic")  # fmt: skip
add("subnormal_variance_small_weight_under_one", [0j, 1e-160j], 0.75, 50.0, 1e-320,
    source="the conventions sum, the subnormal-variance term in 40-digit decimal arithmetic")  # fmt: skip
add("variance_under_the_normal_doubles_in_logs", [2.2e-155 + 0j], 0.25, 1.0, 4e-310,
    source="the conventions sum with s_m = P times the ratio and |z|^2 in 40-digit decimal "
    "arithmetic")  # fmt: skip
# P = 0.4, G = 1e-320: s_0 at P 2^-2h = 1.6 is still subnormal and is taken at 2^600 (ADR 0954)
add("ratio_under_the_normal_doubles", [1.697e-159 + 0j, 1.2e-159 - 1.2e-159j], 0.4, 1.0, 1e-320,
    source="the conventions sum with s_m = P times the ratio and |z|^2 in 40-digit decimal "
    "arithmetic")  # fmt: skip
add("variance_under_the_normal_doubles_far_out", [1.2e-148 + 0j], 1e-300, 1.0, 1e-20,
    source="the conventions sum with s_m = P times the ratio in 40-digit decimal "
    "arithmetic")  # fmt: skip

doc = {
    "schema": 1,
    "suite": "class_a",
    "description": "Middleton Class A density of complex values (conventions: Channel, "
    "Impulsive noise; ADR 0934).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "class_a.json"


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
        sys.exit(f"{out} is out of date: run python vectors/generators/class_a.py")
    print(f"{out} is up to date")
    sys.exit(0)
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
out.write_text(head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n", encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
