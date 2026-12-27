"""Writes vectors/cases/amplifier.json by hand arithmetic, using only the Python standard library.

It does not import NumPy or SignalForge. Each expected sample is the model's formula at that
sample's amplitude r = |x| (conventions: Channel, Amplifier models; ADR 0114):
Saleh y = x aa/(1 + ba r^2) e^{j ap r^2/(1 + bp r^2)}, past the doubles in exact rationals
(ADR 0992); Rapp, with u = g r/A_sat,
y = x g/(1 + u^(2p))^(1/(2p)) for u <= 1 and (x/r) A_sat/(1 + u^(-2p))^(1/(2p)) above;
Ghorbani (ADR 0646) y = (x/r) A(r) e^{j Phi(r)} with A = x1 r^x2/(1 + x3 r^x2) + x4 r and
Phi = y1 r^y2/(1 + y3 r^y2) + y4 r, in that direct form (a drive of 1e300 by its limit);
the memory polynomial (ADR 0647) y[n] = sum_q sum_k a[k][q] x[n-q] |x[n-q]|^k, x before
the record 0, summed straight from the definition.

Run from the repo root: python vectors/generators/amplifier.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import cmath
import json
import math
import pathlib
import sys
from fractions import Fraction

TOL = {"abs": 1e-13, "rel": 1e-12}


def cx(values):
    return {
        "re": [complex(v).real for v in values],
        "im": [complex(v).imag for v in values],
    }


def saleh(x, aa, ba, ap, bp):
    r2 = abs(x) ** 2
    return x * (aa / (1 + ba * r2)) * cmath.exp(1j * (ap * r2 / (1 + bp * r2)))


def saleh_exact(x, aa, ba, ap, bp):
    """Saleh with r^2, the gain and the phase as exact rationals, for samples whose r^2 or
    beta r^2 is past the doubles (ADR 0992); the phasor is then taken in doubles."""
    re, im = Fraction(x.real), Fraction(x.imag)
    r2 = re * re + im * im
    g = Fraction(aa) / (1 + Fraction(ba) * r2)
    phi = float(Fraction(ap) * r2 / (1 + Fraction(bp) * r2))
    c, s = math.cos(phi), math.sin(phi)
    gr, gi = float(re * g), float(im * g)
    return complex(gr * c - gi * s, gr * s + gi * c)


def s_far(case_id, x, aa, ba, ap, bp, src, rel=1e-13):
    return {
        "id": case_id,
        "op": "saleh_amplifier",
        "args": {
            "samples": cx([x]),
            "alpha_a": aa,
            "beta_a": ba,
            "alpha_phi": ap,
            "beta_phi": bp,
        },
        "expected": cx([saleh_exact(x, aa, ba, ap, bp)]),
        "tol": {"abs": 0, "rel": rel},
        "source": src,
    }


def rapp(x, g, a_sat, p):
    r = abs(x)
    u = g * r / a_sat
    if u <= 1:
        return x * (g / (1 + u ** (2 * p)) ** (1 / (2 * p)))
    return x / r * (a_sat / (1 + u ** (-2 * p)) ** (1 / (2 * p)))


def ghorbani(x, x1, x2, x3, x4, y1, y2, y3, y4):
    r = abs(x)
    if r == 0:
        return 0j
    a = x1 * r**x2 / (1 + x3 * r**x2) + x4 * r
    phi = y1 * r**y2 / (1 + y3 * r**y2) + y4 * r
    return x / r * a * cmath.exp(1j * phi)


G_NAMES = ("x1", "x2", "x3", "x4", "y1", "y2", "y3", "y4")


def g_case(case_id, xs, ps, src, want=None):
    if want is None:
        want = [ghorbani(complex(x), *ps) for x in xs]
    return {
        "id": case_id,
        "op": "ghorbani_amplifier",
        "args": {"samples": cx(xs), **dict(zip(G_NAMES, ps))},
        "expected": cx(want),
        "tol": TOL,
        "source": src,
    }


def g_err(case_id, ps, why):
    return {
        "id": case_id,
        "op": "ghorbani_amplifier",
        "args": {"samples": cx([1 + 0j]), **dict(zip(G_NAMES, ps))},
        "error": "invalid_argument",
        "source": why,
    }


def mem_poly(xs, a):
    out = []
    for n in range(len(xs)):
        acc = 0j
        for q in range(len(a[0])):
            v = complex(xs[n - q]) if n >= q else 0j
            for k in range(len(a)):
                acc += a[k][q] * v * abs(v) ** k
        out.append(acc)
    return out


def m_case(case_id, xs, a, src, want=None):
    return {
        "id": case_id,
        "op": "memory_polynomial",
        "args": {"samples": cx(xs), "coefficients": [cx(row) for row in a]},
        "expected": cx(mem_poly(xs, a) if want is None else want),
        "tol": TOL,
        "source": src,
    }


def special(v):
    return (
        v
        if math.isfinite(v)
        else ("nan" if math.isnan(v) else ("inf" if v > 0 else "-inf"))
    )


def m_err(case_id, a, why):
    rows = [{k: [special(v) for v in vs] for k, vs in cx(row).items()} for row in a]
    return {
        "id": case_id,
        "op": "memory_polynomial",
        "args": {"samples": cx([1 + 0j, 0.5j]), "coefficients": rows},
        "error": "invalid_argument",
        "source": why,
    }


def s_case(case_id, xs, aa, ba, ap, bp, src):
    return {
        "id": case_id,
        "op": "saleh_amplifier",
        "args": {
            "samples": cx(xs),
            "alpha_a": aa,
            "beta_a": ba,
            "alpha_phi": ap,
            "beta_phi": bp,
        },
        "expected": cx([saleh(complex(x), aa, ba, ap, bp) for x in xs]),
        "tol": TOL,
        "source": src,
    }


def r_case(case_id, xs, g, a_sat, p, src):
    return {
        "id": case_id,
        "op": "rapp_amplifier",
        "args": {"samples": cx(xs), "gain": g, "saturation": a_sat, "smoothness": p},
        "expected": cx([rapp(complex(x), g, a_sat, p) for x in xs]),
        "tol": TOL,
        "source": src,
    }


def s_err(case_id, aa, ba, ap, bp, why):
    return {
        "id": case_id,
        "op": "saleh_amplifier",
        "args": {
            "samples": cx([1 + 0j]),
            "alpha_a": aa,
            "beta_a": ba,
            "alpha_phi": ap,
            "beta_phi": bp,
        },
        "error": "invalid_argument",
        "source": why,
    }


def r_err(case_id, g, a_sat, p, why):
    return {
        "id": case_id,
        "op": "rapp_amplifier",
        "args": {
            "samples": cx([1 + 0j]),
            "gain": g,
            "saturation": a_sat,
            "smoothness": p,
        },
        "error": "invalid_argument",
        "source": why,
    }


TWT = (2.1587, 1.1517, 4.0033, 9.1040)  # Saleh's fitted travelling-wave tube values
peak = 1 / math.sqrt(TWT[1])
GH = (8.1081, 1.5413, 6.5202, -0.0718, 4.6645, 2.0965, 10.88, -0.003)  # Ghorbani's fit
twt_x = [
    0j,
    cmath.rect(0.3, 0.5),
    cmath.rect(1.0, -2.0),
    -0.7 + 0j,
    cmath.rect(peak, 1.1),
    cmath.rect(3.0, 1.0),
]
rapp_x = [0j, 0.25 + 0j, 0.5j, cmath.rect(2.0, 0.7), -1e-3 + 0j, 1e300 + 0j]

cases = [
    s_case(
        "saleh_amplifier.travelling_wave_tube",
        twt_x,
        *TWT,
        "by hand: y = x aa/(1 + ba r^2) e^{j ap r^2/(1 + bp r^2)} with Saleh's tube values, at "
        "zero, a negative real sample, the output peak r = 1/sqrt(ba) and past it",
    ),
    s_case(
        "saleh_amplifier.am_am_only",
        [1 + 0j, 1j, 2 + 0j],
        2.0,
        1.0,
        0.0,
        0.0,
        "by hand: aa = 2, ba = 1, no phase: 1 -> 1, j -> j, 2 -> 2*2/5 = 0.8",
    ),
    s_case(
        "saleh_amplifier.negative_unbounded_phase",
        [0.5 + 0j, cmath.rect(2.0, -0.3)],
        1.0,
        0.0,
        -0.8,
        0.0,
        "by hand: linear gain 1, phase -0.8 r^2 with no knee",
    ),
    s_far(
        "saleh_amplifier.past_the_squares",
        1e155 + 0j,
        2.0,
        1.0,
        1.0,
        1.0,
        "exact rationals: A = 2r/(1 + r^2) = 2e-155 and Phi = r^2/(1 + r^2) = 1 to 1 part in "
        "1e310; r^2 is past the doubles (ADR 0992)",
    ),
    s_far(
        "saleh_amplifier.products_past_the_doubles",
        1e154j,
        2.0,
        1e10,
        1.0,
        1e10,
        "exact rationals: A = 2r/(1 + 1e10 r^2) = 2e-164, Phi = 1e-10; j A e^{j Phi}; 1e10 r^2 "
        "is past the doubles (ADR 0992)",
    ),
    s_far(
        "saleh_amplifier.linear_past_the_squares",
        1e155 + 1e155j,
        3.0,
        0.0,
        0.0,
        0.0,
        "exact rationals: with both betas and alpha_phi 0, y = 3x (ADR 0992)",
        rel=1e-15,
    ),
    s_far(
        "saleh_amplifier.envelope_past_the_doubles",
        1.5e308 + 1.5e308j,
        2.0,
        1e-300,
        1.0,
        1.0,
        "exact rationals: x 2/(1 + 1e-300 |x|^2) e^{j Phi}, Phi = 1 to 1 part in 1e616; |x| "
        "itself is past the doubles (ADR 0992)",
        rel=1e-12,
    ),
    s_far(
        "saleh_amplifier.identity_past_the_doubles",
        1.5e308 - 1.5e308j,
        1.0,
        0.0,
        0.0,
        0.0,
        "exact rationals: alpha_a 1 and the rest 0 is the identity, though |x| is past the "
        "doubles (ADR 0992)",
        rel=0,
    ),
    s_far(
        "saleh_amplifier.tiny_beta_past_the_squares",
        1e160 + 0j,
        1.0,
        1e-320,
        1e-320,
        1e-320,
        "exact rationals: A = r/(1 + b r^2), Phi = b r^2/(1 + b r^2) with b the double nearest "
        "1e-320, b r^2 = 0.99998887; r^2 is past the doubles, b r^2 is not (ADR 0992)",
    ),
    s_far(
        "saleh_amplifier.gain_ratio_past_the_doubles",
        1e305 + 0j,
        1e10,
        1e-300,
        0.0,
        0.0,
        "exact rationals: 1e10 r/(1 + 1e-300 r^2) = 1e5 to 1 part in 1e310; alpha_a/beta_a is "
        "past the doubles (ADR 0992)",
    ),
    {
        "id": "saleh_amplifier.infinite_sample",
        "op": "saleh_amplifier",
        "args": {
            "samples": {"re": ["inf"], "im": [0.0]},
            "alpha_a": 1.0,
            "beta_a": 0.0,
            "alpha_phi": 0.0,
            "beta_phi": 1.0,
        },
        "expected": {"re": ["nan"], "im": ["nan"]},
        "tol": {"abs": 0, "rel": 0},
        "source": "conventions: samples are not checked, and the phase of an infinite sample, "
        "0 inf^2/(1 + inf^2), is NaN (ADR 0992)",
    },
    s_case("saleh_amplifier.empty", [], *TWT, "by hand: no samples in, none out"),
    r_case(
        "rapp_amplifier.p1",
        rapp_x,
        2.0,
        1.0,
        1.0,
        "by hand: g = 2, A_sat = 1, p = 1; u = 0.5, exactly 1 (A = 1/sqrt 2), 4, 0.002 on a "
        "negative real sample, and 2e300 (A = A_sat)",
    ),
    r_case(
        "rapp_amplifier.p_half",
        rapp_x,
        2.0,
        1.0,
        0.5,
        "by hand: as p1 with p = 0.5, A(u) = A_sat u/(1 + u)",
    ),
    r_case(
        "rapp_amplifier.p3",
        rapp_x,
        2.0,
        1.0,
        3.0,
        "by hand: as p1 with p = 3, a sharp knee",
    ),
    r_case(
        "rapp_amplifier.unit_gain_low_saturation",
        [0.1 + 0.1j, 0.3j, 5 + 0j],
        1.0,
        0.2,
        2.0,
        "by hand: g = 1, A_sat = 0.2, p = 2",
    ),
    {
        **r_case(
            "rapp_amplifier.subnormal_drive",
            [(3 - 4j) * 2.0**-1070],
            1e300,
            1e-30,
            1.0,
            "by hand: r = 5 2^-1070, u = 1e330 r, about 4e8, above the knee: y = (x/r) A_sat "
            "(1 + u^-2)^-1/2 = A_sat (0.6 - 0.8j) to rounding, though 1/r is past the doubles "
            "(ADR 0888)",
        ),
        "tol": {"abs": 0, "rel": 1e-12},
    },
    s_err(
        "saleh_amplifier.alpha_a_zero", 0.0, 1.0, 1.0, 1.0, "alpha_a must be positive"
    ),
    s_err(
        "saleh_amplifier.alpha_a_negative",
        -1.0,
        1.0,
        1.0,
        1.0,
        "alpha_a must be positive",
    ),
    s_err(
        "saleh_amplifier.beta_a_negative",
        1.0,
        -0.1,
        1.0,
        1.0,
        "beta_a must not be negative",
    ),
    s_err(
        "saleh_amplifier.beta_phi_negative",
        1.0,
        1.0,
        1.0,
        -1.0,
        "beta_phi must not be negative",
    ),
    s_err(
        "saleh_amplifier.alpha_phi_nan",
        1.0,
        1.0,
        "nan",
        1.0,
        "alpha_phi must be finite",
    ),
    s_err("saleh_amplifier.beta_a_inf", 1.0, "inf", 1.0, 1.0, "beta_a must be finite"),
    r_err("rapp_amplifier.gain_zero", 0.0, 1.0, 1.0, "gain must be positive"),
    r_err(
        "rapp_amplifier.saturation_inf", 1.0, "inf", 1.0, "saturation must be finite"
    ),
    r_err(
        "rapp_amplifier.smoothness_zero", 1.0, 1.0, 0.0, "smoothness must be positive"
    ),
    r_err(
        "rapp_amplifier.smoothness_negative",
        1.0,
        1.0,
        -2.0,
        "smoothness must be positive",
    ),
    g_case(
        "ghorbani_amplifier.published_fit",
        twt_x + [cmath.rect(0.05, 2.5)],
        GH,
        "by hand: A = x1 r^x2/(1 + x3 r^x2) + x4 r, Phi = y1 r^y2/(1 + y3 r^y2) + y4 r "
        "with the widely cited fit, at zero, a negative real sample, r = 1 and past it",
    ),
    g_case(
        "ghorbani_amplifier.knee",
        [1 + 0j, 2j, 0.5 + 0j],
        (1.0, 2.0, 1.0, 0.0, 0.0, 1.0, 0.0, 0.5),
        "by hand: A = r^2/(1 + r^2), Phi = r/2: 1 -> 0.5 e^{0.5j}, 2j -> 0.8j e^{j}, "
        "0.5 -> 0.2 e^{0.25j}",
        [0.5 * cmath.exp(0.5j), 0.8j * cmath.exp(1j), 0.2 * cmath.exp(0.25j)],
    ),
    g_case(
        "ghorbani_amplifier.pure_gain",
        [0.3 - 0.4j, -2 + 0j],
        (2.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0),
        "by hand: A = 2r, Phi = 0, y = 2x",
        [0.6 - 0.8j, -4 + 0j],
    ),
    g_case(
        "ghorbani_amplifier.sub_unity_exponent",
        [0.25 + 0j, 4j],
        (1.0, 0.5, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0),
        "by hand: A = r^0.5, Phi = 0: 0.25 -> 0.5, 4j -> 2j",
        [0.5 + 0j, 2j],
    ),
    g_case(
        "ghorbani_amplifier.huge_drive",
        [1e300 + 0j, -1e300j],
        (3.0, 2.0, 2.0, 0.0, 1.0, 2.0, 4.0, 0.0),
        "by hand: r^2 overflows; the limits are A = x1/x3 = 1.5, Phi = y1/y3 = 0.25",
        [1.5 * cmath.exp(0.25j), -1.5j * cmath.exp(0.25j)],
    ),
    {
        **g_case(
            "ghorbani_amplifier.subnormal",
            [(3 - 4j) * 2.0**-1070, -2 * 2.0**-1070 + 0j],
            (2.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0),
            "by hand: pure_gain's y = 2x on samples times 2^-1070, exact as subnormals; x/r is "
            "(0.6 - 0.8j, -1) though 1/r is past the doubles (ADR 0888)",
            [(6 - 8j) * 2.0**-1070, -4 * 2.0**-1070 + 0j],
        ),
        "tol": {"abs": 0, "rel": 1e-12},
    },
    g_case("ghorbani_amplifier.empty", [], GH, "by hand: no samples in, none out"),
    {
        "id": "ghorbani_amplifier.nan_sample",
        "op": "ghorbani_amplifier",
        "args": {
            "samples": {"re": [0.3, "nan"], "im": [-0.4, 0.0]},
            **dict(zip(G_NAMES, (2.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0))),
        },
        "expected": {"re": [0.6, "nan"], "im": [-0.8, "nan"]},
        "tol": TOL,
        "source": "by hand: A = 2r, Phi = 0; r = |NaN| is NaN, so the output is NaN, not 0",
    },
    m_case(
        "memory_polynomial.pure_delay",
        [1 + 2j, -3 + 0j, 0.5j],
        [[0, 1]],
        "by hand: a[0][1] = 1 alone is one sample of delay",
        [0j, 1 + 2j, -3 + 0j],
    ),
    m_case(
        "memory_polynomial.memoryless_cubic",
        [2 + 0j, 1j, 0j],
        [[1], [0], [-0.1 + 0.05j]],
        "by hand: y = x + (-0.1 + 0.05j) x |x|^2: 2 -> 2 - 0.8 + 0.4j = 1.2 + 0.4j, "
        "j -> j + (-0.1 + 0.05j) j = -0.05 + 0.9j, 0 -> 0",
        [1.2 + 0.4j, -0.05 + 0.9j, 0j],
    ),
    m_case(
        "memory_polynomial.even_order",
        [3 + 4j, -2 + 0j],
        [[0], [1]],
        "by hand: y = x |x|: 3 + 4j -> 15 + 20j, -2 -> -4",
        [15 + 20j, -4 + 0j],
    ),
    m_case(
        "memory_polynomial.three_by_three",
        [
            cmath.rect(0.8, 0.3),
            cmath.rect(1.2, -1.0),
            -0.4 + 0j,
            cmath.rect(0.1, 2.0),
            0j,
            cmath.rect(1.5, 0.5),
        ],
        [
            [1.02 + 0.03j, -0.08 + 0.02j, 0.01 - 0.005j],
            [0.03 - 0.01j, 0.006 + 0.004j, -0.002j],
            [-0.12 + 0.04j, 0.015 - 0.01j, 0.003 + 0.001j],
        ],
        "the definition summed in complex arithmetic: three orders, delays 0 to 2, a cold "
        "start, a zero sample",
    ),
    m_case(
        "memory_polynomial.zero_orders_past_the_doubles",
        [2.0**700],
        [[1], [0], [0]],
        "by hand: x = 2^700; the zero coefficients on x |x| and x |x|^2, past the doubles, add "
        "nothing (ADR 0800)",
        [2.0**700 + 0j],
    ),
    m_case(
        "memory_polynomial.power_past_the_doubles",
        [2.0**-600, 2.0**600],
        [[0], [0], [2.0**-1000]],
        "by hand: 2^-1000 x |x|^2 is 2^-2800, 0 in doubles, and 2^800, though |x|^2 = 2^1200 is "
        "past the doubles (ADR 0800)",
        [0j, 2.0**800 + 0j],
    ),
    m_case(
        "memory_polynomial.power_below_the_doubles",
        [2.0**-600],
        [[0], [0], [2.0**1023]],
        "by hand: 2^1023 x |x|^2 = 2^(1023 - 1800) = 2^-777, though |x|^2 = 2^-1200 is below the "
        "doubles (ADR 0800)",
        [2.0**-777 + 0j],
    ),
    m_case(
        "memory_polynomial.empty",
        [],
        [[1, 0.5]],
        "by hand: no samples in, none out",
        [],
    ),
    m_err("memory_polynomial.no_rows", [], "coefficients need at least one row"),
    m_err("memory_polynomial.empty_row", [[]], "rows need at least one delay"),
    m_err(
        "memory_polynomial.ragged", [[1, 0.5], [0.1]], "rows must have the same length"
    ),
    m_err("memory_polynomial.nan", [[1, math.nan]], "coefficients must be finite"),
    m_err(
        "memory_polynomial.inf_imag",
        [[1], [complex(0, math.inf)]],
        "coefficients must be finite",
    ),
    g_err(
        "ghorbani_amplifier.x1_zero", (0.0, 1, 1, 0, 1, 1, 1, 0), "x1 must be positive"
    ),
    g_err(
        "ghorbani_amplifier.x1_negative",
        (-1.0, 1, 1, 0, 1, 1, 1, 0),
        "x1 must be positive",
    ),
    g_err(
        "ghorbani_amplifier.x2_zero", (1, 0.0, 1, 0, 1, 1, 1, 0), "x2 must be positive"
    ),
    g_err(
        "ghorbani_amplifier.y2_negative",
        (1, 1, 1, 0, 1, -1.0, 1, 0),
        "y2 must be positive",
    ),
    g_err(
        "ghorbani_amplifier.x3_negative",
        (1, 1, -0.5, 0, 1, 1, 1, 0),
        "x3 must not be negative",
    ),
    g_err(
        "ghorbani_amplifier.y3_negative",
        (1, 1, 1, 0, 1, 1, -0.5, 0),
        "y3 must not be negative",
    ),
    g_err(
        "ghorbani_amplifier.x4_nan", (1, 1, 1, "nan", 1, 1, 1, 0), "x4 must be finite"
    ),
    g_err(
        "ghorbani_amplifier.y1_inf", (1, 1, 1, 0, "inf", 1, 1, 0), "y1 must be finite"
    ),
]

doc = {
    "schema": 1,
    "suite": "amplifier",
    "description": "Saleh, Rapp, Ghorbani and memory polynomial amplifier models "
    "(conventions: Channel, Amplifier models; ADRs 0114, 0646 and 0647).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "amplifier.json"


def same(a, b):
    if isinstance(a, dict) and isinstance(b, dict):
        return a.keys() == b.keys() and all(same(a[k], b[k]) for k in a)
    if isinstance(a, list) and isinstance(b, list):
        return len(a) == len(b) and all(same(x, y) for x, y in zip(a, b))
    if (
        isinstance(a, int | float)
        and isinstance(b, int | float)
        and not isinstance(a, bool)
    ):
        return abs(a - b) <= 1e-14 * max(1.0, abs(b))
    return a == b


if "--check" in sys.argv[1:]:
    if not same(
        json.loads(out.read_text(encoding="utf-8")), json.loads(json.dumps(doc))
    ):
        sys.exit(f"{out} is out of date: run python vectors/generators/amplifier.py")
    print(f"{out} is up to date")
    sys.exit(0)
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
out.write_text(
    head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n", encoding="utf-8", newline="\n"
)
print(f"wrote {out} ({len(cases)} cases)")
