"""Writes vectors/cases/dfe.json from the definition, using only the Python standard library.

It does not import NumPy or SignalForge. It runs the decision-feedback equalizer in the
conventions (Synchronization, Decision-feedback equalizer) step by step, with the hard decisions
written out from the demapper rules (conventions: Bits and symbols). The by-hand cases are
checked here against the closed forms they rely on.

Run from the repo root: python vectors/generators/dfe.py [--check]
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


def dfe(x, t, taps, m, mu, sps=1, center=None, decision=None, initial_taps=None,
        initial_feedback=None, phase_loop_gains=None, pilots=None, pilot_interval=None,
        slip_window=2, forgetting=None, delta=0.01):
    c = (taps - 1) // 2 if center is None else center
    k_all = taps + m
    qm = [[1 / delta + 0j if i == j else 0j for j in range(k_all)] for i in range(k_all)]
    w = [0j] * taps
    w[c] = 1 + 0j
    b = [0j] * m
    if initial_taps is not None:
        w = [complex(z) for z in initial_taps]
    if initial_feedback is not None:
        b = [complex(z) for z in initial_feedback]
    past = [0j] * m  # past[j - 1] is d_{n-j}
    theta = nu = 0.0
    kp_ = pilot_interval or 0
    sigma = {"psk8": math.pi / 4, "psk16": math.pi / 8}.get(decision, math.pi / 2)
    s_p, c_p = 0j, 0
    ys, es = [], []
    for n in range(-(-len(x) // sps)):
        base = n * sps + c
        u = [x[base - i] if 0 <= base - i < len(x) else 0j for i in range(taps)]
        v = 0j
        for wi, ui in zip(w, u):
            v += wi * ui
        r = complex(math.cos(theta), -math.sin(theta))
        y = v * r if phase_loop_gains else v
        for bj, pj in zip(b, past):
            y += bj * pj
        ys.append(y)
        pilot = kp_ and n >= len(t) and (n - len(t)) % kp_ == kp_ - 1
        g_n = pilots[(n - len(t)) // kp_] if pilot else None
        d = t[n] if n < len(t) else g_n if pilot else DECIDE[decision](y) if decision else None
        if d is None:
            es.append(0j)
            continue
        e = d - y
        es.append(e)
        f = 0j
        for bj, pj in zip(b, past):
            f += bj * pj
        k, us, p = scaled(u + past)
        if p > 0 and forgetting:
            # RLS over z = (u r, past) (ADR 0077)
            z = [ui * r if phase_loop_gains else ui for ui in u] + past
            q = [sum((qm[i][j] * z[j].conjugate() for j in range(k_all)), 0j)
                 for i in range(k_all)]
            s = complex(forgetting)
            for zi, qi in zip(z, q):
                s += zi * qi
            gv = [qi / s for qi in q]
            w = [wi + gi * e for wi, gi in zip(w, gv[:taps])]
            b = [bj + gj * e for bj, gj in zip(b, gv[taps:])]
            tv = [sum((z[i] * qm[i][j] for i in range(k_all)), 0j) for j in range(k_all)]
            qm = [[(qm[i][j] - gv[i] * tv[j]) / forgetting for j in range(k_all)]
                  for i in range(k_all)]
        elif p > 0:
            g = mu / p
            gf = step(g, e * r.conjugate() if phase_loop_gains else e, k)
            gb = step(g, e, k)
            w = [wi + gf * ui.conjugate() for wi, ui in zip(w, us[:taps])]
            b = [bj + gb * pj.conjugate() for bj, pj in zip(b, us[taps:])]
        if phase_loop_gains:
            q = d - f
            cc = (v * r) * q.conjugate()
            ph = math.atan2(cc.imag, cc.real) if v != 0 and q != 0 else 0.0
            nu += phase_loop_gains[1] * ph
            theta += phase_loop_gains[0] * ph + nu
        if pilot:
            s_p += y * g_n.conjugate()
            c_p += 1
            if c_p == slip_window:
                theta += round(math.atan2(s_p.imag, s_p.real) / sigma) * sigma
                s_p, c_p = 0j, 0
        if m:
            past = [d] + past[:-1]
    return ys, es, w, b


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
OP = "dfe_equalizer"


def add(name, x, t, taps, m, mu, source=SRC, tol=None, **kw):
    args = {"samples": C(x), "training": C(t), "num_taps": taps, "num_feedback": m, "step": mu}
    args |= {("samples_per_symbol" if k == "sps" else k):
             C(v) if k in ("initial_taps", "initial_feedback", "pilots") else v
             for k, v in kw.items()}
    ys, es, w, b = dfe(x, t, taps, m, mu, **kw)
    cases.append({"id": f"{OP}.{name}", "op": OP, "args": args,
                  "expected": {"symbols": C(ys), "errors": C(es), "taps": C(w),
                               "feedback_taps": C(b)},
                  "tol": tol or {"abs": 1e-12, "rel": 0}, "source": source})
    return ys, es, w, b


D = complex(R2, R2)
ys, es, w, b = add("zero_input_feedback_learns_by_hand", [0j] * 4, [], 3, 1, 1.0,
                   decision="qpsk",
                   source="by hand: output 0 decides d = (1+j)/sqrt2 with no power to update; next "
                   "the regressor is (0, 0, 0; d), so b becomes d conj(d)/|d|^2 = 1, and from then "
                   "on the output is d with no error", tol={"abs": 1e-15, "rel": 0})
assert all(abs(y - z) < 1e-15 for y, z in zip(ys, [0j, 0j, D, D]))
assert all(abs(e - z) < 1e-15 for e, z in zip(es, [D, D, 0j, 0j]))
assert w == [0j, 1 + 0j, 0j] and abs(b[0] - 1) < 1e-15

X = [complex(0.3 * k - 1, 0.7 - 0.2 * k * k % 1.3) for k in range(9)]
ys, es, w, b = add("step_zero_passes_through_by_hand", X, X[:5], 5, 2, 0.0, sps=2,
                   source="by hand: with step 0 the forward taps stay a unit impulse and the "
                   "feedback taps 0, so output n is x[2n] and the error is t_n - x[2n]",
                   tol={"abs": 0, "rel": 0})
assert ys == X[::2] and es == [X[n] - X[2 * n] for n in range(5)]
assert w == [0j, 0j, 1 + 0j, 0j, 0j] and b == [0j, 0j]

# a pure post-cursor echo: one forward tap at 1 cannot remove it; the feedback tap learns -h
H = complex(0.45, -0.3)
A = points("qpsk", 120, 5)
X = channel(A, [1 + 0j, H])
ys, es, w, b = add("one_echo_cancelled_by_feedback", X, A[:10], 1, 1, 0.5, decision="qpsk")
assert abs(b[0] + H) < 1e-6 and abs(w[0] - 1) < 1e-6  # the closed form it converges to

H2 = [1 + 0j, complex(0.5, -0.25), complex(-0.2, 0.15), complex(0.1, 0)]
A = points("qpsk", 80, 7)
add("qpsk_symbol_spaced", channel(A, H2), A[:30], 5, 3, 0.3, decision="qpsk")
add("qpsk_training_covers_all", channel(A[:30], H2), A[:30], 3, 2, 0.4)
HF = [0.1 + 0j, 0.9 + 0j, complex(0.3, 0.2), complex(-0.1, 0.15), complex(0.05, 0),
      complex(0.2, -0.1)]
A = points("qam16", 60, 11)
add("qam16_fractional", channel(A, HF, 2), A[:40], 7, 2, 0.2, sps=2, decision="qam16")
A = points("psk8", 50, 13)
add("psk8_center_given", channel(A, H2), A[:30], 4, 2, 0.4, center=1, decision="psk8")
A = points("psk16", 60, 23)
add("psk16_center_given", channel(A, H2), A[:30], 4, 2, 0.4, center=1, decision="psk16")
A = points("qam64", 70, 17)
add("qam64_fractional", channel(A, HF, 2), A[:50], 8, 3, 0.1, sps=2, decision="qam64")
A = points("qam256", 160, 29)
ys, es, _, _ = add("qam256_center_given", channel(A, H2), A[:120], 4, 3, 0.5, center=1,
                   decision="qam256")
assert all(abs(y + e - a) < 1e-9 for y, e, a in zip(ys, es, A))  # every decision right

# 256-QAM ties: 0, then each part on one of the edges 8, 4, 2 and 14 (in units of 1/sqrt170)
TIES = [0j, T256[8] + 3j * INV170, T256[4] + 5j * INV170, -T256[2] + 7j * INV170,
        3 * INV170 - 1j * T256[14]]
ys, es, _, _ = add("qam256_ties_by_hand", TIES, [], 1, 0, 0.0, decision="qam256",
                   source="by hand: one tap at step 0 passes each sample through; from the bit rules 0 decides (1+j)/sqrt170, 8 goes out to 9, 4 in to 3, -2 in to -1 and -14 out to -15, so the errors are (1+j), 1, -1, 1 and -j over sqrt170",
                   tol={"abs": 1e-15, "rel": 0})
assert all(abs(e - h * INV170) < 1e-15 for e, h in zip(es, [(1+1j), 1, -1, 1, (-0-1j)]))
A = points("qpsk", 40, 23)
add("no_feedback_is_lms", channel(A, H2), A[:20], 5, 0, 0.3, decision="qpsk",
    source="the conventions recurrence run step by step (this generator), with no feedback taps: "
    "the LMS equalizer's recurrence")
W0 = [complex(0.2, -0.1), complex(0.9, 0.3), complex(-0.15, 0.05)]
B0 = [complex(-0.4, 0.2)]
X = [complex(0.3 * k - 1, 0.7 - 0.2 * k * k % 1.3) for k in range(5)]
T = [complex(1, -1), complex(-1, 0.5), complex(0.25, 1), complex(0, -2), complex(1.5, 0)]
ys, es, w, b = add("initial_start_step_zero_by_hand", X, T, 3, 1, 0.0, initial_taps=W0,
                   initial_feedback=B0,
                   source="by hand: with step 0 the taps stay the given start, so output n is "
                   "w0[0] x[n+1] + w0[1] x[n] + w0[2] x[n-1] + b0 t[n-1] (0 outside)")
assert all(abs(ys[n] - sum(W0[i] * (X[n + 1 - i] if 0 <= n + 1 - i < 5 else 0)
                           for i in range(3)) - (B0[0] * T[n - 1] if n else 0)) < 1e-15
           for n in range(5))
assert w == W0 and b == B0
A = points("qam16", 60, 31)
add("initial_start_adapts", channel(A, H2), A[:20], 3, 2, 0.3, decision="qam16",
    initial_taps=W0, initial_feedback=[complex(-0.5, 0.25), 0j])

# the phase loop (ADR 0073): a channel that turns 0.01 rad per symbol
A = points("qpsk", 300, 37)
X = [z * cmath.exp(0.01j * n) for n, z in enumerate(channel(A, H2))]
plain = dfe(X, A[:40], 5, 3, 0.1, decision="qpsk")
ys, es, w, b = add("phase_loop_zero_gains_is_no_loop", X, A[:40], 5, 3, 0.1, decision="qpsk",
                   phase_loop_gains=[0.0, 0.0],
                   source="by hand: with gains (0, 0) theta stays 0, the turn is exactly 1 and the "
                   "result is the equalizer without the loop (checked here against it)")
assert (ys, es, w, b) == plain
ys, es, w, b = add("phase_loop_follows_a_turn", X, A[:40], 5, 3, 0.1, decision="qpsk",
                   phase_loop_gains=[0.05, 0.001], tol={"abs": 1e-10, "rel": 0},
                   source="the conventions recurrence run step by step (this generator); the "
                   "mean squared error over the last 100 outputs is checked here to be under 0.02, "
                   "against 0.19 without the loop")
tail = sum(abs(e) ** 2 for e in es[200:]) / 100
assert tail < 0.02 < sum(abs(e) ** 2 for e in plain[1][200:]) / 100  # the loop follows it
HF2 = [0.1 + 0j, 0.9 + 0j, complex(0.3, 0.2), complex(-0.1, 0.15)]
A = points("qam16", 120, 41)
X = [z * cmath.exp(-0.004j * n) for n, z in enumerate(channel(A, HF2, 2))]
add("phase_loop_qam16_fractional", X, A[:60], 7, 2, 0.2, sps=2, decision="qam16",
    phase_loop_gains=[0.03, 0.0003], tol={"abs": 1e-10, "rel": 0})
add("phase_loop_trained_throughout", channel(A[:30], H2), A[:30], 3, 1, 0.3,
    phase_loop_gains=[0.05, 0.001], tol={"abs": 1e-10, "rel": 0})

# pilots that correct cycle slips (ADR 0075)
A = points("psk8", 20, 43)
T8 = cmath.exp(1j * math.pi / 4)
X = [z * (T8 if n >= 4 else 1) for n, z in enumerate(A)]
PIL = [A[n] for n in range(6, 20, 3)]
ys, es, w, b = add("pilots_undo_a_slip_by_hand", X, A[:4], 1, 0, 0.0, decision="psk8",
                   phase_loop_gains=[0.0, 0.0], pilots=PIL, pilot_interval=3,
                   tol={"abs": 1e-14, "rel": 0},
                   source="by hand: the input jumps by pi/4 after the 4 training symbols, which "
                   "8-PSK decides as other points with no error, so nothing adapts; the first two "
                   "pilots (outputs 6 and 9) each give y conj(g) = e^{j pi/4}, so theta steps by "
                   "pi/4 after output 9 and every later output is the symbol itself")
assert all(abs(ys[n] - A[n]) < 1e-15 for n in range(4))
assert all(abs(ys[n] - A[n] * T8) < 1e-15 for n in range(4, 10))
assert all(abs(ys[n] - A[n]) < 1e-14 for n in range(10, 20))
A = points("psk16", 20, 59)
T16 = cmath.exp(1j * math.pi / 8)
X = [z * (T16 if n >= 4 else 1) for n, z in enumerate(A)]
PIL = [A[n] for n in range(6, 20, 3)]
ys, es, w, b = add("pilots_undo_a_psk16_slip_by_hand", X, A[:4], 1, 0, 0.0, decision="psk16",
                   phase_loop_gains=[0.0, 0.0], pilots=PIL, pilot_interval=3,
                   tol={"abs": 1e-14, "rel": 0},
                   source="by hand: the input jumps by pi/8 after the 4 training symbols, which "
                   "16-PSK decides as other points with no error, so nothing adapts; the first two "
                   "pilots (outputs 6 and 9) each give y conj(g) = e^{j pi/8}, so theta steps by "
                   "pi/8 (the 16-PSK step) after output 9 and every later output is the symbol")
assert all(abs(ys[n] - A[n]) < 1e-15 for n in range(4))
assert all(abs(ys[n] - A[n] * T16) < 1e-15 for n in range(4, 10))
assert all(abs(ys[n] - A[n]) < 1e-14 for n in range(10, 20))
A = points("qpsk", 200, 47)
X = [z * cmath.exp(0.01j * n) for n, z in enumerate(channel(A, H2, 2))]
add("pilots_qpsk_fractional", X, A[:30], 6, 2, 0.1, sps=2, decision="qpsk",
    phase_loop_gains=[0.02, 0.0002], pilots=[A[n] for n in range(36, 200, 7)], pilot_interval=7,
    tol={"abs": 1e-10, "rel": 0})
A = points("psk8", 150, 53)
X = [z * cmath.exp(0.03j * n) for n, z in enumerate(channel(A, H2))]
add("pilots_psk8_window_one", X, A[:20], 5, 1, 0.1, decision="psk8",
    phase_loop_gains=[0.01, 0.0001], pilots=[A[n] for n in range(24, 150, 5)], pilot_interval=5,
    slip_window=1, tol={"abs": 1e-10, "rel": 0})
A = points("psk16", 150, 61)
X = [z * cmath.exp(0.01j * n) for n, z in enumerate(channel(A, H2))]
add("pilots_psk16_window_one", X, A[:20], 5, 1, 0.1, decision="psk16",
    phase_loop_gains=[0.01, 0.0001], pilots=[A[n] for n in range(24, 150, 5)], pilot_interval=5,
    slip_window=1, tol={"abs": 1e-10, "rel": 0})

# RLS training (ADR 0077)
def solve(a, y):
    """a x = y by Gaussian elimination with partial pivoting, on copies."""
    a = [row[:] for row in a]
    y = y[:]
    k = len(y)
    for i in range(k):
        r = max(range(i, k), key=lambda j: abs(a[j][i]))
        a[i], a[r], y[i], y[r] = a[r], a[i], y[r], y[i]
        for j in range(i + 1, k):
            f = a[j][i] / a[i][i]
            a[j] = [ajl - f * ail for ajl, ail in zip(a[j], a[i])]
            y[j] -= f * y[i]
    x = [0j] * k
    for i in reversed(range(k)):
        x[i] = (y[i] - sum(a[i][j] * x[j] for j in range(i + 1, k))) / a[i][i]
    return x


def least_squares(x, t, taps, m, lam, delta, c):
    """The weighted, regularized least-squares taps over the combined regressor."""
    k_all, n_t = taps + m, len(t)
    big = [[lam**n_t * delta if i == j else 0j for j in range(k_all)] for i in range(k_all)]
    rhs = [lam**n_t * delta if i == c else 0j for i in range(k_all)]
    for n in range(n_t):
        z = [x[n + c - i] if 0 <= n + c - i < len(x) else 0j for i in range(taps)]
        z += [t[n - j] if n - j >= 0 else 0j for j in range(1, m + 1)]
        f = lam ** (n_t - 1 - n)
        for i in range(k_all):
            rhs[i] += f * z[i].conjugate() * t[n]
            for j in range(k_all):
                big[i][j] += f * z[i].conjugate() * z[j]
    return solve(big, rhs)


A = points("qpsk", 40, 59)
X = channel(A, H2)
for name, lam, dl in (("rls_growing_window_matches_least_squares", 1.0, 0.01),
                      ("rls_forgetting_matches_weighted_least_squares", 0.9, 0.5)):
    ys, es, w, b = add(name, X, A, 4, 2, 0.5, forgetting=lam, delta=dl, center=1,
                       tol={"abs": 1e-10, "rel": 0},
                       source=f"{SRC}; the final taps checked here against the direct solve of "
                       f"the weighted regularized normal equations (lambda {lam}, delta {dl})")
    ls = least_squares(X, A, 4, 2, lam, dl, 1)
    assert max(abs(p - q) for p, q in zip(w + b, ls)) < 1e-9, name
A = points("qpsk", 200, 61)
X = [z * cmath.exp(0.01j * n) for n, z in enumerate(channel(A, H2, 2))]
add("rls_phase_loop_qpsk_fractional", X, A[:30], 6, 2, 0.0, sps=2, decision="qpsk",
    phase_loop_gains=[0.02, 0.0002], forgetting=0.999, tol={"abs": 1e-10, "rel": 0},
    source=f"{SRC}; step 0 is not used with forgetting")
A = points("psk8", 150, 67)
X = [z * cmath.exp(0.03j * n) for n, z in enumerate(channel(A, H2))]
add("rls_psk8_pilots", X, A[:20], 5, 1, 0.1, decision="psk8", phase_loop_gains=[0.01, 0.0001],
    pilots=[A[n] for n in range(24, 150, 5)], pilot_interval=5, forgetting=0.99, delta=0.1,
    tol={"abs": 1e-10, "rel": 0})
A = points("psk16", 150, 71)
X = [z * cmath.exp(0.01j * n) for n, z in enumerate(channel(A, H2))]
add("rls_psk16_pilots", X, A[:20], 5, 1, 0.1, decision="psk16", phase_loop_gains=[0.01, 0.0001],
    pilots=[A[n] for n in range(24, 150, 5)], pilot_interval=5, forgetting=0.99, delta=0.1,
    tol={"abs": 1e-10, "rel": 0})

# ADR 0897: at gains near 1e308 the loop's phase leaves the doubles after the first symbol; the
# rotation is NaN from then on, as in the carrier loops (ADR 0895), so these are by hand
NAN3 = {"re": [0.0, "nan", "nan"], "im": [1.0, "nan", "nan"]}
NAN_OUT = {"symbols": NAN3, "errors": {"re": [1.0, "nan", "nan"], "im": [-1.0, "nan", "nan"]},
           "taps": {"re": ["nan"], "im": ["nan"]}, "feedback_taps": {"re": [], "im": []}}
PAST = ("by hand: output 0 is j against 1, so ph = pi/2 and theta = 1e308 pi/2 + 1e308 pi/2 "
        "overflows; the rotation is then NaN, so outputs and errors 1 and 2 are NaN, and the tap, "
        "1 + 0 NaN, is NaN (ADR 0897)")
cases.append({"id": f"{OP}.phase_past_the_doubles", "op": OP,
              "args": {"samples": C([1j, 1, 1]), "training": C([1, 1, 1]), "num_taps": 1,
                       "num_feedback": 0, "step": 0.0, "phase_loop_gains": [1e308, 1e308]},
              "expected": NAN_OUT, "tol": {"abs": 0, "rel": 0}, "source": PAST})
cases.append({"id": f"{OP}.pilot_slip_past_the_doubles", "op": OP,
              "args": {"samples": C([1j, 1, 1]), "training": C([1]), "num_taps": 1,
                       "num_feedback": 0, "step": 0.0, "decision": "qpsk",
                       "phase_loop_gains": [1e308, 1e308], "pilots": C([1, 1]),
                       "pilot_interval": 1, "slip_window": 1},
              "expected": NAN_OUT, "tol": {"abs": 0, "rel": 0},
              "source": PAST.replace(" (ADR", "; every later output is a pilot, and its slip "
                                     "correction round(NaN/sigma) sigma is NaN (ADR")})

PILOT3 = {"phase_loop_gains": [0.1, 0.0], "pilot_interval": 1, "pilots": C([1, 1j, -1])}
for name, args, why in (
    ("pilots_without_interval", PILOT3 | {"pilot_interval": None},
     "pilots and pilot_interval go together"),
    ("pilot_interval_without_pilots", PILOT3 | {"pilots": None},
     "pilots and pilot_interval go together"),
    ("pilots_wrong_count", PILOT3 | {"pilots": C([1, 1j])},
     "pilots must hold floor((4 - 1)/1) = 3 symbols"),
    ("pilots_without_loop", PILOT3 | {"phase_loop_gains": None}, "pilots need phase_loop_gains"),
    ("pilots_without_decision", PILOT3 | {"decision": None, "num_feedback": 0},
     "pilots need decision"),
    ("pilot_interval_zero", PILOT3 | {"pilot_interval": 0}, "pilot_interval must be at least 1"),
    ("slip_window_zero", PILOT3 | {"slip_window": 0}, "slip_window must be at least 1"),
    ("pilots_not_finite", PILOT3 | {"pilots": {"re": [1, "nan", 0], "im": [0, 0, 0]}},
     "pilots must be finite"),
    ("phase_loop_negative_gain", {"phase_loop_gains": [0.1, -0.01]},
     "phase_loop_gains must not be negative"),
    ("phase_loop_gain_not_finite", {"phase_loop_gains": ["nan", 0.0]},
     "phase_loop_gains must be finite"),
    ("initial_feedback_wrong_length", {"initial_feedback": C([0])},
     "initial_feedback must hold num_feedback"),
    ("initial_taps_wrong_length", {"initial_taps": C([1, 0])}, "initial_taps must hold num_taps"),
    ("negative_feedback", {"num_feedback": -1}, "num_feedback must not be negative"),
    ("feedback_without_references", {"decision": None},
     "with feedback every output needs a reference: training covers 1 of 4, no decision"),
    ("step_above_two", {"step": 2.5}, "step must be between 0 and 2"),
    ("rls_step_still_checked", {"step": 2.5, "forgetting": 0.99}, "step must be between 0 and 2"),
    ("rls_forgetting_zero", {"forgetting": 0.0}, "forgetting must be in (0, 1]"),
    ("rls_forgetting_above_one", {"forgetting": 1.5}, "forgetting must be in (0, 1]"),
    ("rls_forgetting_not_finite", {"forgetting": "nan"}, "forgetting must be finite"),
    ("rls_delta_zero", {"forgetting": 0.99, "delta": 0.0}, "delta must be above 0"),
    ("rls_delta_not_finite", {"forgetting": 0.99, "delta": "inf"}, "delta must be finite"),
    ("rls_delta_reciprocal_past_the_doubles", {"forgetting": 0.99, "delta": 1e-320},
     "1/delta = 1e320 is past the doubles, so P would start at infinity (ADR 0969)"),
    ("no_taps", {"num_taps": 0}, "num_taps must be at least 1"),
    ("training_too_long", {"training": C([1] * 5)}, "training is at most the output count (4)"),
):
    base = {"samples": C([1, 1j, -1, -1j]), "training": C([1]), "num_taps": 3,
            "num_feedback": 2, "step": 0.5, "decision": "qpsk"}
    a = {k: v for k, v in (base | args).items() if v is not None}
    cases.append({"id": f"{OP}.{name}", "op": OP, "args": a,
                  "error": "invalid_argument", "source": why})

# By hand, ADR 0942: one forward and one feedback tap from 0, step 1, on x = 2^k a with a in
# (1, -1, j, -j): the first update (past 0) gives w = 2^-k, b = 0 exactly, then y_n = a_n and e_n = 0.
# From then on P = 2^(2k) + 1 is past the doubles or the 1 is lost, as the recurrence takes it.
A = [[1, -1, 1j, -1j][(3 * n * n + n) % 4] + 0j for n in range(6)]
for k, name in ((-540, "tiny"), (540, "huge")):
    X = [z * 2.0**k for z in A]
    expected = {"symbols": C([0j] + A[1:]), "errors": C([A[0]] + [0j] * 5), "taps": C([2.0**-k]),
                "feedback_taps": C([0j])}
    cases.append({"id": f"{OP}.{name}_samples_by_hand", "op": OP,
                  "args": {"samples": C(X), "training": C(A), "num_taps": 1, "num_feedback": 1,
                           "step": 1.0, "initial_taps": C([0j]), "initial_feedback": C([0j])},
                  "expected": expected, "tol": {"abs": 0, "rel": 0},
                  "source": "by hand: step 1 makes the a posteriori error 0, so w = 2^-k, b = 0"})
    got = dfe(X, A, 1, 1, 1.0, initial_taps=[0j], initial_feedback=[0j])
    assert [C(v) for v in got] == [expected[k] for k in ("symbols", "errors", "taps",
                                                         "feedback_taps")], got

# By hand, ADR 0948: one tap from 1 at step 2, x = 2^996, d = 1.7e308: e = d - 2^996 and the
# update is 2 e / 2^996, so w = 2 d / 2^996 - 1, in exact fractions, though (mu/P') e alone is
# past the doubles (P' = 1); the old order gave an infinite tap. The feedback (DFE) meets no past
# decision and stays 0.
D, XH = 1.7e308, 2.0**996
cases.append({"id": f"{OP}.error_past_half_the_doubles_by_hand", "op": OP,
              "args": {"samples": C([XH]), "training": C([D]), "num_taps": 1, "num_feedback": 1, "step": 2.0},
              "expected": {"symbols": C([XH]), "errors": C([D - XH]),
                           "taps": C([float(2 * Fraction(D) / 2**996 - 1)]), "feedback_taps": C([0j])},
              "tol": {"abs": 0, "rel": 1e-15},
              "source": "by hand in exact fractions: w = 2 d / 2^996 - 1 (ADR 0948)"})  # fmt: skip

# By hand: one tap from 1 at step 0.3, x = 5e-320 and d = 1.7e-319, both subnormal: e = d - x,
# exactly, and w = 1 + mu (d - x)/x in exact fractions; (mu/P') e alone is subnormal, and the old
# order lost bits there before the 2^-k scale (ADR 0952).
XS, DS = 5e-320, 1.7e-319
cases.append({"id": f"{OP}.error_under_the_normal_doubles_by_hand", "op": OP,
              "args": {"samples": C([XS]), "training": C([DS]), "num_taps": 1, "num_feedback": 1, "step": 0.3},
              "expected": {"symbols": C([XS]), "errors": C([DS - XS]),
                           "taps": C([float(1 + Fraction(0.3) * (Fraction(DS) - Fraction(XS)) / Fraction(XS))]), "feedback_taps": C([0j])},
              "tol": {"abs": 0, "rel": 1e-15},
              "source": "by hand in exact fractions: w = 1 + mu (d - x)/x (ADR 0952)"})  # fmt: skip

doc = {
    "schema": 1,
    "suite": "dfe",
    "description": "Decision-feedback equalizer: normalized LMS, or RLS, over forward and "
    "feedback taps (conventions: Synchronization, Decision-feedback equalizer).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "dfe.json"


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
        sys.exit(f"{out} is out of date: run python vectors/generators/dfe.py")
    print(f"{out} is up to date")
    sys.exit(0)
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
out.write_text(head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n", encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
